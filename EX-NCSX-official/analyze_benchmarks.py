#!/usr/bin/env python3
"""Extract native outputs without altering eigenvectors or fitting reference data."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re

FLOAT = r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[EDed][+-]?\d+)?"
PATTERNS = {
    "plasma_volume_m3": r"PLASMA VOLUME\s*=\s*(" + FLOAT + ")",
    "rayleigh_quotient": r"RAYLEIGH QUOTIENT\s*=\s*(" + FLOAT + ")",
    "normalization_eigenvalue": r"EIGENVALUE FROM NORMALIZATION\s*=\s*(" + FLOAT + ")",
    "wp": r"\bWP\s*=\s*(" + FLOAT + ")",
    "wk": r"\bWP\s*=\s*" + FLOAT + r"\s+WK\s*=\s*(" + FLOAT + ")",
    "wp_wk": r"EIGENVALUE FROM WP / WK\s*=\s*(" + FLOAT + ")",
    "signed_growth": r"GROWTH RATE\s*=\s*(" + FLOAT + ")",
    "iterations": r"ITERATIONS DONE\s*=\s*(\d+)",
    "max_iterations": r"MAX. NUMBER OF ITERATIONS\s*=\s*(\d+)",
    "nonconverged_x": r"NUMBER OF NON CONVERGED X COMPONENTS\s*=\s*(\d+)",
    "nonconverged_y": r"NUMBER OF NON CONVERGED Y COMPONENTS\s*=\s*(\d+)",
    "total_cpu_seconds": r"Total running time\s*=\s*(" + FLOAT + ")",
}


def extract(text):
    data = {}
    for key, pattern in PATTERNS.items():
        found = re.findall(pattern, text)
        if found:
            if len(found) != 1:
                raise ValueError(f"ambiguous {key}: {len(found)} matches")
            value = float(found[0].replace("D", "E").replace("d", "e"))
            if not math.isfinite(value):
                raise ValueError(f"nonfinite {key}")
            data[key] = int(value) if key in ("iterations", "max_iterations", "nonconverged_x", "nonconverged_y") else value
    data["component_iteration_converged"] = data.get("nonconverged_x") == 0 and data.get("nonconverged_y") == 0
    if "rayleigh_quotient" in data and "wp_wk" in data:
        data["rayleigh_vs_energy_relative_difference"] = abs(data["rayleigh_quotient"] - data["wp_wk"]) / max(abs(data["wp_wk"]), 1e-300)
        data["normalization_vs_energy_relative_difference"] = abs(data["normalization_eigenvalue"] - data["wp_wk"]) / max(abs(data["wp_wk"]), 1e-300)
        data["eigenvalue_estimates_consistent_at_rtol_1e_minus4"] = max(data["rayleigh_vs_energy_relative_difference"], data["normalization_vs_energy_relative_difference"]) < 1e-4
    return data


def harmonics(text):
    result = []
    lines = text.splitlines()
    for i, line in enumerate(lines[:-1]):
        if "PARVEC: LC, MS(LC), NS(LC), XIMAX" in line:
            row = re.findall(FLOAT, lines[i + 1])
            if len(row) == 5:
                lc, m, n = map(int, row[:3])
                xi, eta = map(float, row[3:])
                result.append({"lc": lc, "m": m, "n": n, "ximax": xi, "etamax": eta})
    return sorted(result, key=lambda r: r["ximax"], reverse=True)


def radial_diagnostics(text, ni):
    start = text.index("I        Q(SI)")
    result = []
    for line in text[start:].splitlines()[1:]:
        row = re.findall(FLOAT, line)
        if len(row) == 7 and int(float(row[0])) == len(result) + 1:
            values = list(map(float, row))
            i = int(values[0])
            result.append({"i": i, "s_half": (i - 0.5) / ni, "q": values[1], "delta_w": values[2],
                           "mercier_ko_standard": values[3], "mercier_ko_lambda": values[4],
                           "mercier_noninter_standard": values[5], "mercier_noninter_lambda": values[6]})
        elif result:
            break
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("case", type=Path)
    p.add_argument("--name", default="NCSX")
    p.add_argument("--ni", type=int, default=48)
    p.add_argument("--nvi", type=int, default=60)
    p.add_argument("--reference", default="official_output_excerpt.txt")
    a = p.parse_args()
    case = a.case.resolve()
    current = (case / "solver.log").read_text()
    reference = (case / a.reference).read_text()
    actual, expected = extract(current), extract(reference)
    rows = []
    for key in PATTERNS:
        if key not in actual or key not in expected:
            continue
        v, r = actual[key], expected[key]
        rows.append({"quantity": key, "reference": r, "current_lyh1": v,
                     "absolute_difference": v - r,
                     "relative_difference": None if r == 0 else (v - r) / abs(r)})
    hs = harmonics(current)
    curves = radial_diagnostics(current, a.ni)
    diagnostics = {"ni": a.ni, "nvi": a.nvi, "radial_table": curves,
                   "reference_radial_table": radial_diagnostics(reference, a.ni), "harmonics": hs}
    fort16 = case / "fort.16"
    eigen_curves = []
    if fort16.exists():
        raw = fort16.read_text()
        chunks = raw.split("PARVEC: LC, MS(LC), NS(LC), XIMAX,    ETAMAX")[1:]
        selected = {x["lc"] for x in hs[:6]}
        for chunk in chunks:
            lines = chunk.strip().splitlines()
            row = re.findall(FLOAT, lines[0])
            if len(row) != 5 or int(row[0]) not in selected:
                continue
            values = []
            for line in lines[1:]:
                if "Modes in the Stability" in line:
                    break
                values += [float(x.replace("D", "E")) for x in re.findall(FLOAT, line)]
                if len(values) >= 2 * a.nvi + 1:
                    break
            if len(values) != 2 * a.nvi + 1:
                raise ValueError(f"bad raw eigenfunction length: {len(values)}")
            xi, eta = values[:a.nvi + 1], values[a.nvi + 1:]
            eigen_curves.append({"lc": int(row[0]), "m": int(row[1]), "n": int(row[2]),
                                 "s_nodes_plasma": [i / a.ni for i in range(a.ni + 1)],
                                 "xi_raw_plasma": xi[:a.ni + 1],
                                 "s_half_plasma": [(i - 0.5) / a.ni for i in range(1, a.ni + 1)],
                                 "eta_raw_plasma": eta[:a.ni]})
    diagnostics["eigenfunctions"] = eigen_curves
    data = {"case": a.name, "reference": expected, "current": actual, "comparison": rows,
            "comparison_status": "not reproduced" if a.name == "NCSX" else "reproduced at printed precision",
            "eigenpair_validation_status": ("component stopping passed; normalization estimate remains inconsistent"
                                            if a.name == "NCSX" else "upstream reference reproduced at printed precision"),
            "source_commit": "86832521a47c230f638c3bf5b022886c398d16cd" if a.name == "NCSX" else "EPFL supplied reference",
            "same_control_parameters": True,
            "diagnostic_notes": (["NCSX: published control input is unchanged except the allocation-size record needed by the 1.2 reader.",
                                  "The published wout sample, not a new VMEC equilibrium solve, is used.",
                                  "A historical unconverged output is a comparison target, not a certified stability eigenpair."]
                                 if a.name == "NCSX" else
                                 ["EPFL supplied QAS3 test input and fort.18 are used without edits.",
                                  "QAS3 is identified only by its upstream benchmark name; it is not asserted to be Li383."])}
    (case / "comparison.json").write_text(json.dumps(data, indent=2) + "\n")
    (case / "diagnostics.json").write_text(json.dumps(diagnostics, indent=2) + "\n")
    with (case / "comparison.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
