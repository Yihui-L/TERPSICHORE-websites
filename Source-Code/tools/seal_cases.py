"""Publish data hashes only after checking the provenance of each solve."""
from pathlib import Path
from hashlib import sha256
import json
from statistics import mean
import tomllib
import math

BASELINE = "2.1.0"
BASELINE_COMMIT = "5f22202ec99ba44519024b29074046af4b55b2bb"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())

root = Path(__file__).resolve().parents[2]
source = root / "Source-Code"
manifest = json.loads((source / "SOURCE_VERSION.json").read_text())
for case in sorted(root.glob("EX-*-official")):
    name = case.name.split("-")[1].lower()
    example = source / manifest["version"] / "examples" / (name + ".toml")
    if example.read_bytes() != (case / "case.toml").read_bytes():
        raise ValueError("control mismatch: " + name)
    config = tomllib.loads(example.read_text())
    direct = digest(case / config["equilibrium"]["path"])
    config["equilibrium"].update(format="fort18", path="fort.18")
    if config != tomllib.loads((case / "controlled.toml").read_text()):
        raise ValueError("controlled input changed solver settings: " + name)
    fort = digest(case / "fort.18")
    control = digest(case / "terpsichore_input")
    audit = read(case / "matched.json")
    runs = {r["name"]:r for r in audit["runs"]}
    if (audit["equilibrium"] != fort or audit["control_count"] != 65 or
            read(case / "pencil.json")["sha256"] != audit["pencil"] or
            len(runs) != 8 or any(r["input"] != control for r in runs.values())):
        raise ValueError("audit provenance mismatch: " + name)
    label = name.upper()
    for key, expected in audit["mean_wall_s"].items():
        if mean(r["wall_s"] for r in runs.values() if r["name"].split("-")[1] == key) != expected:
            raise ValueError("wall time mismatch: " + key)
    if name == "ncsx":
        latest = read(case / "latest.json")
        wout9 = digest(case / "vmec9" / "wout_ncsx_c09r00_fixed.nc")
        if (wout9 == direct or any(b["wout"] != wout9 or b["ier_flag"] != 0
                                  or b["input"] != digest(case / "vmec9" / "input.ncsx_c09r00_fixed")
                                  for b in latest["builds"].values()) or
                (case / "vmec9" / "ncsx.toml").read_bytes() != example.read_bytes()):
            raise ValueError("VMEC 9.0 build mismatch")
    version = tomllib.loads((source / manifest["version"] / "pyproject.toml").read_text())["project"]["version"]
    for device in ("cpu", "cuda"):
        if runs[f"{label}-direct{device}-1"]["source_hash"] != direct:
            raise ValueError("direct equilibrium mismatch: " + name)
        if name == "ncsx" and latest["vmec_direct"][device]["equilibrium"]["source_sha256"] != wout9:
            raise ValueError("VMEC 9.0 result mismatch")
        for rep, run in enumerate(("results.json", "repeat.json"), 1):
            record = read(case / device / run)
            settings = record["runtime"]
            item = runs[f"{label}-{device}-{rep}"]
            if (record["version"] != BASELINE or settings["device"] != device or settings["threads"] != 1 or
                    settings["solver"] != "python" or
                    not all(p["accepted"] for p in record["pairs"]) or
                    item["value"] != record["pairs"][0]["eigenvalue"] or
                    item["source_hash"] != fort or runs[f"{label}-lyh1-{rep}"]["equilibrium"] != fort or
                    record["equilibrium"]["source_sha256"] != fort):
                raise ValueError(f"data mismatch: {name}/{device}/{run}")
    # Historical fort.18 controls above belong to the baseline. Never
    # relabel them with the current build. Check the direct runs separately.
    fresh = read(case / "audit.json")
    if (fresh["source_commit"] != manifest["source_commit"]
            or fresh["baseline_commit"] != BASELINE_COMMIT):
        raise ValueError("audit commit mismatch: " + name)
    expected = {f"{name}-{variant}-{device}1-{rep}": (ver, device, 1, direct)
                for variant, ver in (("release", version), ("baseline", BASELINE))
                for device in ("cpu", "cuda") for rep in (1, 2)}
    expected[name+"-release-cpu4-1"] = (version, "cpu", 4, direct)
    if name == "ncsx":
        for device in ("cpu", "cuda"):
            expected[f"vmec9-release-{device}1-1"] = (version, device, 1, wout9)
    for record in fresh["runs"]:
        ver, device, threads, sha = expected.pop(record["run"])
        runtime = dict(config["runtime"], device=device, threads=threads)
        pair = record["pair"]
        if (record["version"] != ver or record["runtime"] != runtime
                or record["affinity"] != list(range(65, 65+threads))
                or record["input_sha256"] != digest(example) or record["source"] != sha
                or not math.isfinite(record["wall"]) or record["wall"] <= 0
                or not pair["accepted"] or not pair["cell_agreement"] or not pair["wk"] > 0
                or not pair["residual"] <= runtime["residual_tolerance"]):
            raise ValueError("direct solve mismatch: " + record["run"])
    replay = fresh["replay"]
    checked = {r["run"] for r in fresh["runs"] if r["run"].startswith(name+"-")}
    if (expected or len(replay) != len(checked) or {r["run"] for r in replay} != checked
            or not all(r["common_r"] < 1.e-7 and r["wk"] > 0
                       and max(r["xi_half"], r["eta"]) < 1.e-5 for r in replay)):
        raise ValueError("incomplete or discrepant common matrix replay: " + name)
    ref = fresh["native"]
    if not (max(ref["blocks"].values()) < 1.e-9 and ref["common_r"] < 1.e-7
            and ref["relative_lam"] < 1.e-6 and ref["xi_half"] < 1.e-5):
        raise ValueError("native replay mismatch: " + name)
    for device in ("cpu", "cuda"):
        final, = [r for r in fresh["confirmation"] if r["device"] == device]
        timed, = [r for r in fresh["runs"] if r["run"] == f"{name}-release-{device}1-1"]
        if final["pair"] != timed["pair"] or final["source"] != direct:
            raise ValueError("final confirmation mismatch: " + name)
        if name == "ncsx":
            desc, = [r for r in fresh["desc"] if r["runtime"]["device"] == device]
            if (desc["version"] != version or not desc["pair"]["accepted"]
                    or desc["input_sha256"] != digest(example.with_name("desc.toml"))):
                raise ValueError("DESC run mismatch: " + device)
    entries = {}
    for f in sorted(case.rglob("*")):
        if f.is_symlink():
            raise ValueError(f"unexpected symlink: {f}")
        if f.is_file() and f.name not in {"index.html", "DATA_MANIFEST.json"}:
            data = f.read_bytes()
            entries[f.relative_to(case).as_posix()] = {"bytes": len(data), "sha256": sha256(data).hexdigest()}
    (case / "DATA_MANIFEST.json").write_text(json.dumps(dict(case=case.name,
        source_version_commit=manifest["source_commit"],
        historical_control_commit=BASELINE_COMMIT, files=entries), indent=2)+"\n")
    print(case.name, len(entries))
