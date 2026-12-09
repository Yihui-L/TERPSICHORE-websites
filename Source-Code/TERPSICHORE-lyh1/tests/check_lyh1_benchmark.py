#!/usr/bin/env python3
"""Run the unchanged QAS3 benchmark and compare physical scalar outputs."""

import math
from pathlib import Path
import re
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "build" / "benchmark"
SOURCE = ROOT / "QAS3_fx_benchmark"
REFERENCE = ROOT / "tests" / "QAS3_fx_cur_bench_n1" / "QAS3_fx_cur_bench_n1.out_reference"
NUMBER = r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?)"
FIELDS = {
    "volume": r"PLASMA VOLUME\s*=\s*" + NUMBER,
    "Rayleigh quotient": r"RAYLEIGH QUOTIENT\s*=\s*" + NUMBER,
    "normalization eigenvalue": r"EIGENVALUE FROM NORMALIZATION\s*=\s*" + NUMBER,
    "WP/WK": r"EIGENVALUE FROM WP / WK\s*=\s*" + NUMBER,
    "growth": r"GROWTH RATE\s*=\s*" + NUMBER,
}


def scalar(text, pattern):
    hits = re.findall(pattern, text)
    if len(hits) != 1:
        raise ValueError(f"expected one value for {pattern!r}, found {len(hits)}")
    value = float(hits[0].replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise ValueError("non-finite benchmark scalar")
    return value


def main():
    RUN.mkdir(parents=True, exist_ok=True)
    # The executable writes fort.* in cwd, so each check gets a fresh run directory.
    import tempfile
    with tempfile.TemporaryDirectory(prefix="qas3-", dir=RUN) as directory:
        directory = Path(directory)
        shutil.copyfile(SOURCE / "fort.18", directory / "fort.18")
        with (SOURCE / "QAS3_fx_cur_bench_n1.data").open("rb") as inp, \
                (directory / "log.output").open("wb") as log:
            result = subprocess.run([str(ROOT / "srcs" / "tpr_ap.x")],
                                    stdin=inp, stdout=log, stderr=subprocess.STDOUT,
                                    cwd=directory, check=False)
        shutil.copyfile(directory / "log.output", RUN / "log.output")
    if result.returncode:
        raise RuntimeError(f"solver exited with {result.returncode}; see {RUN / 'log.output'}")
    actual = (RUN / "log.output").read_text()
    expected = REFERENCE.read_text()
    failed = []
    for label, pattern in FIELDS.items():
        value = scalar(actual, pattern)
        reference = scalar(expected, pattern)
        ok = math.isclose(value, reference, rel_tol=5e-5, abs_tol=1e-12)
        print(f"{label}: {value:.9e} (reference {reference:.9e}) {'PASS' if ok else 'FAIL'}")
        if not ok:
            failed.append(label)
    for component in ("X", "Y"):
        value = scalar(actual, rf"NUMBER OF NON CONVERGED {component} COMPONENTS\s*=\s*" + NUMBER)
        if value != 0:
            failed.append(f"unconverged {component}")
    if failed:
        raise RuntimeError("benchmark mismatch: " + ", ".join(failed))
    print(f"QAS3 regression: PASS; log: {RUN / 'log.output'}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
