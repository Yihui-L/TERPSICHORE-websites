#!/usr/bin/env python3
"""Reproduce this case using the public, byte-matched lyh1 source copy."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

CASE = Path(__file__).resolve().parent
p = argparse.ArgumentParser()
p.add_argument("--source", type=Path, default=CASE.parent / "Source-Code" / "TERPSICHORE-lyh1")
p.add_argument("--output", type=Path, default=CASE / "reproduction")
p.add_argument("--fc", default="gfortran")
p.add_argument("--skip-build", action="store_true")
a = p.parse_args()
source, out = a.source.resolve(), a.output.resolve()
settings = json.loads((CASE / "case_parameters.json").read_text())
if out.exists():
    p.error("choose a new --output directory; existing results are preserved")
if not a.skip_build:
    subprocess.run(["make", "-C", str(source), "all" if settings["use_converter"] else "solver", f"FC={a.fc}"], check=True)
out.mkdir(parents=True)
shutil.copyfile(CASE / "terpsichore_input", out / "terpsichore_input")
shutil.copyfile(CASE / "official_output_excerpt.txt", out / "official_output_excerpt.txt")
commands = []
if settings["use_converter"]:
    commands.append(("conversion", [str(source / "wout2terps" / "wout2terps"), str(CASE / "wout_ncsx_c09r00_fixed.nc"), "--mode-n", "1", "--npertmax", "2", "--msmax", "32", "--input", "converter_template"], None))
else:
    shutil.copyfile(CASE / "fort.18", out / "fort.18")
commands.append(("solver", [str(source / "srcs" / "tpr_ap.x")], out / "terpsichore_input"))
metadata = {"case": settings["case"], "stages": [], "completed": False}
for name, args, stdin_path in commands:
    started = time.monotonic()
    with (out / (name + ".log")).open("wb") as log:
        if stdin_path:
            with stdin_path.open("rb") as inp:
                result = subprocess.run(args, stdin=inp, stdout=log, stderr=subprocess.STDOUT, cwd=out)
        else:
            result = subprocess.run(args, stdout=log, stderr=subprocess.STDOUT, cwd=out)
    metadata["stages"].append({"stage": name, "returncode": result.returncode, "wall_seconds": time.monotonic() - started})
    (out / "run_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    if result.returncode:
        raise SystemExit(f"{name} exited {result.returncode}; see {out}")
subprocess.run([sys.executable, str(CASE / "analyze_benchmarks.py"), str(out), "--name", settings["case"],
                "--ni", str(settings["NI"]), "--nvi", str(settings["NVI"])], check=True)
metadata["completed"] = True
metadata["sha256"] = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in (out / "fort.18", out / "terpsichore_input", out / "solver.log")}
(out / "run_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
print(f"Finished; outputs: {out}")
