#!/usr/bin/env python3
"""Extract the published tutorial input and apply only the 1.2 size record."""
import argparse
import hashlib
import json
from pathlib import Path
import re

p = argparse.ArgumentParser()
p.add_argument("tutorial", type=Path)
p.add_argument("output", type=Path)
a = p.parse_args()
text = a.tutorial.read_text()
start = text.index("The `terpsichore_input_01` input file")
original = text[text.index("```", start) + 3:]
original = original[:original.index("```")].strip("\n") + "\n"
lines = original.splitlines()
assert lines[2].startswith("C        MM")
assert list(map(int, lines[3].split())) == [32, -16, 16, 55, -7, 7, 1, 0]
sizes = [128, 64, 12, 6288, 2612, 110, 32]
insert = ["C        NJ    NK  IVAC  LSSL  LSSD MMAXDF NMAXDF",
          "     " + "".join(f"{n:6d}" for n in sizes[:5]) + "".join(f"{n:7d}" for n in sizes[5:]), "C"]
adapted = "\n".join(lines[:5] + insert + lines[5:]) + "\n"
assert adapted.splitlines()[:5] + adapted.splitlines()[8:] == lines
a.output.mkdir(parents=True, exist_ok=True)
(a.output / "terpsichore_input.official").write_text(original)
(a.output / "terpsichore_input").write_text(adapted)

ref_start = text.index("    xtpr < terpsichore_input_01")
ref_lines = text[ref_start:].splitlines()[1:]
ref = "\n".join(x[4:] if x.startswith("    ") else x for x in ref_lines).rstrip() + "\n"
(a.output / "official_output_excerpt.txt").write_text(ref)
manifest = {
    "case": "STELLOPT NCSX ncsx_c09r00_fixed N=1 tutorial",
    "tutorial_url": "https://princetonuniversity.github.io/STELLOPT/Tutorial%20TERPSICHORE%20NCSX.html",
    "raw_tutorial_url": "https://raw.githubusercontent.com/PrincetonUniversity/STELLOPT/gh-pages/Tutorial%20TERPSICHORE%20NCSX.md",
    "wout_url": "https://raw.githubusercontent.com/PrincetonUniversity/STELLOPT/gh-pages/examples/wout_ncsx_c09r00_fixed.nc",
    "adaptation": {"only_change": "insert three-line allocation-size record after original line 5", "names": ["NJ", "NK", "IVAC", "LSSL", "LSSD", "MMAXDF", "NMAXDF"], "values": sizes,
                   "physical_and_numerical_control_records_unchanged": True},
    "hashes": {},
}
for f in (a.tutorial, a.output / "terpsichore_input.official", a.output / "terpsichore_input", a.output / "official_output_excerpt.txt"):
    manifest["hashes"][f.name] = hashlib.sha256(f.read_bytes()).hexdigest()
(a.output / "input_provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")
print(json.dumps(manifest, indent=2))
