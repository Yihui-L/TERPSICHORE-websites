"""Publish data hashes only after checking the provenance of each solve."""
from pathlib import Path
from hashlib import sha256
import json
from statistics import mean
import tomllib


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
            if (record["version"] != version or settings["device"] != device or settings["threads"] != 1 or
                    settings["solver"] != "python" or
                    not all(p["accepted"] for p in record["pairs"]) or
                    item["value"] != record["pairs"][0]["eigenvalue"] or
                    item["source_hash"] != fort or runs[f"{label}-lyh1-{rep}"]["equilibrium"] != fort or
                    record["equilibrium"]["source_sha256"] != fort):
                raise ValueError(f"data mismatch: {name}/{device}/{run}")
    entries = {}
    for f in sorted(case.rglob("*")):
        if f.is_symlink():
            raise ValueError(f"unexpected symlink: {f}")
        if f.is_file() and f.name not in {"index.html", "DATA_MANIFEST.json"}:
            data = f.read_bytes()
            entries[f.relative_to(case).as_posix()] = {"bytes": len(data), "sha256": sha256(data).hexdigest()}
    (case / "DATA_MANIFEST.json").write_text(json.dumps(dict(case=case.name,
        source_version_commit=manifest["source_commit"], files=entries), indent=2)+"\n")
    print(case.name, len(entries))
