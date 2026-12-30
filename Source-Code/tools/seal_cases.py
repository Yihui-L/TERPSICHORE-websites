"""Publish data hashes only after checking the provenance of each solve."""
from pathlib import Path
from hashlib import sha256
import json

root = Path(__file__).resolve().parents[2]
source = root / "Source-Code"
manifest = json.loads((source / "SOURCE_VERSION.json").read_text())
for case in sorted(root.glob("EX-*-official")):
    name = case.name.split("-")[1].lower()
    example = source / manifest["version"] / "examples" / (name + ".toml")
    if example.read_bytes() != (case / "case.toml").read_bytes():
        raise ValueError("control mismatch: " + name)
    fort = sha256((case / "fort.18").read_bytes()).hexdigest()
    original = next(case.glob("wout*.nc"), case / "fort.18")
    for device in ("cpu", "cuda"):
        for run in ("results.json", "repeat.json"):
            record = json.loads((case / device / run).read_text())
            settings = record["runtime"]
            if (settings["device"] != device or settings["threads"] != 2 or
                    settings["solver"] != "python" or
                    not all(p["accepted"] for p in record["pairs"]) or
                    record["equilibrium"]["sha256"] != fort or
                    record["equilibrium"]["source_sha256"] != sha256(original.read_bytes()).hexdigest()):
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
