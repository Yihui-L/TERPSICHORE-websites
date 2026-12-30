"""Isolated trusted-DESC export; internal worker called by equilibrium.py."""
import json
from pathlib import Path
import sys

from .equilibrium import _export_desc


if __name__ == "__main__":
    job = json.load(sys.stdin)
    path = Path(job["output"])
    report = _export_desc(Path(job["source"]),path,job["settings"])
    path.with_suffix(".json").write_text(json.dumps(report,allow_nan=False))
