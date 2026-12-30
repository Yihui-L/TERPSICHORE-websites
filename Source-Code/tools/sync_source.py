#!/usr/bin/env python3
"""Copy exactly one committed Git tree; never include build outputs or unrelated versions."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[2]
VERSION = "TERPSICHORE-lyh2"


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-repo", type=Path, required=True)
    repo = parser.parse_args().source_repo.resolve()
    if git(repo, "status", "--porcelain", "--", VERSION).strip():
        raise SystemExit("Commit the source-version changes before making a public copy.")
    commit = git(repo, "rev-parse", "HEAD").decode().strip()
    tree = git(repo, "rev-parse", commit + ":" + VERSION).decode().strip()
    target = ROOT / "Source-Code"
    records = []
    with TemporaryDirectory(dir=target, prefix=".source-") as tmp:
        stage = Path(tmp)
        for row in git(repo, "ls-tree", "-r", "-z", tree).split(b"\0"):
            if not row:
                continue
            attrs, path = row.decode().split("\t", 1)
            mode, kind, oid = attrs.split()
            if kind != "blob" or mode not in ("100644", "100755"):
                raise SystemExit("Unsupported source entry: " + path)
            data = git(repo, "cat-file", "blob", oid)
            dest = stage / VERSION / path
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
            dest.chmod(int(mode, 8) & 0o777)
            records.append({"path": path, "sha256": hashlib.sha256(data).hexdigest(),
                            "bytes": len(data)})
        expected = {entry["path"] for entry in records}
        if not {"README.md", "LICENSE", "terpsichore/parameters.json"} <= expected:
            raise SystemExit("Incomplete source version")
        tree_dir = target / VERSION
        if tree_dir.is_symlink() or any(p.is_symlink() for p in tree_dir.rglob("*")):
            raise SystemExit("Rejecting symlink in source copy")
        extra = {p.relative_to(tree_dir).as_posix() for p in tree_dir.rglob("*")
                 if p.is_file()} - expected
        if extra:
            raise SystemExit("Review unexpected files in source copy: " + repr(sorted(extra)))
        archive = stage / (VERSION + ".zip")
        git(repo, "archive", "--format=zip", "--output=" + str(archive), commit, VERSION)
        with ZipFile(archive) as bundle:
            contents = {p for p in bundle.namelist() if not p.endswith("/")}
            if contents != {VERSION + "/" + name for name in expected}:
                raise SystemExit("Archive differs from the source list")
            for name in contents:
                if bundle.read(name) != (stage / name).read_bytes():
                    raise SystemExit("Archive content mismatch: " + name)
        manifest = {"source_repository": "https://github.com/Yihui-L/TERPSICHORE-docs",
                    "source_commit": commit, "source_tree": tree, "version": VERSION,
                    "zip_sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
                    "files": records}
        record = stage / "SOURCE_VERSION.json"
        record.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
        for name in sorted(expected):
            dest = tree_dir / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            (stage / VERSION / name).replace(dest)
        archive.replace(target / archive.name)
        record.replace(target / record.name)
    print(json.dumps({"commit": commit, "version": VERSION, "files": len(records)}))


if __name__ == "__main__":
    main()
