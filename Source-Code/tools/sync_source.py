#!/usr/bin/env python3
"""Copy a clean local source version and record immutable Git/SHA-256 provenance."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[2]
VERSION = "TERPSICHORE-lyh1"


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-repo", type=Path, required=True)
    parser.add_argument("--documentation-revision", default="8eab93a1acad2d6cd76e553fd393a1119295068e",
                        help="Git revision retaining the historical Documents sources")
    args = parser.parse_args()
    repo = args.source_repo.resolve()
    if git(repo, "status", "--porcelain", "--", VERSION).strip():
        raise SystemExit("Commit the source-version changes before making a public copy.")
    commit = git(repo, "rev-parse", "HEAD").decode().strip()
    tree = git(repo, "rev-parse", "HEAD:" + VERSION).decode().strip()
    paths = git(repo, "ls-tree", "-r", "--name-only", "HEAD", VERSION).decode().splitlines()
    target = ROOT / "Source-Code"
    expected = set()
    records = []
    for relative in paths:
        source = repo / relative
        dest = target / relative
        expected.add(dest.relative_to(target / VERSION).as_posix())
        data = source.read_bytes()
        if data != git(repo, "show", "HEAD:" + relative):
            raise SystemExit("Source changed during copy: " + relative)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, dest)
        dest.chmod(source.stat().st_mode & 0o777)
        records.append({"path": dest.relative_to(target / VERSION).as_posix(),
                        "sha256": hashlib.sha256(data).hexdigest(), "bytes":len(data)})
    extra = {p.relative_to(target / VERSION).as_posix() for p in (target / VERSION).rglob("*") if p.is_file()} - expected
    if extra:
        raise SystemExit("Unexpected files in source copy; review them: " + repr(sorted(extra)))
    manifest = {"source_repository":"https://github.com/Yihui-L/TERPSICHORE-docs",
                "source_commit":commit, "source_tree":tree, "version":VERSION,
                "files":records}
    documentation_commit = git(repo, "rev-parse", args.documentation_revision).decode().strip()
    documentation_paths = git(repo, "ls-tree", "-r", "--name-only", documentation_commit, "Documents").decode().splitlines()
    manifest["documentation_sources"] = []
    for path in documentation_paths:
        data = git(repo, "show", documentation_commit+":"+path)
        manifest["documentation_sources"].append(
            {"repository_path":path, "repository_commit":documentation_commit,
             "sha256":hashlib.sha256(data).hexdigest(), "bytes":len(data),
             "role":"historical-reference-reviewed-against-current-source",
             "removed_from_current_tree":not (repo/path).exists(), "public_copy_path":None,
             "version_basis":"Historical 2026-07-28 audit where dated; not a claim about current upstream HEAD."})
    (target / "SOURCE_VERSION.json").write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+"\n")
    git(repo, "archive", "--format=zip", "--output=" + str(target / (VERSION+".zip")), "HEAD", VERSION)
    print(json.dumps({"commit":commit, "version":VERSION, "files":len(records)}))


if __name__ == "__main__":
    main()
