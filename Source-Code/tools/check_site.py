#!/usr/bin/env python3
"""Check the public static site using only Python's standard library.

Run from any directory. --source-repo optionally checks the public source copy
against an available TERPSICHORE-docs checkout; the public build does not need it.
"""

import argparse
from collections import Counter
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import parse_qs, unquote, urlsplit
from zipfile import BadZipFile, ZipFile


ROOT = Path(__file__).resolve().parents[2]
VERSION = "TERPSICHORE-lyh2"
SOURCE = ROOT / "Source-Code" / VERSION
GROUPS = ["使用手册", "输入参数表", VERSION + " 改动记录", "算例"]
VOID = {"area", "base", "br", "col", "embed", "hr", "img", "input", "link", "meta", "param", "source", "track", "wbr"}


class Page(HTMLParser):
    def __init__(self, path):
        super().__init__(convert_charrefs=True)
        self.path = path
        self.ids = Counter()
        self.links = []
        self.stack = []
        self.nav_depth = None
        self.heading_depth = None
        self.heading_text = []
        self.groups = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if attrs.get("id"):
            self.ids[attrs["id"]] += 1
        if tag == "a" and attrs.get("name"):
            self.ids[attrs["name"]] += 1
        for key in ("href", "src", "action", "poster"):
            if attrs.get(key):
                self.links.append((key, attrs[key], self.getpos()[0]))
        if attrs.get("srcset"):
            for entry in attrs["srcset"].split(","):
                parts = entry.strip().split()
                if parts:
                    self.links.append(("srcset", parts[0], self.getpos()[0]))
        if tag not in VOID:
            self.stack.append(tag)
            if "book-toc" in attrs.get("class", "").split():
                self.nav_depth = len(self.stack)
            if tag == "h2" and self.nav_depth is not None:
                self.heading_depth = len(self.stack)
                self.heading_text = []

    def handle_startendtag(self, tag, attrs):
        self.handle_starttag(tag, attrs)
        if tag not in VOID:
            self.handle_endtag(tag)

    def handle_data(self, data):
        if self.heading_depth is not None:
            self.heading_text.append(data)

    def handle_endtag(self, tag):
        if tag not in self.stack:
            return
        index = len(self.stack) - 1 - self.stack[::-1].index(tag)
        if self.heading_depth is not None and index < self.heading_depth:
            self.groups.append("".join(self.heading_text).strip())
            self.heading_depth = None
        if self.nav_depth is not None and index < self.nav_depth:
            self.nav_depth = None
        del self.stack[index:]


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def within(path, directory):
    try:
        path.resolve().relative_to(directory.resolve())
        return True
    except ValueError:
        return False


def markdown_anchors(path):
    anchors = set()
    repeated = Counter()
    for line in path.read_text(encoding="utf-8").splitlines():
        match = re.match(r"^#{1,6}\s+(.+?)\s*#*\s*$", line)
        if not match:
            continue
        slug = re.sub(r"[^\w\- ]", "", match.group(1).lower()).replace(" ", "-")
        count = repeated[slug]
        repeated[slug] += 1
        anchors.add(slug + (f"-{count}" if count else ""))
    return anchors


def check_links(pages, errors):
    checked = 0
    source_links = 0
    for page in pages.values():
        for attribute, link, line in page.links:
            label = f"{page.path.relative_to(ROOT)}:{line}: {link}"
            parsed = urlsplit(link)
            if parsed.scheme == "javascript":
                errors.append("unsafe javascript link: " + label)
                continue
            if parsed.scheme or parsed.netloc:
                continue
            raw = unquote(parsed.path)
            if raw.startswith("/TERPSICHORE-websites/"):
                target = ROOT / raw.removeprefix("/TERPSICHORE-websites/")
            elif raw.startswith("/"):
                target = ROOT / raw.lstrip("/")
            else:
                target = page.path.parent / raw if raw else page.path
            target = target.resolve()
            if not within(target, ROOT):
                errors.append("link escapes site root: " + label)
                continue
            if target.is_dir():
                target /= "index.html"
            if not target.is_file():
                errors.append("missing local target: " + label)
                continue
            checked += 1
            fragment = unquote(parsed.fragment)
            if fragment and target in pages and fragment in pages[target].ids:
                continue
            if target.name == "browse.html":
                query = parse_qs(parsed.query)
                selected = query.get("file", ["README.md"])
                if len(selected) != 1:
                    errors.append("ambiguous source browser file: " + label)
                    continue
                source = (SOURCE / selected[0]).resolve()
                if not within(source, SOURCE) or not source.is_file():
                    errors.append("missing/invalid browser source file: " + label)
                    continue
                source_links += 1
                if fragment:
                    match = re.fullmatch(r"L(\d+)(?:-L(\d+))?", fragment)
                    if not match:
                        errors.append("invalid source line anchor: " + label)
                        continue
                    first = int(match.group(1))
                    last = int(match.group(2) or first)
                    count = len(source.read_text(encoding="utf-8").splitlines())
                    if not 1 <= first <= last <= count:
                        errors.append(f"source line outside 1..{count}: " + label)
                continue
            if not fragment:
                continue
            if target in pages:
                if fragment not in pages[target].ids:
                    errors.append("missing HTML anchor: " + label)
            elif re.fullmatch(r"L\d+(?:-L\d+)?", fragment):
                match = re.fullmatch(r"L(\d+)(?:-L(\d+))?", fragment)
                first = int(match.group(1))
                last = int(match.group(2) or first)
                count = len(target.read_text(encoding="utf-8").splitlines())
                if not 1 <= first <= last <= count:
                    errors.append(f"raw source line outside 1..{count}: " + label)
            elif target.suffix == ".md" and fragment not in markdown_anchors(target):
                errors.append("missing Markdown heading anchor: " + label)
    return checked, source_links


def check_manifest(errors):
    path = ROOT / "Source-Code" / "SOURCE_VERSION.json"
    if not path.is_file():
        errors.append("missing Source-Code/SOURCE_VERSION.json")
        return 0
    data = json.loads(path.read_text())
    if data.get("version") != VERSION:
        errors.append("wrong public source version")
    for field in ("source_commit", "source_tree"):
        if not re.fullmatch(r"[0-9a-f]{40}", data.get(field, "")):
            errors.append("invalid Git object identifier: " + field)
    archive = SOURCE.with_suffix(".zip")
    if not archive.is_file() or sha256(archive) != data.get("zip_sha256"):
        errors.append("source ZIP missing or hash mismatch")
    entries = data.get("files")
    if not isinstance(entries, list):
        errors.append("manifest files must be a list")
        return 0
    seen = set()
    for entry in entries:
        name = entry.get("path", "")
        target = (SOURCE / name).resolve()
        if not within(target, SOURCE):
            errors.append("manifest path outside source copy: " + name)
            continue
        key = target.relative_to(SOURCE).as_posix()
        if key in seen:
            errors.append("duplicate manifest path: " + name)
        seen.add(key)
        expected = entry.get("sha256", "")
        if not re.fullmatch(r"[0-9a-fA-F]{64}", str(expected)):
            errors.append("invalid SHA-256 in manifest: " + name)
        elif not target.is_file() or sha256(target) != expected.lower():
            errors.append("source manifest hash mismatch: " + name)
        elif target.stat().st_size != entry.get("bytes"):
            errors.append("source manifest size mismatch: " + name)
    actual = {p.relative_to(SOURCE).as_posix() for p in SOURCE.rglob("*") if p.is_file()}
    if not actual:
        errors.append("public source copy is empty")
    for missing in sorted(actual - seen):
        errors.append("source copy missing from manifest: " + missing)
    for extra in sorted(seen - actual):
        errors.append("manifest source file missing on disk: " + extra)
    if archive.is_file():
        with ZipFile(archive) as bundle:
            zipped = [p for p in bundle.namelist() if not p.endswith("/")]
            if sorted(zipped) != sorted(VERSION + "/" + name for name in actual):
                errors.append("source ZIP contents do not match the public source tree")
            else:
                for name in sorted(actual):
                    if bundle.read(VERSION + "/" + name) != (SOURCE / name).read_bytes():
                        errors.append("source ZIP data mismatch: " + name)
    return len(seen)


def check_parameters(pages, errors):
    rows = json.loads((SOURCE / "terpsichore" / "parameters.json").read_text())
    base = "Source-Code/parameters.html"
    table = pages.get(ROOT / base)
    keys = {"param-" + re.sub(r"[^A-Za-z0-9_-]", "-", row["name"]) for row in rows}
    if not rows or len(keys) != len(rows):
        errors.append("empty or duplicate TOML parameter IDs")
    if not table or {k for k in table.ids if k.startswith("param-")} != keys:
        errors.append("parameter table differs from bundled schema")
    raw = (SOURCE.parent / "assets" / "search-index.js").read_text().strip()
    index = json.loads(raw.removeprefix("window.bookIndex=").removesuffix(";"))
    indexed = set()
    for row in index:
        url, _, anchor = row["url"].partition("#")
        target = pages.get(ROOT / url)
        if not target or (anchor and anchor not in target.ids) or row["group"] not in GROUPS:
            errors.append("invalid search index entry: " + row["url"])
        if url == base and anchor:
            indexed.add(anchor)
    if indexed != keys:
        errors.append("parameter search index differs from bundled schema")
    return len(rows)


def check_private_copy(repository, errors):
    source = repository / VERSION
    if not source.is_dir():
        errors.append("source repository version directory not found: " + str(source))
        return 0
    if (repository / ".git").exists():
        manifest = json.loads((SOURCE.parent / "SOURCE_VERSION.json").read_text())
        commit = manifest.get("source_commit", "")
        if re.fullmatch(r"[0-9a-f]{40}", commit):
            for revision in ("HEAD", commit):
                tree = subprocess.check_output(["git", "-C", str(repository), "rev-parse",
                                                revision + ":" + VERSION]).decode().strip()
                if tree != manifest.get("source_tree"):
                    errors.append("private tree differs from source manifest: " + revision)
        result = subprocess.run(["git", "-C", str(repository), "ls-files", "-z", "--", VERSION],
                                capture_output=True, check=True)
        names = [Path(name).relative_to(VERSION).as_posix()
                 for name in result.stdout.decode().split("\0") if name]
    else:
        names = [p.relative_to(source).as_posix() for p in source.rglob("*") if p.is_file()]
    actual = {p.relative_to(SOURCE).as_posix() for p in SOURCE.rglob("*") if p.is_file()}
    expected = set(names)
    for name in sorted(expected - actual):
        errors.append("public copy lacks private source file: " + name)
    for name in sorted(actual - expected):
        errors.append("public copy has extra source file: " + name)
    for name in sorted(expected & actual):
        if (source / name).read_bytes() != (SOURCE / name).read_bytes():
            errors.append("private/public source differs: " + name)
    return len(expected)


def check_clean_tree(errors):
    cache_dirs = {"__pycache__", ".pytest_cache", ".mypy_cache", ".venv", "node_modules"}
    compiled = {".o", ".a", ".mod", ".pyc", ".pyo", ".so", ".dylib", ".dll", ".exe"}
    private_names = {"id_rsa", "id_dsa", "id_ecdsa", "id_ed25519", ".env", ".netrc", ".npmrc", "credentials"}
    secret = re.compile(rb"-----BEGIN (?:RSA |EC |OPENSSH |DSA )?PRIVATE KEY-----|gh[pousr]_[A-Za-z0-9]{36,}|github_pat_[A-Za-z0-9_]{40,}|AKIA[0-9A-Z]{16}")
    checked = 0
    for path in ROOT.rglob("*"):
        relative = path.relative_to(ROOT)
        if ".git" in relative.parts:
            continue
        if path.is_symlink():
            errors.append("symlink is not a portable published source file: " + relative.as_posix())
            continue
        if any(part in cache_dirs for part in relative.parts):
            errors.append("cache/dependency output in site: " + relative.as_posix())
            continue
        if path.name.startswith("._") or path.name in {".DS_Store", "tpr_ap.x"}:
            errors.append("generated/system file in site: " + relative.as_posix())
        if not path.is_file():
            continue
        checked += 1
        if path.suffix.lower() in compiled or path.name == "wout2terps":
            errors.append("compiled output in site: " + relative.as_posix())
        if path.name in private_names or path.suffix.lower() in {".pem", ".p12", ".pfx", ".key"}:
            errors.append("credential-like filename in site: " + relative.as_posix())
        if path.stat().st_size < 20_000_000 and secret.search(path.read_bytes()):
            errors.append("credential marker in site: " + relative.as_posix())
    return checked


def check_case_manifests(errors):
    count = 0
    for case in sorted(ROOT.glob("EX-*")):
        manifest = case / "DATA_MANIFEST.json"
        if not manifest.is_file():
            errors.append("missing case data manifest: " + case.name)
            continue
        entries = json.loads(manifest.read_text())["files"]
        for name, record in entries.items():
            target = (case / name).resolve()
            if not within(target, case) or not target.is_file():
                errors.append("invalid/missing case data file: " + case.name + "/" + name)
                continue
            count += 1
            if sha256(target) != record["sha256"] or target.stat().st_size != record["bytes"]:
                errors.append("case data hash mismatch: " + case.name + "/" + name)
        actual = {p.relative_to(case).as_posix() for p in case.rglob("*")
                  if p.is_file() and p.name not in {"DATA_MANIFEST.json", "index.html"}}
        if actual != set(entries):
            errors.append("case manifest does not cover published data: " + case.name)
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-repo", type=Path, help="optional TERPSICHORE-docs checkout")
    parser.add_argument("--report", type=Path, help="optional JSON report outside the site checkout")
    args = parser.parse_args()
    errors = []
    versions = {p.name for p in SOURCE.parent.glob("TERPSICHORE-lyh*")}
    if versions != {VERSION, VERSION + ".zip"}:
        errors.append("publish exactly one current source version and ZIP")
    required = {".nojekyll", "README.md", "index.html", "Source-Code"}
    names = {p.name for p in ROOT.iterdir() if p.name != ".git"}
    for name in sorted(required - names):
        errors.append("missing site root entry: " + name)
    for name in sorted(names - required):
        path = ROOT / name
        if not re.fullmatch(r"EX-[A-Za-z0-9_-]+", name) or not path.is_dir():
            errors.append("site root entry outside whitelist: " + name)
        elif not (path / "case.json").is_file() or not (path / "index.html").is_file():
            errors.append("case directory lacks case.json/index.html: " + name)
    pages = {}
    for path in sorted(ROOT.rglob("*.html")):
        if ".git" in path.relative_to(ROOT).parts:
            continue
        page = Page(path.resolve())
        page.feed(path.read_text(encoding="utf-8"))
        page.close()
        pages[path.resolve()] = page
        if page.groups != GROUPS:
            errors.append(f"wrong top-level navigation in {path.relative_to(ROOT)}: {page.groups}")
        for identifier, count in page.ids.items():
            if count > 1:
                errors.append(f"duplicate id in {path.relative_to(ROOT)}: {identifier}")
    if not pages:
        errors.append("no HTML pages found")
    links, source_links = check_links(pages, errors)
    files = check_clean_tree(errors)
    hashes = check_manifest(errors)
    parameters = check_parameters(pages, errors)
    case_hashes = check_case_manifests(errors)
    source_count = check_private_copy(args.source_repo.resolve(), errors) if args.source_repo else None
    report = {"status": "passed" if not errors else "failed", "html_pages": len(pages),
              "local_links": links, "source_browser_links": source_links,
              "source_hashes": hashes, "private_source_files": source_count,
              "case_data_hashes": case_hashes, "toml_parameters": parameters,
              "published_files": files, "errors": errors}
    if args.report:
        if within(args.report, ROOT):
            raise ValueError("--report must be outside the published site checkout")
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return bool(errors)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (BadZipFile, OSError, ValueError, subprocess.SubprocessError) as error:
        print(json.dumps({"status": "failed", "errors": [str(error)]}, ensure_ascii=False))
        sys.exit(1)
