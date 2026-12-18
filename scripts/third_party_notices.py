#!/usr/bin/env python3
"""Write THIRD_PARTY_LICENSES.md: the notices pysamx's release wheels must carry.

Two parts:
  1. Upstream projects whose behaviour, algorithms, or API contracts are ported or
     mirrored by pysamx and its underlying samx-core engine (texts in licenses/).
  2. Every non-workspace Rust crate linked into the `pysamx._pysamx` extension module
     on any release target (normal dependencies only; build scripts, proc-macros, and
     dev-dependencies are not shipped), with the license files the crate ships.

Needs cargo and a fetched registry (stdlib only):
  python3 scripts/third_party_notices.py          # rewrite THIRD_PARTY_LICENSES.md
  python3 scripts/third_party_notices.py --check  # exit 1 if it is out of date
Rerun after any Cargo.lock change.
"""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "THIRD_PARTY_LICENSES.md"
TARGETS = [
    "x86_64-unknown-linux-gnu",
    "x86_64-unknown-linux-musl",
    "aarch64-unknown-linux-gnu",
    "x86_64-pc-windows-msvc",
    "aarch64-apple-darwin",
    "x86_64-apple-darwin",
]
# Crates whose published package ships no license file: fallback to repo copy.
FALLBACK = {
    "noodles": "licenses/noodles.txt",
    "samx-core": "LICENSE-MIT",
}
LICENSE_FILE = re.compile(
    r"^(LICEN[CS]E|COPYING|COPYRIGHT|NOTICE|UNLICENSE)([-_.].*)?$", re.I
)

PORTED = [
    (
        "pysam 0.24.1",
        "licenses/pysam-0.24.1.txt",
        "Python API surface, object contracts, method signatures, and differential "
        "parity verification follow pysam 0.24.1.",
    ),
    (
        "samtools 1.25",
        "licenses/samtools-1.25.txt",
        "Command behaviour, option handling, messages, and algorithms used through "
        "samx-core and the samtools CLI wrappers are ported from samtools' C sources.",
    ),
    (
        "htslib 1.25",
        "licenses/htslib-1.25.txt",
        "Pileup, BAQ, filter expressions, BGZF block layout, CRAM handling, region "
        "and index logic, and alignment record semantics in samx-core are ported "
        "from htslib's C sources.",
    ),
    (
        "htscodecs (bundled with htslib 1.25)",
        "licenses/htscodecs.txt",
        "samx-core's CRAM writer rANS 4x16 order-0/1 encoder follows htscodecs' "
        "scalar `rans_compress_O0_4x16` / `rans_compress_O1_4x16`.",
    ),
]


def metadata(target: str) -> dict:
    out = subprocess.run(
        [
            "cargo",
            "metadata",
            "--format-version",
            "1",
            "--locked",
            "--filter-platform",
            target,
        ],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    return json.loads(out)


def shipped_packages() -> dict[str, dict]:
    """Package id -> package, for every non-workspace crate linked into pysamx-py."""
    found: dict[str, dict] = {}
    for target in TARGETS:
        meta = metadata(target)
        pkgs = {p["id"]: p for p in meta["packages"]}
        members = set(meta["workspace_members"])
        nodes = {n["id"]: n for n in meta["resolve"]["nodes"]}
        root = next(i for i in members if pkgs[i]["name"] == "pysamx-py")
        stack, seen = [root], {root}
        while stack:
            for dep in nodes[stack.pop()]["deps"]:
                if not any(k["kind"] is None for k in dep["dep_kinds"]):
                    continue  # build- or dev-only: not in the wheel
                if any("proc-macro" in t["kind"] for t in pkgs[dep["pkg"]]["targets"]):
                    continue  # runs in the compiler only
                if dep["pkg"] not in seen:
                    seen.add(dep["pkg"])
                    stack.append(dep["pkg"])
        for i in seen - members:
            found[i] = pkgs[i]
    return found


def license_files(pkg: dict) -> list[Path]:
    base = Path(pkg["manifest_path"]).parent
    dirs = [base]
    if pkg["name"].endswith("-sys"):
        sub = sorted(d for d in base.iterdir() if d.is_dir())
        dirs += sub
        for d in sub:
            dirs += sorted(d2 for d2 in d.iterdir() if d2.is_dir())
    files = [
        f
        for d in dirs
        for f in sorted(d.iterdir())
        if f.is_file() and LICENSE_FILE.match(f.name)
    ]
    if pkg.get("license_file"):
        lf = base / pkg["license_file"]
        if lf.is_file() and lf not in files:
            files.insert(0, lf)
    if not files:
        for prefix, path in FALLBACK.items():
            if pkg["name"] == prefix or pkg["name"].startswith(prefix + "-"):
                files = [ROOT / path]
    return files


def render() -> str:
    out = [
        "# Third-party licenses\n",
        "pysamx is licensed under MIT OR Apache-2.0 (`LICENSE-MIT`, `LICENSE-APACHE`). "
        "It mirrors the upstream projects below and links the Rust crates listed after "
        "them into its compiled extension wheels. Their copyright notices and license "
        "terms follow. Generated by `scripts/third_party_notices.py`; do not edit by hand.\n",
        "## Upstream & ported projects\n",
    ]
    for name, path, what in PORTED:
        text = (ROOT / path).read_text(encoding="utf-8").strip()
        out.append(f"### {name}\n\n{what}\n\n```text\n{text}\n```\n")

    pkgs = sorted(shipped_packages().values(), key=lambda p: (p["name"], p["version"]))
    groups: dict[str, dict] = {}
    missing = []
    out.append("## Rust crates\n")
    out.append("| Crate | Version | License |\n|---|---|---|")
    for p in pkgs:
        out.append(f"| {p['name']} | {p['version']} | {p.get('license') or 'see below'} |")
        files = license_files(p)
        if not files:
            missing.append(p)
        for f in files:
            text = f.read_text(encoding="utf-8", errors="replace").strip()
            h = hashlib.sha256(" ".join(text.split()).encode()).hexdigest()
            g = groups.setdefault(h, {"text": text, "crates": []})
            label = f"{p['name']} {p['version']}"
            base = Path(p["manifest_path"]).parent
            if f.is_relative_to(base) and len(f.relative_to(base).parts) > 1:
                label += f" (`{f.relative_to(base).as_posix()}`)"
            if label not in g["crates"]:
                g["crates"].append(label)
    out.append("")
    if missing:
        out.append(
            "Crates that ship no license file (terms are their SPDX license expression):\n"
        )
        out += [f"- {p['name']} {p['version']}: {p.get('license')}" for p in missing]
        out.append("")
    out.append("### License texts\n")
    for g in sorted(groups.values(), key=lambda g: g["crates"][0]):
        out.append(f"**Used by:** {', '.join(g['crates'])}\n\n```text\n{g['text']}\n```\n")
    return "\n".join(out).rstrip() + "\n"


def main() -> int:
    text = render()
    if "--check" in sys.argv[1:]:
        if not OUT.exists() or OUT.read_text(encoding="utf-8") != text:
            print(
                "THIRD_PARTY_LICENSES.md is out of date: run python3 scripts/third_party_notices.py"
            )
            return 1
        return 0
    OUT.write_text(text, encoding="utf-8")
    print(f"wrote {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
