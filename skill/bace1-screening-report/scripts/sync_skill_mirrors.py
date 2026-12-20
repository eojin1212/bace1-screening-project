#!/usr/bin/env python
"""Synchronize skill/bace1-screening-report/ identically to .opencode/skills/ and .agents/skills/
and verify 100% byte-for-byte SHA-256 parity across all three Skill discovery paths.

Usage:
  python skill/bace1-screening-report/scripts/sync_skill_mirrors.py [--verify-only]
"""
from __future__ import annotations

import argparse
import hashlib
import shutil
import sys
from pathlib import Path


def find_repo_root(start: Path) -> Path:
    cur = start.resolve()
    for p in [cur] + list(cur.parents):
        if (p / "opencode.json").exists():
            return p
    raise FileNotFoundError("Repository root (with opencode.json) not found.")


def dir_hashes(base: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    if not base.exists():
        return out
    for f in sorted(base.rglob("*")):
        if f.is_file() and "__pycache__" not in f.parts and not f.name.endswith(".pyc"):
            rel = str(f.relative_to(base)).replace("\\", "/")
            out[rel] = hashlib.sha256(f.read_bytes()).hexdigest()
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--verify-only", action="store_true")
    args = ap.parse_args()

    repo = find_repo_root(Path.cwd())
    src = repo / "skill" / "bace1-screening-report"
    mirrors = [
        repo / ".opencode" / "skills" / "bace1-screening-report",
        repo / ".agents" / "skills" / "bace1-screening-report",
    ]
    if not src.exists():
        print(f"[ERROR] Source skill folder missing: {src}", file=sys.stderr)
        sys.exit(1)

    if not args.verify_only:
        for m in mirrors:
            # No deletion: unexpected mirror files remain visible to parity verification.
            shutil.copytree(src, m, dirs_exist_ok=True, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))

    src_h = dir_hashes(src)
    ok = True
    for m in mirrors:
        mh = dir_hashes(m)
        if mh != src_h:
            print(f"[FAIL] Mirror mismatch: {m}", file=sys.stderr)
            ok = False
        else:
            print(f"[OK  ] Verified 100% SHA-256 parity ({len(mh)} files): {m.relative_to(repo)}")
    if not ok:
        sys.exit(1)
    print(f"[PASS] All 3 Skill locations identical ({len(src_h)} files each).")


if __name__ == "__main__":
    main()
