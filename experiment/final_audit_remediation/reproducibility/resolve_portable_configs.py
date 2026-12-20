"""Materialize runnable local REINVENT4 TOML configs from portable {{REPO_ROOT}} templates.
Usage: python resolve_portable_configs.py [--out-dir <target_dir>]
"""
from __future__ import annotations
import argparse
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
PORTABLE = Path(__file__).resolve().parent / "portable_configs"

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, default=PORTABLE / "_resolved_local")
    args = ap.parse_args()
    root_str = str(REPO_ROOT).replace("\\", "/")
    n = 0
    for sub in ("pilots", "production"):
        (args.out_dir / sub).mkdir(parents=True, exist_ok=True)
        for src in sorted((PORTABLE / sub).glob("*.toml")):
            txt = src.read_text(encoding="utf-8").replace("{{REPO_ROOT}}", root_str)
            (args.out_dir / sub / src.name).write_text(txt, encoding="utf-8")
            n += 1
    print(f"Materialized {n} local TOML configs for REPO_ROOT={root_str} -> {args.out_dir}")

if __name__ == "__main__":
    main()
