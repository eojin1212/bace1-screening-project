"""Official external asset downloader & SHA-256 / MD5 verifier for full GPU pipeline reproduction.

Usage:
  python scripts/fetch_external_assets.py --info                      # Print official URLs, Docker digest & Release checksums
  python scripts/fetch_external_assets.py --download-priors           # Download 5 REINVENT4 priors from Zenodo 10.5281/zenodo.15641297 & verify MD5+SHA-256
  python scripts/fetch_external_assets.py --verify-release-dir <dir>  # Verify downloaded GitHub Release assets against SHA-256 manifest
"""
from __future__ import annotations

import argparse
import hashlib
import json
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
PRIORS_MANIFEST = REPO_ROOT / "experiment/reinvent4_expansion/manifests/priors_sha256_manifest.json"
RELEASE_MANIFEST = REPO_ROOT / "experiment/final_audit_remediation/reproducibility/release_assets_manifest.json"
DOCKER_MANIFEST = REPO_ROOT / "experiment/final_audit_remediation/reproducibility/docker_and_environment_manifest.json"
PRIORS_DIR = REPO_ROOT / "experiment/reinvent4_expansion/priors"


def hash_file(path: Path, algo: str) -> str:
    h = hashlib.new(algo)
    with path.open("rb") as fh:
        for blk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(blk)
    return h.hexdigest()


def print_info() -> None:
    dm = json.loads(DOCKER_MANIFEST.read_text(encoding="utf-8"))
    pm = json.loads(PRIORS_MANIFEST.read_text(encoding="utf-8"))
    rm = json.loads(RELEASE_MANIFEST.read_text(encoding="utf-8"))

    print("=== 1. Pinned GNINA Docker Image ===")
    print(f"  docker pull gnina/gnina@{dm['docker_gnina']['digest']}")
    print("\n=== 2. Official REINVENT4 Priors (Zenodo DOI 10.5281/zenodo.15641297, 344 MB total) ===")
    for p in pm["priors"]:
        print(f"  - {p['filename']:34s} ({p['bytes']/1e6:5.1f} MB)  sha256={p['sha256'][:16]}...")
    print("  Run: python scripts/fetch_external_assets.py --download-priors")
    print("\n=== 3. Official Raw External Data Sources (Not Redistributed in Git) ===")
    print("  - ChEMBL 37 SMILES : https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/")
    print("  - B3DB (CC BY 4.0) : https://github.com/theochem/B3DB (Meng et al., Sci. Data 2021)")
    print("  - FDA DILIst (PD)  : https://www.fda.gov/science-research/liver-toxicity-knowledge-base-ltkb/drug-induced-liver-injury-severity-and-toxicity-dilist-dataset")
    print("  - OECD Ames        : Lui et al., Chem. Res. Toxicol. 2023")
    print("\n=== 4. Optional GitHub Release Large Derived Assets (v1.0-large-artifacts) ===")
    for a in rm["assets"]:
        print(f"  - {a['filename']:44s} ({a['mb']:6.2f} MB)  sha256={a['sha256'][:16]}...")


def download_priors() -> None:
    pm = json.loads(PRIORS_MANIFEST.read_text(encoding="utf-8"))
    PRIORS_DIR.mkdir(parents=True, exist_ok=True)
    for item in pm["priors"]:
        dst = PRIORS_DIR / item["filename"]
        if dst.exists() and hash_file(dst, "sha256") == item["sha256"]:
            print(f"[SKIP] {item['filename']} already present and SHA-256 verified.")
            continue
        print(f"[GET ] Downloading {item['filename']} ({item['bytes']/1e6:.1f} MB) from Zenodo...", flush=True)
        tmp = dst.with_suffix(dst.suffix + ".part")
        urllib.request.urlretrieve(item["url"], tmp)
        got_md5 = hash_file(tmp, "md5")
        got_sha = hash_file(tmp, "sha256")
        if got_md5 != item["expected_md5"] or got_sha != item["sha256"]:
            tmp.unlink(missing_ok=True)
            raise RuntimeError(f"Checksum mismatch for {item['filename']}: md5={got_md5}, sha256={got_sha}")
        tmp.replace(dst)
        print(f"[OK  ] Verified MD5 + SHA-256 for {item['filename']}")


def verify_release_dir(rel_dir: Path) -> None:
    rm = json.loads(RELEASE_MANIFEST.read_text(encoding="utf-8"))
    ok_all = True
    for a in rm["assets"]:
        fp = rel_dir / a["filename"]
        if not fp.exists():
            print(f"[MISS] {a['filename']}")
            ok_all = False
            continue
        got = hash_file(fp, "sha256")
        if got == a["sha256"]:
            print(f"[OK  ] {a['filename']} ({a['mb']:.2f} MB) SHA-256 match")
        else:
            print(f"[FAIL] {a['filename']} expected={a['sha256']} got={got}")
            ok_all = False
    if not ok_all:
        raise SystemExit(1)
    print("[PASS] All GitHub Release assets verified 100%.")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--info", action="store_true")
    ap.add_argument("--download-priors", action="store_true")
    ap.add_argument("--verify-release-dir", type=Path, default=None)
    args = ap.parse_args()
    if args.download_priors:
        download_priors()
    if args.verify_release_dir is not None:
        verify_release_dir(args.verify_release_dir)
    if args.info or (not args.download_priors and args.verify_release_dir is None):
        print_info()


if __name__ == "__main__":
    main()
