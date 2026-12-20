"""Download official REINVENT4 priors from Zenodo record 15641297 (DOI 10.5281/zenodo.15641297)
with MD5 verification and SHA-256 manifest recording."""
from __future__ import annotations

import hashlib
import json
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
REINV_DIR = ROOT / "experiment" / "reinvent4_expansion"
PRIORS_DIR = REINV_DIR / "priors"
MANIFESTS_DIR = REINV_DIR / "manifests"

RECORD_ID = "15641297"
DOI = "10.5281/zenodo.15641297"
CONCEPT_DOI = "10.5281/zenodo.15641296"

PRIORS = [
    ("reinvent.prior", "f268eb072f4fca69ca9434768d3cd461", "Track C: De Novo RNN prior (ChEMBL)"),
    ("mol2mol_scaffold.prior", "601d09cba7f57b1c717be3afbc550b8f", "Track A1: Mol2Mol scaffold hopping"),
    ("mol2mol_scaffold_generic.prior", "d256fc90224e60bd84238697ada4a660", "Track A2: Mol2Mol generic scaffold hopping"),
    ("mol2mol_mmp.prior", "d9051a0309e6a58a0e5262b1ccb39bdf", "Track B1: Mol2Mol matched molecular pairs"),
    ("mol2mol_medium_similarity.prior", "78b75e478bfd7dcccee8ece010bc0b07", "Track B2: Mol2Mol medium similarity"),
]


def hashes_of_file(path: Path) -> tuple[str, str]:
    md5 = hashlib.md5()
    sha = hashlib.sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            md5.update(blk)
            sha.update(blk)
    return md5.hexdigest(), sha.hexdigest()


def main() -> None:
    PRIORS_DIR.mkdir(parents=True, exist_ok=True)
    MANIFESTS_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    records = []
    for fname, expected_md5, role in PRIORS:
        dst = PRIORS_DIR / fname
        url = f"https://zenodo.org/api/records/{RECORD_ID}/files/{fname}/content"
        if dst.exists():
            cur_md5, cur_sha = hashes_of_file(dst)
            if cur_md5 == expected_md5:
                print(f"[SKIP] {fname} already verified (md5={cur_md5})", flush=True)
                records.append({
                    "filename": fname,
                    "role": role,
                    "url": url,
                    "bytes": dst.stat().st_size,
                    "md5": cur_md5,
                    "expected_md5": expected_md5,
                    "md5_verified": True,
                    "sha256": cur_sha,
                })
                continue
        print(f"[GET] {fname} from {url} ...", flush=True)
        t1 = time.perf_counter()
        tmp = dst.with_suffix(dst.suffix + ".part")
        cmd = ["curl.exe", "-fSL", "--retry", "3", "-o", str(tmp), url]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"Failed downloading {fname}: {res.stderr}")
        tmp.replace(dst)
        cur_md5, cur_sha = hashes_of_file(dst)
        if cur_md5 != expected_md5:
            raise RuntimeError(f"MD5 mismatch for {fname}: got {cur_md5}, expected {expected_md5}")
        dt = time.perf_counter() - t1
        print(f"  -> OK ({dst.stat().st_size/1e6:.2f} MB in {dt:.1f}s, md5={cur_md5}, sha256={cur_sha[:16]}...)", flush=True)
        records.append({
            "filename": fname,
            "role": role,
            "url": url,
            "bytes": dst.stat().st_size,
            "md5": cur_md5,
            "expected_md5": expected_md5,
            "md5_verified": True,
            "sha256": cur_sha,
        })

    manifest = {
        "downloaded_utc": datetime.now(timezone.utc).isoformat(),
        "zenodo_concept_doi": CONCEPT_DOI,
        "zenodo_version_doi": DOI,
        "zenodo_record_id": RECORD_ID,
        "total_runtime_seconds": round(time.perf_counter() - t0, 2),
        "priors": records,
    }
    out = MANIFESTS_DIR / "priors_sha256_manifest.json"
    out.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"[DONE] All {len(records)} official priors verified & manifest saved to {out}")


if __name__ == "__main__":
    main()
