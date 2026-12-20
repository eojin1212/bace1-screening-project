"""Download and cache TDC training sets and external experimental validation datasets
for BBB, hERG, DILI, and AMES."""
from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
VAL_DIR = ROOT / "experiment" / "admet_external_validation"
RAW_DIR = VAL_DIR / "raw"

DIRECT_FILES = {
    # TDC training sets (Harvard Dataverse doi:10.7910/DVN/21LKWG)
    "tdc_bbb_martins.tab": "https://dataverse.harvard.edu/api/access/datafile/4259566",
    "tdc_herg.tab": "https://dataverse.harvard.edu/api/access/datafile/4259588",
    "tdc_dili.tab": "https://dataverse.harvard.edu/api/access/datafile/4259585",
    "tdc_ames.tab": "https://dataverse.harvard.edu/api/access/datafile/4259564",
    # External BBB: B3DB (Meng et al., 2021, Scientific Data)
    "b3db_classification.tsv": "https://raw.githubusercontent.com/theochem/B3DB/main/B3DB/B3DB_classification.tsv",
    # External DILI: FDA DILIst (Thakkar et al., 2020) curated SMILES
    "dilist_cleaned.csv": "https://raw.githubusercontent.com/tlee23-ic/GNN_DILI/main/chem_data/DILI/DILIst_standardised_cleaned.csv",
    "dili_goldstandard_1111.csv": "https://raw.githubusercontent.com/srijitseal/DILI/main/data/DILI_Goldstandard_1111.csv",
    # External AMES: OECD QSAR Toolbox regulatory datasets curated in Lui et al. (2023)
    "gmtames_ISSSTY.csv": "https://raw.githubusercontent.com/luiraym/gmtames/main/gmtames/data/master_datasets/master_dataset_curation/raw_datasets/ISSSTY.csv",
    "gmtames_MHLW.csv": "https://raw.githubusercontent.com/luiraym/gmtames/main/gmtames/data/master_datasets/master_dataset_curation/raw_datasets/MHLW.csv",
    "gmtames_EFSAP.csv": "https://raw.githubusercontent.com/luiraym/gmtames/main/gmtames/data/master_datasets/master_dataset_curation/raw_datasets/EFSAP.csv",
    "gmtames_OASIS.csv": "https://raw.githubusercontent.com/luiraym/gmtames/main/gmtames/data/master_datasets/master_dataset_curation/raw_datasets/OASIS.csv",
}

CHEMBL_API = "https://www.ebi.ac.uk/chembl/api/data/activity.json"
HERG_RAW_JSONL = RAW_DIR / "chembl_herg_ic50_raw.jsonl"


def download_file(name: str, url: str) -> None:
    dest = RAW_DIR / name
    if dest.exists() and dest.stat().st_size > 0:
        print(f"[cached] {name} ({dest.stat().st_size:,} bytes)", flush=True)
        return
    req = urllib.request.Request(url, headers={"User-Agent": "BACE-course-project/1.0"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=90) as r:
                data = r.read()
            tmp = dest.with_suffix(dest.suffix + ".tmp")
            tmp.write_bytes(data)
            tmp.replace(dest)
            print(f"[downloaded] {name} ({len(data):,} bytes)", flush=True)
            return
        except Exception as e:
            if attempt == 3:
                raise
            print(f"Retry {attempt+1} for {name}: {e}", flush=True)
            time.sleep(2 * (attempt + 1))


def fetch_chembl_herg() -> None:
    if HERG_RAW_JSONL.exists() and HERG_RAW_JSONL.stat().st_size > 0:
        n = sum(1 for _ in HERG_RAW_JSONL.open(encoding="utf-8"))
        print(f"[cached] {HERG_RAW_JSONL.name} ({n:,} records)", flush=True)
        return
    rows = []
    total = None
    page_size = 1000
    for offset in range(0, 1_000_000, page_size):
        query = urllib.parse.urlencode(
            {
                "target_chembl_id": "CHEMBL240",
                "standard_type": "IC50",
                "limit": page_size,
                "offset": offset,
            }
        )
        req = urllib.request.Request(
            f"{CHEMBL_API}?{query}",
            headers={"User-Agent": "BACE-course-project/1.0"},
        )
        for attempt in range(4):
            try:
                with urllib.request.urlopen(req, timeout=90) as r:
                    payload = json.load(r)
                break
            except Exception as e:
                if attempt == 3:
                    raise
                print(f"ChEMBL retry {attempt+1} at offset {offset}: {e}", flush=True)
                time.sleep(2 * (attempt + 1))
        page = payload.get("activities", [])
        total = payload.get("page_meta", {}).get("total_count", total)
        rows.extend(page)
        print(f"ChEMBL hERG fetched {len(rows):,} / {total}", flush=True)
        if not page or (total is not None and len(rows) >= total):
            break
        time.sleep(0.15)
    tmp = HERG_RAW_JSONL.with_suffix(".jsonl.tmp")
    with tmp.open("w", encoding="utf-8", newline="\n") as f:
        for row in rows:
            f.write(json.dumps(row, ensure_ascii=False) + "\n")
    tmp.replace(HERG_RAW_JSONL)
    print(f"[saved] {HERG_RAW_JSONL.name} ({len(rows):,} records)", flush=True)


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    for name, url in DIRECT_FILES.items():
        download_file(name, url)
    fetch_chembl_herg()


if __name__ == "__main__":
    main()
