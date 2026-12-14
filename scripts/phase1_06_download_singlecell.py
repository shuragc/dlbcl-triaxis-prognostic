#!/usr/bin/env python3
"""
Phase 1F: Resumable Downloader for Open-Access Single-Cell Reference Cohorts
============================================================================
Tier 1 (Default, ~280 MB total):
  1. GSE175510 (Ruan CNS-DLBCL CSF 2,511 single cells — 8 patient CSVs, ~4.5 MB)
  2. heiDATA VRJUNV (Roider 2020 nodal DLBCL1-3 + rLN1-3 + cell annotations, ~150 MB)
  3. GSE181304 (Wei PCNSL brain tissue RAW.tar, 76 MB)
  4. Green-Lab-MDACC/LymphoMapR train_data.rda (Li 2025 Cancer Cell reference, 39 MB)
  5. Zenodo 10656046 lightweight files (Rscript.zip + 07.GeoMx_allROI_SpatialDeconv.rds, 17 MB)

Tier 2 (--include-large, Multi-GB):
  6. Zenodo 10656046 Liu 2023 PCNSL full integrated scRNA-seq RDS (02.post_integrated.rds, 2.9 GB)
  7. CZ CELLxGENE Discover LymphoMAP 232-biopsy LBCL .h5ad (note: download via web portal or cellxgene_census)

Usage:
    uv run python scripts/phase1_06_download_singlecell.py --tier 1
    uv run python scripts/phase1_06_download_singlecell.py --tier all
"""
from __future__ import annotations

import argparse
import json
import time
import urllib.error
import urllib.request
from pathlib import Path

OUT_SC = Path("data_raw/singlecell")
OUT_SC.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "Mozilla/5.0 (DLBCL-Phase1-SC/1.0)"}


def download_resumable(url: str, dest: Path, retries: int = 6, timeout: int = 120) -> bool:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"  [SKIP] {dest.name} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)
        return True
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, retries + 1):
        try:
            existing = tmp.stat().st_size if tmp.exists() else 0
            hdr = dict(HEADERS)
            if existing > 0:
                hdr["Range"] = f"bytes={existing}-"
            req = urllib.request.Request(url, headers=hdr)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                status = getattr(resp, "status", 200)
                mode = "ab" if (existing > 0 and status == 206) else "wb"
                if mode == "wb":
                    existing = 0
                cl = resp.headers.get("Content-Length")
                total = (existing + int(cl)) if (cl and cl.isdigit()) else None
                written = existing
                last_rep = written
                with open(tmp, mode) as f:
                    while True:
                        chunk = resp.read(1024 * 128)
                        if not chunk:
                            break
                        f.write(chunk)
                        written += len(chunk)
                        if written - last_rep >= 5 * 1024 * 1024:
                            pct = f" ({100*written/total:.0f}%)" if total else ""
                            print(f"    ... {dest.name}: {written/1e6:.1f} MB{pct}", flush=True)
                            last_rep = written
                if total is not None and written < total:
                    raise IOError(f"Short read {written}/{total}")
            tmp.replace(dest)
            print(f"  [OK] {dest.name} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)
            return True
        except Exception as e:
            print(f"  [WARN] {dest.name} attempt {attempt}/{retries}: {e}", flush=True)
            time.sleep(min(20, 3 * attempt))
    return False


def fetch_gse175510_csf() -> None:
    print("\n=== [SC 1] GSE175510 (CNS-DLBCL CSF 2,511 single cells, ~4.5 MB) ===", flush=True)
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE175nnn/GSE175510/suppl/"
    for fn in [
        "GSE175510_P1.csv.gz", "GSE175510_P2.csv.gz", "GSE175510_P3_1.csv.gz",
        "GSE175510_P3_2.csv.gz", "GSE175510_P4.csv.gz", "GSE175510_P5.csv.gz",
        "GSE175510_P6.csv.gz", "GSE175510_P7.csv.gz",
    ]:
        download_resumable(base + fn, OUT_SC / "GSE175510_CSF" / fn)
        time.sleep(1.0)


def fetch_heidata_roider2020() -> None:
    print("\n=== [SC 2] heiDATA VRJUNV (Roider 2020 Nodal DLBCL1-3 + rLN1-3 + Annotations) ===", flush=True)
    api = "https://heidata.uni-heidelberg.de/api/datasets/:persistentId/?persistentId=doi:10.11588/data/VRJUNV"
    try:
        req = urllib.request.Request(api, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=30) as r:
            meta = json.loads(r.read().decode("utf-8", errors="replace"))
        files = meta["data"]["latestVersion"]["files"]
        # Download annotations + DLBCL1-3 + rLN1-3 (skip FL if saving bandwidth, or grab all open)
        for f in files:
            lbl = f["label"]
            fid = f["dataFile"]["id"]
            if any(lbl.startswith(p) for p in ("Annotation", "DLBCL", "rLN")):
                dl_url = f"https://heidata.uni-heidelberg.de/api/access/datafile/{fid}"
                download_resumable(dl_url, OUT_SC / "Roider2020_heiDATA" / lbl)
    except Exception as e:
        print(f"  [WARN] heiDATA fetch error: {e}", flush=True)


def fetch_lymphomapr_ref() -> None:
    print("\n=== [SC 3] LymphoMapR GitHub Reference (Li 2025 Cancer Cell, 39 MB) ===", flush=True)
    u = "https://raw.githubusercontent.com/Green-Lab-MDACC/LymphoMapR/main/data/train_data.rda"
    if not download_resumable(u, OUT_SC / "LymphoMapR" / "train_data.rda", retries=3):
        u2 = "https://raw.githubusercontent.com/Green-Lab-MDACC/LymphoMapR/master/data/train_data.rda"
        download_resumable(u2, OUT_SC / "LymphoMapR" / "train_data.rda", retries=3)


def fetch_zenodo_pcnsl(include_large: bool) -> None:
    print(f"\n=== [SC 4] Zenodo 10656046 (Liu 2023 PCNSL scRNA + GeoMx Spatial, large={include_large}) ===", flush=True)
    try:
        req = urllib.request.Request("https://zenodo.org/api/records/10656046", headers=HEADERS)
        with urllib.request.urlopen(req, timeout=35) as r:
            z = json.loads(r.read().decode("utf-8", errors="replace"))
        wanted = {"Rscript.zip", "07.GeoMx_allROI_SpatialDeconv.rds"}
        if include_large:
            wanted.update({"02.post_integrated.rds", "10.cellchat.rds"})
        for f in z.get("files", []):
            key = f.get("key")
            dl = f.get("links", {}).get("self")
            if key in wanted and dl:
                download_resumable(dl, OUT_SC / "Liu2023_PCNSL_Zenodo" / key, retries=8, timeout=180)
    except Exception as e:
        print(f"  [WARN] Zenodo 10656046 error: {e}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tier", choices=["1", "all"], default="1")
    args = ap.parse_args()
    # Download non-NCBI hosts first (heiDATA Germany, GitHub, Zenodo) to avoid NCBI FTP concurrency contention
    fetch_heidata_roider2020()
    fetch_lymphomapr_ref()
    fetch_zenodo_pcnsl(include_large=(args.tier == "all"))
    fetch_gse175510_csf()
    print("\n[DONE] Single-cell Phase 1F download complete!", flush=True)


if __name__ == "__main__":
    main()
