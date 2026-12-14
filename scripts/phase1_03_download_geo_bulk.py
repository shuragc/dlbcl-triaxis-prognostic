#!/usr/bin/env python3
"""
Phase 1C (Upgraded): Multi-threaded, HTTP-Range-resumable, smallest-first
downloader for all 12 core open-access GEO Bulk cohorts + official GPL annotations.

Notes:
- Supports HTTP Range resume on existing `.part` files (never wastes partial transfers).
- Downloads smallest high-impact cohorts FIRST (site cohorts + GPL570 + GOYA counts + GPLs),
  then large survival cohorts (GSE10846 48M, GSE87371 63M, GSE181063 99M, GSE117556 193M).
- Drops redundant GSE125966_GOYA_stranded_log2CPM.csv.gz (88 MB) since exact log2CPM is
  computed locally in 2s from GSE125966_GOYA_stranded_counts.csv.gz (16 MB) via edgeR.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import threading
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

RAW_GEO = Path("data_raw/geo_bulk")
RAW_GPL = Path("data_raw/gpl_annot")
RAW_GEO.mkdir(parents=True, exist_ok=True)
RAW_GPL.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (DLBCL-Phase1-GEO/2.0)"}
PRINT_LOCK = threading.Lock()


def log(msg: str) -> None:
    with PRINT_LOCK:
        print(msg, flush=True)


# Ordered smallest -> largest so Tier 1 site + RNA-seq + survival cohorts finish rapidly!
TIER1_TARGETS: list[tuple[str, str, str]] = [
    (
        "GSE61578_CN_input_to_gistic.seg.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE61nnn/GSE61578/suppl/GSE61578_CN_input_to_gistic.seg.txt.gz",
        "1.0M | Chapuy 2016 PCNSL/PTL/DLBCL CNV segments",
    ),
    (
        "GSE61578-GPL570_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE61nnn/GSE61578/matrix/GSE61578-GPL570_series_matrix.txt.gz",
        "3.9M | PCNSL 15 vs PTL 6 vs Nodal 5 GPL570",
    ),
    (
        "GSE182362-GPL17077_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE182nnn/GSE182362/matrix/GSE182362-GPL17077_series_matrix.txt.gz",
        "4.7M | Primary Gastric DLBCL pretreatment biopsies (N=16)",
    ),
    (
        "GSE11392_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11392/matrix/GSE11392_series_matrix.txt.gz",
        "7.5M | PCNSL 13 vs Nodal 11 vs Multi-Extranodal 19",
    ),
    (
        "GSE10524-GPL570_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE10nnn/GSE10524/matrix/GSE10524-GPL570_series_matrix.txt.gz",
        "7.8M | PTL 16 vs PCNSL 9 vs Nodal 15 GPL570",
    ),
    (
        "GSE34771_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE34nnn/GSE34771/matrix/GSE34771_series_matrix.txt.gz",
        "9.8M | PCNSL GPL570 with OS/KPS (N=34)",
    ),
    (
        "GSE98588_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98588/matrix/GSE98588_series_matrix.txt.gz",
        "9.9M | Chapuy DFCI Affymetrix GPL570 (N=137, C1-C5)",
    ),
    (
        "GSE23501_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE23nnn/GSE23501/matrix/GSE23501_series_matrix.txt.gz",
        "14M  | Shaknovich GPL570 (N=69, multi-organ + OS/PFS)",
    ),
    (
        "GSE125966_GOYA_stranded_counts.csv.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125966/suppl/GSE125966_GOYA_stranded_counts.csv.gz",
        "16M  | GOYA RNA-seq raw counts (N=553)",
    ),
]

TIER2_TARGETS: list[tuple[str, str, str]] = [
    (
        "GSE10846_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE10nnn/GSE10846/matrix/GSE10846_series_matrix.txt.gz",
        "48M  | LLMPP Affymetrix GPL570 (N=420, R-CHOP 233, LDH ratio+ENI+OS)",
    ),
    (
        "GSE87371_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87371/matrix/GSE87371_series_matrix.txt.gz",
        "63M  | LYSA Affymetrix GPL570 (N=223, OS+PFS)",
    ),
    (
        "GSE181063_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE181nnn/GSE181063/matrix/GSE181063_series_matrix.txt.gz",
        "99M  | HMRN Illumina DASL (N=1310, LymphGen+LDH+ENI+OS)",
    ),
    (
        "GSE117556_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE117nnn/GSE117556/matrix/GSE117556_series_matrix.txt.gz",
        "193M | REMoDL-B Illumina DASL (N=928, MHG/COO)",
    ),
]


def is_valid_gzip(path: Path) -> bool:
    if not path.exists() or path.stat().st_size < 1000:
        return False
    try:
        with open(path, "rb") as f:
            if f.read(2) != b"\x1f\x8b":
                return False
        with gzip.open(path, "rb") as gz:
            gz.read(64)
        return True
    except Exception:
        return False


def download_resumable(url: str, dest: Path, label: str = "", retries: int = 8, timeout: int = 90) -> bool:
    if dest.suffix == ".gz" and is_valid_gzip(dest):
        log(f"  [SKIP] {dest.name} ({dest.stat().st_size/1e6:.2f} MB)")
        return True
    if dest.suffix != ".gz" and dest.exists() and dest.stat().st_size > 1000:
        log(f"  [SKIP] {dest.name} ({dest.stat().st_size/1e6:.2f} MB)")
        return True

    tmp = dest.with_suffix(dest.suffix + ".part")
    use_range = True
    for attempt in range(1, retries + 1):
        try:
            existing = tmp.stat().st_size if (use_range and tmp.exists()) else 0
            req_headers = dict(HEADERS)
            if existing > 0:
                req_headers["Range"] = f"bytes={existing}-"
            req = urllib.request.Request(url, headers=req_headers)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                status = getattr(resp, "status", 200)
                mode = "ab" if (existing > 0 and status == 206) else "wb"
                if mode == "wb":
                    existing = 0
                cl = resp.headers.get("Content-Length")
                total = (existing + int(cl)) if (cl and cl.isdigit()) else None
                written = existing
                last_report = written
                with open(tmp, mode) as f:
                    while True:
                        chunk = resp.read(1024 * 32)
                        if not chunk:
                            break
                        f.write(chunk)
                        written += len(chunk)
                        if written - last_report >= 2 * 1024 * 1024:
                            pct = f" ({100*written/total:.0f}%)" if total else ""
                            log(f"    ... {dest.name}: {written/1e6:.1f} MB{pct}")
                            last_report = written
                if total is not None and written < total:
                    raise IOError(f"Short read {written}/{total} bytes")
            tmp.replace(dest)
            if dest.suffix == ".gz" and not is_valid_gzip(dest):
                dest.unlink()
                raise ValueError("Failed gzip header/integrity check")
            log(f"  [OK] {dest.name} ({dest.stat().st_size/1e6:.2f} MB)  [{label}]")
            return True
        except urllib.error.HTTPError as he:
            if he.code == 416 and tmp.exists():
                tmp.replace(dest)
                if dest.suffix != ".gz" or is_valid_gzip(dest):
                    log(f"  [OK-416] {dest.name} ({dest.stat().st_size/1e6:.2f} MB)")
                    return True
                dest.unlink()
            if he.code in (502, 503, 400):
                use_range = False
            log(f"  [WARN] {dest.name} attempt {attempt}/{retries} HTTP {he.code}: {he.reason}")
            time.sleep(min(30, 5 * attempt))
        except Exception as e:
            if attempt >= 2 and tmp.exists() and tmp.stat().st_size < 512 * 1024:
                use_range = False
            log(f"  [WARN] {dest.name} attempt {attempt}/{retries}: {e}")
            time.sleep(min(30, 5 * attempt))
    log(f"  [FAIL] {dest.name}")
    return False


def collect_needed_gpls() -> list[str]:
    gpls: set[str] = set()
    for p in Path("data_audit").glob("geo_*_metadata.csv"):
        if any(skip in p.name for skip in ["GSE182434", "GSE181304", "GSE175510", "GSE252455", "GSE252608", "GSE145043", "GSE182357", "GSE125966"]):
            continue
        with open(p, encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                pid = (row.get("platform_id") or "").strip()
                if pid.startswith("GPL") and pid not in ("GPL4012", "GPL6801", "GPL6400", "GPL14550", "GPL18086", "GPL21185", "GPL96"):
                    gpls.add(pid)
    return sorted(gpls)


def download_one_gpl(gpl: str) -> tuple[str, bool]:
    digits = gpl[3:]
    stub = f"GPL{digits[:-3]}nnn" if len(digits) > 3 else "GPLnnn"
    annot_url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{stub}/{gpl}/annot/{gpl}.annot.gz"
    if download_resumable(annot_url, RAW_GPL / f"{gpl}.annot.gz", label=f"GPL annot {gpl}", retries=2, timeout=60):
        return gpl, True
    # Use platform-only SOFT endpoint (~2-15 MB) instead of multi-GB family.soft.gz!
    self_url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl}&targ=self&form=text&view=full"
    out_txt = RAW_GPL / f"{gpl}_platform.soft"
    ok = download_resumable(self_url, out_txt, label=f"GPL self SOFT {gpl}", retries=5, timeout=120)
    return gpl, ok


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tier", choices=["1", "2", "all"], default="all")
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()

    targets = []
    if args.tier in ("1", "all"):
        targets.extend(TIER1_TARGETS)
    if args.tier in ("2", "all"):
        targets.extend(TIER2_TARGETS)

    log(f"=== Downloading GEO Bulk Tier={args.tier} ({len(targets)} files, workers={args.workers}) ===")
    status: dict[str, bool] = {}

    # Run Tier 1 first with polite stagger so NCBI FTP returns zero 503s
    if args.tier in ("1", "all"):
        log("--- Starting Tier 1 (<=16 MB: Site cohorts + Chapuy + Shaknovich + GOYA counts) ---")
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = {}
            for idx, (fn, u, role) in enumerate(TIER1_TARGETS):
                if idx > 0:
                    time.sleep(1.5)
                futs[ex.submit(download_resumable, u, RAW_GEO / fn, role)] = fn
            for fut in as_completed(futs):
                status[futs[fut]] = fut.result()

    # Download GPL platform annotation tables right after Tier 1
    gpls = collect_needed_gpls()
    log(f"--- Downloading GPL Platform Annotations ({gpls}) ---")
    gpl_status: dict[str, bool] = {}
    with ThreadPoolExecutor(max_workers=min(args.workers, len(gpls) or 1)) as ex:
        futs = {}
        for idx, g in enumerate(gpls):
            if idx > 0:
                time.sleep(1.5)
            futs[ex.submit(download_one_gpl, g)] = g
        for fut in as_completed(futs):
            g, ok = fut.result()
            gpl_status[g] = ok

    if args.tier in ("2", "all"):
        log("--- Starting Tier 2 (48-193 MB: GSE10846, GSE87371, GSE181063, GSE117556) ---")
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = {}
            for idx, (fn, u, role) in enumerate(TIER2_TARGETS):
                if idx > 0:
                    time.sleep(1.5)
                futs[ex.submit(download_resumable, u, RAW_GEO / fn, role)] = fn
            for fut in as_completed(futs):
                status[futs[fut]] = fut.result()

    with open(RAW_GEO / "download_status.json", "w", encoding="utf-8") as f:
        json.dump({"bulk_targets": status, "gpls": gpl_status}, f, indent=2)
    log("[DONE] GEO Bulk & GPL download complete!")


if __name__ == "__main__":
    main()
