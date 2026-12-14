#!/usr/bin/env python3
"""
Phase 1A: Download open-access LymphGen 7-class, genomic, and clinical label tables.
Saves into data_raw/labels/ with automatic retries and resume support.
"""
from __future__ import annotations

import json
import re
import time
import urllib.error
import urllib.request
from pathlib import Path

OUT = Path("data_raw/labels")
OUT.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) DLBCL-Phase1/1.0"}


def download_file(url: str, dest: Path, retries: int = 3, timeout: int = 45) -> bool:
    if dest.exists() and dest.stat().st_size > 100:
        print(f"  [SKIP] {dest.name} already exists ({dest.stat().st_size/1e3:.1f} KB)", flush=True)
        return True
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                data = r.read()
            if len(data) < 50:
                raise ValueError(f"Suspiciously small payload ({len(data)} bytes)")
            dest.write_bytes(data)
            print(f"  [OK] {dest.name} ({len(data)/1e3:.1f} KB)", flush=True)
            return True
        except Exception as e:
            print(f"  [WARN] {dest.name} attempt {attempt}/{retries} failed: {e}", flush=True)
            time.sleep(2 * attempt)
    return False


def fetch_wright2020_pmc() -> None:
    print("\n=== [1/3] Fetching Wright 2020 (Cancer Cell, PMC8459709) LymphGen Supplementary Tables ===", flush=True)
    # Try direct PMC / NIHMS / EuropePMC supplementary endpoints
    candidates = [
        ("Wright2020_TableS1.xlsx", "https://pmc.ncbi.nlm.nih.gov/articles/instance/8459709/bin/NIHMS1733130-supplement-Supple_table_S1.xlsx"),
        ("Wright2020_TableS1_alt.xlsx", "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8459709/bin/NIHMS1733130-supplement-Supple_table_S1.xlsx"),
    ]
    got_s1 = False
    for name, url in candidates:
        if download_file(url, OUT / "Wright2020_TableS1.xlsx", retries=2, timeout=40):
            got_s1 = True
            break

    # Also scrape PMC8459709 page or Europe PMC supplementary zip to find exact filenames
    if not got_s1:
        print("  -> Inspecting PMC8459709 HTML & Europe PMC supplementary files ...", flush=True)
        for page_u in [
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC8459709/",
            "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8459709/supplementaryFiles",
        ]:
            try:
                req = urllib.request.Request(page_u, headers=HEADERS)
                with urllib.request.urlopen(req, timeout=40) as r:
                    raw = r.read()
                if "supplementaryFiles" in page_u and raw[:2] == b"PK":
                    zpath = OUT / "PMC8459709_supp_files.zip"
                    zpath.write_bytes(raw)
                    print(f"  [OK] Downloaded Europe PMC supplementary ZIP ({len(raw)/1e6:.2f} MB) -> {zpath}", flush=True)
                    got_s1 = True
                    break
                html = raw.decode("utf-8", errors="replace")
                xlsx_links = sorted(set(re.findall(r'href="([^"]+\.(?:xlsx|xls|zip|tsv|csv))"', html, re.I)))
                print(f"  Found {len(xlsx_links)} links on {page_u}: {xlsx_links[:10]}", flush=True)
                for l in xlsx_links:
                    full = l if l.startswith("http") else ("https://pmc.ncbi.nlm.nih.gov" + l if l.startswith("/") else "https://pmc.ncbi.nlm.nih.gov/articles/PMC8459709/" + l)
                    fname = full.split("/")[-1].split("?")[0]
                    if "s1" in fname.lower() or "table" in fname.lower() or "mmc" in fname.lower():
                        download_file(full, OUT / f"Wright2020_{fname}", retries=2)
            except Exception as e:
                print(f"  [WARN] {page_u}: {e}", flush=True)

    # Also try Staudt Lab / NCI LymphGen flat files or Zenodo 3698842
    try:
        req = urllib.request.Request("https://zenodo.org/api/records/3698842", headers=HEADERS)
        with urllib.request.urlopen(req, timeout=30) as r:
            z = json.loads(r.read().decode("utf-8", errors="replace"))
        for f in z.get("files", []):
            key = f.get("key", "")
            dl = f.get("links", {}).get("self", "")
            if dl and key:
                download_file(dl, OUT / f"Zenodo3698842_{key}", retries=2, timeout=60)
    except Exception as e:
        print(f"  [WARN] Zenodo 3698842 unavailable right now: {e}", flush=True)


def fetch_github_labels() -> None:
    print("\n=== [2/3] Fetching Roider 2024 & HMRN Lacy 2020 Open GitHub Clinical/Genomic Tables ===", flush=True)
    roider_base = "https://raw.githubusercontent.com/Huber-group-EMBL/CITEseqLN-Tcells/main/data/"
    for fn in [
        "MetaData_Schmitz_2018.txt",
        "MetaData_Chapuy_2018.txt",
        "SomaticVariants_Chapuy2018.txt",
        "metaData.csv",
    ]:
        download_file(roider_base + fn, OUT / f"Roider2024_{fn}")

    hmrn_url = "https://raw.githubusercontent.com/ecsg-uoy/DLBCLGenomicSubtyping/master/data/genomic_data.csv"
    if not download_file(hmrn_url, OUT / "HMRN_Lacy2020_genomic_data.csv", retries=2):
        download_file(
            "https://raw.githubusercontent.com/ecsg-uoy/DLBCLGenomicSubtyping/main/data/genomic_data.csv",
            OUT / "HMRN_Lacy2020_genomic_data.csv",
            retries=2,
        )


def fetch_lymphomap_and_lgsig_refs() -> None:
    print("\n=== [3/3] Checking LymphoMapR GitHub & Staudt Mendeley Metadata ===", flush=True)
    # Download Staudt 2026 Mendeley validation sample CSV + README (tiny files!)
    for fname, u in [
        ("Staudt2026_Mendeley_files.json", "https://data.mendeley.com/public-api/datasets/r2jjfxjv36/files?folder_id=root&version=1"),
    ]:
        download_file(u, OUT / fname, retries=2)


def main() -> None:
    fetch_wright2020_pmc()
    fetch_github_labels()
    fetch_lymphomap_and_lgsig_refs()
    print("\n=== Phase 1A downloaded files ===", flush=True)
    for p in sorted(OUT.glob("*")):
        print(f"  {p.name:48s} {p.stat().st_size/1e3:9.1f} KB", flush=True)


if __name__ == "__main__":
    main()
