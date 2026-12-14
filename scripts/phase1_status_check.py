#!/usr/bin/env python3
"""Quick Phase 1 progress dashboard across Clinical, GDC Bulk, GEO Bulk, GPLs, and Single-Cell."""
from __future__ import annotations

from pathlib import Path

SECTIONS = [
    ("Harmonized Clinical Tables", Path("data_processed/clinical"), "*.csv"),
    ("GDC Downloaded Individual TSVs", Path("data_raw/gdc"), "*.tsv"),
    ("GDC Assembled STAR-Counts/TPM", Path("data_processed/expression"), "*.tsv.gz"),
    ("GEO Bulk Raw Downloads", Path("data_raw/geo_bulk"), "*.gz*"),
    ("GPL Annotation Files", Path("data_raw/gpl_annot"), "*"),
    ("Single-Cell Downloads", Path("data_raw/singlecell"), "*"),
    ("Standardized Clean Expression Matrices", Path("data_processed/expression_clean"), "*.rds"),
]


def main() -> None:
    print("================ PHASE 1 PROGRESS DASHBOARD ================")
    for title, folder, pat in SECTIONS:
        files = sorted([p for p in folder.rglob(pat) if p.is_file()]) if folder.exists() else []
        done = [p for p in files if not p.name.endswith(".part")]
        part = [p for p in files if p.name.endswith(".part")]
        tot_mb = sum(p.stat().st_size for p in files) / 1e6
        print(f"\n[{title}]  completed={len(done)}, in_progress={len(part)}, total={tot_mb:.2f} MB")
        for p in files[:20]:
            tag = "PART" if p.name.endswith(".part") else "OK  "
            print(f"  [{tag}] {p.name:58s} {p.stat().st_size/1e6:8.2f} MB")
        if len(files) > 20:
            print(f"  ... (+{len(files)-20} more files)")


if __name__ == "__main__":
    main()
