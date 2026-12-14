#!/usr/bin/env python3
"""Deep inspection of audited open DLBCL metadata + CELLxGENE retry + companion portals."""
from __future__ import annotations

import csv
import json
import re
import time
import urllib.request
from collections import Counter
from pathlib import Path

AUDIT_DIR = Path("data_audit")
HEADERS = {"User-Agent": "DLBCL-Open-Metadata-Auditor/1.0"}


def read_csv(path: Path) -> list[dict[str, str]]:
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def inspect_csv_cols(fname: str, key_cols: list[str] | None = None) -> None:
    p = AUDIT_DIR / fname
    if not p.exists():
        print(f"[MISS] {fname}")
        return
    rows = read_csv(p)
    cols = list(rows[0].keys()) if rows else []
    print(f"\n--- {fname} (N={len(rows)}) ---")
    print(f"Columns ({len(cols)}): {cols}")
    if key_cols is None:
        key_cols = [c for c in cols if c not in {"geo_accession", "title", "organism_ch1", "platform_id", "submitter_id"}]
    for c in key_cols:
        if c not in cols:
            continue
        vals = [r.get(c, "").strip() or "MISSING" for r in rows]
        cnt = Counter(vals)
        if len(cnt) <= 25:
            print(f"  {c}: {dict(cnt.most_common(25))}")
        else:
            print(f"  {c} (unique={len(cnt)}): top 10 = {dict(cnt.most_common(10))}")


def check_cellxgene() -> list[dict]:
    print("\n=== Retrying CZ CELLxGENE Discover API ===")
    endpoints = [
        "https://api.cellxgene.czis.ai/curation/v1/collections?visibility=PUBLIC",
        "https://api.cellxgene.czis.ai/dp/v1/collections/index",
    ]
    for url in endpoints:
        for attempt in range(2):
            try:
                req = urllib.request.Request(url, headers=HEADERS)
                with urllib.request.urlopen(req, timeout=40) as resp:
                    data = json.loads(resp.read().decode("utf-8", errors="replace"))
                print(f"  [OK] {url} -> {len(data)} collections")
                kw = ["lymphoma", "dlbcl", "lbcl", "lymphomap", "b-cell", "germinal center", "lymph node"]
                hits = []
                for col in data:
                    blob = " ".join([
                        str(col.get("name", "")),
                        str(col.get("description", "")),
                        " ".join(str(d.get("title", "")) for d in col.get("datasets", [])),
                    ]).lower()
                    if any(k in blob for k in ["lymphoma", "dlbcl", "lbcl", "lymphomap"]):
                        hits.append(col)
                print(f"  Lymphoma-matching collections: {len(hits)}")
                saved = []
                for col in hits:
                    cid = col.get("collection_id") or col.get("id")
                    name = col.get("name")
                    doi = col.get("doi")
                    print(f"\n  Collection: {name} | id={cid} | doi={doi}")
                    ds_out = []
                    for d in col.get("datasets", []):
                        tissues = [t.get("label") for t in d.get("tissue", []) if isinstance(t, dict)]
                        diseases = [x.get("label") for x in d.get("disease", []) if isinstance(x, dict)]
                        assays = [a.get("label") for a in d.get("assay", []) if isinstance(a, dict)]
                        donors = d.get("donor_id", [])
                        n_donors = len(donors) if isinstance(donors, list) else d.get("donor_count")
                        print(
                            f"    - {d.get('title')} | cells={d.get('cell_count')} | donors={n_donors}\n"
                            f"      diseases={diseases}\n"
                            f"      tissues={tissues}\n"
                            f"      assays={assays}"
                        )
                        ds_out.append({
                            "dataset_id": d.get("dataset_id"),
                            "title": d.get("title"),
                            "cell_count": d.get("cell_count"),
                            "donor_count": n_donors,
                            "diseases": diseases,
                            "tissues": tissues,
                            "assays": assays,
                            "assets": [
                                {"filetype": a.get("filetype"), "filesize_mb": round((a.get("filesize") or 0) / 1e6, 1), "url": a.get("url")}
                                for a in d.get("assets", [])
                            ],
                        })
                    saved.append({"collection_id": cid, "name": name, "doi": doi, "datasets": ds_out})
                with open(AUDIT_DIR / "cellxgene_lymphoma_collections.json", "w", encoding="utf-8") as f:
                    json.dump(saved, f, ensure_ascii=False, indent=2)
                return saved
            except Exception as e:
                print(f"  [WARN] {url} attempt {attempt+1}: {e}")
                time.sleep(2)
    return []


def check_portals() -> None:
    print("\n=== Checking Staudt Lab Portal & Roider 2024 GitHub ===")
    for label, url in [
        ("Staudt SingleCell Portal", "https://llmpp.ccr.cancer.gov/local/DLBCL_singlecell/"),
        ("Roider 2024 GitHub", "https://api.github.com/repos/Huber-group-EMBL/CITEseqLN-Tcells/contents"),
        ("HMRN Lacy 2020 GitHub", "https://api.github.com/repos/ecsg-uoy/DLBCLGenomicSubtyping/contents"),
    ]:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=25) as resp:
                txt = resp.read().decode("utf-8", errors="replace")
            if "api.github.com" in url:
                items = [x.get("name") for x in json.loads(txt)]
                print(f"  {label}: {items[:20]}")
            else:
                links = re.findall(r'href="([^"]+)"', txt)
                print(f"  {label} links ({len(links)}): {links[:20]}")
        except Exception as e:
            print(f"  [WARN] {label}: {e}")


def main() -> None:
    inspect_csv_cols("gdc_TCGA-DLBC_clinical.csv", [
        "primary_site", "tissue_or_organ_of_origin", "site_of_resection_or_biopsy",
        "ann_arbor_stage", "ann_arbor_extranodal", "vital_status"
    ])
    inspect_csv_cols("geo_GSE181063_metadata.csv", [
        "lymphgen_class_pmid_32187361", "lymphgen_class_myc_pmid_32187361",
        "hmrn_class_aic_pmid_32187361", "modified_hmrn_class_pmid_32187361",
        "num_extranodal", "os_status", "diagnostic_group", "case_diagnostic_subtype_icdo3"
    ])
    inspect_csv_cols("geo_GSE117556_metadata.csv")
    inspect_csv_cols("geo_GSE125966_metadata.csv")
    inspect_csv_cols("geo_GSE31312_metadata.csv")
    inspect_csv_cols("geo_GSE10846_metadata.csv")
    inspect_csv_cols("geo_GSE87371_metadata.csv")
    inspect_csv_cols("geo_GSE98588_metadata.csv")
    inspect_csv_cols("geo_GSE23501_metadata.csv")
    inspect_csv_cols("geo_GSE11392_metadata.csv")
    inspect_csv_cols("geo_GSE252455_metadata.csv")
    inspect_csv_cols("geo_GSE252608_metadata.csv")
    check_cellxgene()
    check_portals()


if __name__ == "__main__":
    main()
