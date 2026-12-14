#!/usr/bin/env python3
"""
Zero-Dependency Open-Access DLBCL Metadata Auditor (Python stdlib only)
=======================================================================
Empirically audits clinical, anatomical site (regional lymph nodes,
immune-privileged sites, other extranodal sites), LymphGen/genetic subtype,
treatment, and survival metadata across open-access Bulk & Single-Cell DLBCL cohorts:

1. NCI GDC Open API: NCICCR-DLBCL, TCGA-DLBC, CTSP-DLBCL1
2. NCBI GEO Series Matrix Headers (streaming gzip, no bulk matrix download)
3. CZ CELLxGENE Discover API (LymphoMAP & LBCL/DLBCL single-cell atlases)
4. Zenodo (Liu et al. 2023 PCNSL scRNA-seq), heiDATA (Roider et al. 2020 nodal),
   and NCI/Staudt LLMPP companion portals

Usage:
    uv run python scripts/audit_open_dlbcl_metadata.py
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

OUT_DIR = Path("data_audit")
OUT_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "DLBCL-Open-Metadata-Auditor/1.0 (Academic Research)"}

GDC_PROJECTS = ["NCICCR-DLBCL", "TCGA-DLBC", "CTSP-DLBCL1"]

GEO_DATASETS = [
    # Major Bulk RNA-seq / Microarray cohorts
    ("GSE125966", "Bulk RNA-seq", "GOYA clinical trial (TruSeq RNA-seq)"),
    ("GSE181063", "Bulk Microarray", "HMRN UK population cohort (Illumina DASL)"),
    ("GSE117556", "Bulk Microarray", "REMoDL-B trial (Illumina DASL)"),
    ("GSE31312", "Bulk Microarray", "IDRCP R-CHOP consortium (Affymetrix)"),
    ("GSE10846", "Bulk Microarray", "LLMPP Lenz CHOP/R-CHOP (Affymetrix)"),
    ("GSE87371", "Bulk Microarray", "LYSA Dubois cohort (Affymetrix)"),
    ("GSE98588", "Bulk Microarray", "Chapuy DFCI genetically-defined cohort"),
    ("GSE53786", "Bulk Microarray", "Scott Lymph2Cx cohort"),
    ("GSE32918", "Bulk Microarray", "HMRN earlier cohort"),
    ("GSE11318", "Bulk Microarray", "Lenz PMBCL/DLBCL cohort"),
    ("GSE23501", "Bulk Microarray", "Shaknovich DLBCL cohort"),
    ("GSE145043", "Bulk Multi-omic", "DLBCL tissue + PDX expression/methylation"),
    # Extranodal / Immune-privileged Bulk cohorts
    ("GSE61578", "Bulk Microarray+CNV", "Chapuy PTL + PCNSL + PMBCL"),
    ("GSE34771", "Bulk Microarray", "Primary CNS lymphoma (PCNSL)"),
    ("GSE11392", "Bulk Microarray", "PCNSL vs nodal DLBCL"),
    ("GSE10524", "Bulk Microarray", "PTL / PCNSL / nodal comparative"),
    ("GSE182357", "Bulk Expression", "Gastric DLBCL study 1"),
    ("GSE182362", "Bulk Expression", "Gastric DLBCL study 2"),
    # Open Single-Cell GEO cohorts
    ("GSE182434", "scRNA-seq", "Steen / EcoTyper DLBCL+FL+tonsil"),
    ("GSE181304", "scRNA-seq", "Wei PCNSL immune microenvironment"),
    ("GSE175510", "scRNA-seq", "Ruan CNS-DLBCL CSF"),
    ("GSE252455", "scRNA-seq/CITE-seq", "Roider 2024 nodal B-cell lymphoma"),
    ("GSE252608", "scRNA-seq/CITE-seq", "Roider 2024 companion series"),
]

SITE_KEYWORDS = [
    "site", "organ", "tissue", "biopsy", "location", "anatom", "nodal",
    "extranodal", "eni", "source", "origin", "specimen", "region", "cns",
    "testis", "testic", "brain", "gastric", "stomach", "lymph",
]
SURV_KEYWORDS = [
    "os", "pfs", "efs", "surv", "status", "death", "dead", "alive", "follow",
    "time", "event", "relapse", "progress", "outcome", "cens",
]
SUBTYPE_KEYWORDS = [
    "lymphgen", "coo", "abc", "gcb", "subtype", "cluster", "class", "genetic",
    "myd88", "cd79b", "ezh2", "bcl2", "bcl6", "myc", "tp53", "dhit", "mhg", "lme",
]
TREAT_KEYWORDS = ["treat", "regimen", "chop", "therapy", "arm", "ritux", "mtx", "drug"]


def _match_any(text: str, keywords: list[str]) -> bool:
    t = text.lower()
    return any(k in t for k in keywords)


def http_get_bytes(url: str, params: dict[str, str] | None = None, timeout: int = 35) -> tuple[int, bytes]:
    if params:
        sep = "&" if "?" in url else "?"
        url = url + sep + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.status, resp.read()


def http_get_json(url: str, params: dict[str, str] | None = None, timeout: int = 35) -> Any:
    _, raw = http_get_bytes(url, params=params, timeout=timeout)
    return json.loads(raw.decode("utf-8", errors="replace"))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    cols: list[str] = []
    seen: set[str] = set()
    for r in rows:
        for k in r.keys():
            if k not in seen:
                seen.add(k)
                cols.append(k)
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def count_col(rows: list[dict[str, Any]], col: str, limit: int = 30) -> dict[str, int]:
    c: Counter[str] = Counter()
    for r in rows:
        v = r.get(col)
        s = "MISSING" if v is None or str(v).strip() == "" else str(v).strip()
        c[s] += 1
    return dict(c.most_common(limit))


def audit_gdc() -> list[dict[str, Any]]:
    print("\n=== [1/4] Auditing NCI GDC Open API ===", flush=True)
    results = []
    fields = [
        "submitter_id",
        "primary_site",
        "disease_type",
        "demographic.vital_status",
        "demographic.days_to_death",
        "demographic.gender",
        "demographic.age_at_index",
        "diagnoses.primary_diagnosis",
        "diagnoses.tissue_or_organ_of_origin",
        "diagnoses.site_of_resection_or_biopsy",
        "diagnoses.ann_arbor_clinical_stage",
        "diagnoses.ann_arbor_extranodal_involvement",
        "diagnoses.days_to_last_follow_up",
        "diagnoses.tumor_stage",
        "samples.sample_type",
        "samples.tissue_type",
    ]
    for proj in GDC_PROJECTS:
        print(f"  -> Querying GDC project: {proj} ...", flush=True)
        filters = {"op": "in", "content": {"field": "project.project_id", "value": [proj]}}
        params = {
            "filters": json.dumps(filters),
            "fields": ",".join(fields),
            "format": "JSON",
            "size": "1000",
        }
        try:
            data = http_get_json("https://api.gdc.cancer.gov/cases", params=params, timeout=35)
            hits = data["data"]["hits"]
        except Exception as e:
            print(f"     [ERROR] {proj}: {e}", flush=True)
            results.append({"project": proj, "error": str(e)})
            continue

        file_counts: dict[str, int] = {}
        for label, f_extra in [
            ("open_rnaseq_star_counts", [
                {"op": "=", "content": {"field": "data_type", "value": "Gene Expression Quantification"}},
                {"op": "=", "content": {"field": "access", "value": "open"}},
            ]),
            ("all_rnaseq_quant", [
                {"op": "=", "content": {"field": "data_type", "value": "Gene Expression Quantification"}},
            ]),
            ("open_masked_maf", [
                {"op": "=", "content": {"field": "data_type", "value": "Masked Somatic Mutation"}},
                {"op": "=", "content": {"field": "access", "value": "open"}},
            ]),
            ("open_cnv_gene_level", [
                {"op": "=", "content": {"field": "data_category", "value": "Copy Number Variation"}},
                {"op": "=", "content": {"field": "access", "value": "open"}},
            ]),
        ]:
            ff = {
                "op": "and",
                "content": [
                    {"op": "in", "content": {"field": "cases.project.project_id", "value": [proj]}},
                    *f_extra,
                ],
            }
            try:
                rf = http_get_json(
                    "https://api.gdc.cancer.gov/files",
                    params={"filters": json.dumps(ff), "size": "1", "format": "JSON"},
                    timeout=25,
                )
                file_counts[label] = rf["data"]["pagination"]["total"]
            except Exception:
                file_counts[label] = -1

        rows = []
        n_followup = 0
        for h in hits:
            diag = (h.get("diagnoses") or [{}])[0]
            demo = h.get("demographic") or {}
            samp = (h.get("samples") or [{}])[0]
            dtd = demo.get("days_to_death")
            dtf = diag.get("days_to_last_follow_up")
            if dtd is not None or dtf is not None:
                n_followup += 1
            rows.append({
                "submitter_id": h.get("submitter_id"),
                "primary_site": h.get("primary_site"),
                "disease_type": h.get("disease_type"),
                "tissue_or_organ_of_origin": diag.get("tissue_or_organ_of_origin"),
                "site_of_resection_or_biopsy": diag.get("site_of_resection_or_biopsy"),
                "ann_arbor_stage": diag.get("ann_arbor_clinical_stage"),
                "ann_arbor_extranodal": diag.get("ann_arbor_extranodal_involvement"),
                "vital_status": demo.get("vital_status"),
                "days_to_death": dtd,
                "days_to_last_follow_up": dtf,
                "age_at_index": demo.get("age_at_index"),
                "gender": demo.get("gender"),
                "sample_type": samp.get("sample_type"),
            })
        write_csv(OUT_DIR / f"gdc_{proj}_clinical.csv", rows)

        summary = {
            "project": proj,
            "n_cases": len(rows),
            "file_counts": file_counts,
            "primary_site_counts": count_col(rows, "primary_site"),
            "tissue_or_organ_of_origin_counts": count_col(rows, "tissue_or_organ_of_origin"),
            "site_of_resection_or_biopsy_counts": count_col(rows, "site_of_resection_or_biopsy"),
            "ann_arbor_extranodal_counts": count_col(rows, "ann_arbor_extranodal"),
            "vital_status_counts": count_col(rows, "vital_status"),
            "n_with_followup_or_death_days": n_followup,
        }
        results.append(summary)
        print(
            f"     n={len(rows)} | open_RNA={file_counts.get('open_rnaseq_star_counts')} | "
            f"open_MAF={file_counts.get('open_masked_maf')} | open_CNV={file_counts.get('open_cnv_gene_level')} | "
            f"surv_days={n_followup}",
            flush=True,
        )
        print(f"     tissue_or_organ_of_origin: {list(summary['tissue_or_organ_of_origin_counts'].items())[:10]}", flush=True)
        print(f"     site_of_resection_or_biopsy: {list(summary['site_of_resection_or_biopsy_counts'].items())[:10]}", flush=True)
    return results


def _geo_series_stub(gse: str) -> str:
    digits = gse[3:]
    if len(digits) <= 3:
        return "GSEnnn"
    return f"GSE{digits[:-3]}nnn"


def _list_geo_matrix_files(gse: str) -> list[str]:
    stub = _geo_series_stub(gse)
    base_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/matrix/"
    _, raw = http_get_bytes(base_url, timeout=25)
    html = raw.decode("utf-8", errors="replace")
    files = sorted(set(re.findall(r'href="([^"]+_series_matrix\.txt\.gz)"', html)))
    return [base_url + f for f in files]


def _parse_geo_matrix_header(url: str) -> dict[str, Any]:
    """Stream-decompress only the header lines of a GEO series_matrix.txt.gz file."""
    req = urllib.request.Request(url, headers=HEADERS)
    series_meta: dict[str, list[str]] = defaultdict(list)
    sample_rows: dict[str, list[list[str]]] = defaultdict(list)

    with urllib.request.urlopen(req, timeout=45) as resp:
        with gzip.GzipFile(fileobj=resp) as gz:
            text_stream = io.TextIOWrapper(gz, encoding="utf-8", errors="replace")
            for line in text_stream:
                line = line.rstrip("\r\n")
                if line.startswith("!series_matrix_table_begin"):
                    break
                if not line.startswith("!"):
                    continue
                parts = line.split("\t")
                key = parts[0]
                vals = [v.strip().strip('"') for v in parts[1:]]
                if key.startswith("!Series_"):
                    series_meta[key].append(" | ".join(vals))
                elif key.startswith("!Sample_"):
                    sample_rows[key].append(vals)

    accessions = sample_rows.get("!Sample_geo_accession", [[]])[0]
    n_samples = len(accessions)
    records: list[dict[str, str]] = []
    for i in range(n_samples):
        rec: dict[str, str] = {"geo_accession": accessions[i]}
        for field in [
            "!Sample_title",
            "!Sample_source_name_ch1",
            "!Sample_organism_ch1",
            "!Sample_platform_id",
            "!Sample_library_strategy",
            "!Sample_instrument_model",
        ]:
            if field in sample_rows and sample_rows[field] and i < len(sample_rows[field][0]):
                rec[field.replace("!Sample_", "")] = sample_rows[field][0][i]
        char_idx = 0
        for row in sample_rows.get("!Sample_characteristics_ch1", []):
            val = row[i] if i < len(row) else ""
            if not val:
                continue
            if ":" in val:
                k, v = val.split(":", 1)
                k = k.strip()
                v = v.strip()
                if k in rec and rec[k] != v:
                    k = f"{k}_{char_idx}"
                rec[k] = v
            else:
                rec[f"char_{char_idx}"] = val
            char_idx += 1
        desc_vals = []
        for row in sample_rows.get("!Sample_description", []):
            if i < len(row) and row[i]:
                desc_vals.append(row[i])
        if desc_vals:
            rec["description"] = " ; ".join(desc_vals)
        records.append(rec)

    return {
        "matrix_url": url,
        "series_title": " ".join(series_meta.get("!Series_title", [])),
        "series_type": " ".join(series_meta.get("!Series_type", [])),
        "n_samples": n_samples,
        "records": records,
    }


def audit_geo() -> list[dict[str, Any]]:
    print("\n=== [2/4] Auditing NCBI GEO Open Series Matrix Headers ===", flush=True)
    results = []
    for gse, modality, desc in GEO_DATASETS:
        print(f"  -> {gse} ({modality}: {desc}) ...", flush=True)
        try:
            urls = _list_geo_matrix_files(gse)
        except Exception as e:
            print(f"     [ERROR listing] {gse}: {e}", flush=True)
            results.append({"gse": gse, "modality": modality, "desc": desc, "error": str(e)})
            continue

        if not urls:
            print(f"     [WARN] No series_matrix found for {gse}", flush=True)
            results.append({"gse": gse, "modality": modality, "desc": desc, "error": "no series_matrix"})
            continue

        sub_results = []
        for idx, u in enumerate(urls):
            fname = u.split("/")[-1]
            try:
                parsed = _parse_geo_matrix_header(u)
            except Exception as e:
                print(f"     [ERROR parsing {fname}]: {e}", flush=True)
                sub_results.append({"matrix_file": fname, "error": str(e)})
                continue

            recs = parsed["records"]
            suffix = "" if len(urls) == 1 else f"_part{idx+1}"
            if recs:
                write_csv(OUT_DIR / f"geo_{gse}{suffix}_metadata.csv", recs)

            cols: list[str] = []
            seen: set[str] = set()
            for r in recs:
                for k in r.keys():
                    if k not in seen:
                        seen.add(k)
                        cols.append(k)

            site_cols = [c for c in cols if _match_any(c, SITE_KEYWORDS)]
            surv_cols = [c for c in cols if _match_any(c, SURV_KEYWORDS)]
            subtype_cols = [c for c in cols if _match_any(c, SUBTYPE_KEYWORDS)]
            treat_cols = [c for c in cols if _match_any(c, TREAT_KEYWORDS)]

            site_value_summaries = {}
            for sc in site_cols:
                vc = count_col(recs, sc, limit=25)
                if not (len(vc) == 1 and "MISSING" in vc):
                    site_value_summaries[sc] = vc

            src_top = count_col(recs, "source_name_ch1", limit=15) if "source_name_ch1" in seen else {}

            sub_info = {
                "matrix_file": fname,
                "series_title": parsed["series_title"],
                "series_type": parsed["series_type"],
                "n_samples": parsed["n_samples"],
                "all_columns": cols,
                "site_columns": site_cols,
                "site_value_summaries": site_value_summaries,
                "source_name_top": src_top,
                "survival_columns": surv_cols,
                "subtype_columns": subtype_cols,
                "treatment_columns": treat_cols,
            }
            sub_results.append(sub_info)
            print(
                f"     [{fname}] N={sub_info['n_samples']} | "
                f"site_cols={site_cols} | surv_cols={surv_cols[:6]} | subtype_cols={subtype_cols[:6]}",
                flush=True,
            )
            if src_top:
                print(f"       source_name: {list(src_top.items())[:5]}", flush=True)
            for sc, vc in list(site_value_summaries.items())[:4]:
                if sc != "source_name_ch1":
                    print(f"       {sc}: {list(vc.items())[:8]}", flush=True)
        results.append({
            "gse": gse,
            "modality": modality,
            "desc": desc,
            "matrices": sub_results,
        })
        time.sleep(0.15)
    return results


def audit_cellxgene() -> list[dict[str, Any]]:
    print("\n=== [3/4] Auditing CZ CELLxGENE Discover Open Single-Cell Collections ===", flush=True)
    url = "https://api.cellxgene.czis.ai/curation/v1/collections"
    try:
        collections = http_get_json(url, timeout=45)
    except Exception as e:
        print(f"  [ERROR] CELLxGENE API failed: {e}", flush=True)
        return [{"error": str(e)}]

    matches = []
    kw = ["lymphoma", "dlbcl", "lbcl", "lymphomap", "b-cell lymphoma", "b cell lymphoma"]
    for col in collections:
        blob = " ".join([
            str(col.get("name", "")),
            str(col.get("description", "")),
            " ".join(str(d.get("title", "")) for d in col.get("datasets", [])),
        ]).lower()
        if any(k in blob for k in kw):
            ds_list = []
            for d in col.get("datasets", []):
                tissues = [t.get("label") for t in d.get("tissue", []) if isinstance(t, dict)]
                diseases = [x.get("label") for x in d.get("disease", []) if isinstance(x, dict)]
                assays = [a.get("label") for a in d.get("assay", []) if isinstance(a, dict)]
                assets = [
                    {"filetype": a.get("filetype"), "filesize": a.get("filesize"), "url": a.get("url")}
                    for a in d.get("assets", [])
                ]
                donors = d.get("donor_id", [])
                ds_list.append({
                    "dataset_id": d.get("dataset_id"),
                    "title": d.get("title"),
                    "cell_count": d.get("cell_count"),
                    "donor_count": len(donors) if isinstance(donors, list) else d.get("donor_count"),
                    "tissues": tissues,
                    "diseases": diseases,
                    "assays": assays,
                    "assets": assets,
                })
            entry = {
                "collection_id": col.get("collection_id"),
                "name": col.get("name"),
                "doi": col.get("doi"),
                "collection_url": col.get("collection_url"),
                "datasets": ds_list,
            }
            matches.append(entry)
            print(f"  -> Collection: {entry['name']} (DOI: {entry['doi']})", flush=True)
            for ds in ds_list:
                print(
                    f"     Dataset: {ds['title']} | cells={ds['cell_count']} | donors={ds['donor_count']} | "
                    f"tissues={ds['tissues'][:12]} | assays={ds['assays']}",
                    flush=True,
                )
    return matches


def audit_other_open_sc() -> dict[str, Any]:
    print("\n=== [4/4] Auditing Zenodo (PCNSL), heiDATA (Roider 2020), and Staudt LLMPP Portals ===", flush=True)
    out: dict[str, Any] = {}

    try:
        z = http_get_json("https://zenodo.org/api/records/10656046", timeout=30)
        files = [
            {"key": f.get("key"), "size_mb": round((f.get("size", 0) or 0) / (1024 * 1024), 2)}
            for f in z.get("files", [])
        ]
        out["zenodo_10656046"] = {
            "title": z.get("metadata", {}).get("title"),
            "doi": z.get("doi"),
            "access_right": z.get("metadata", {}).get("access_right"),
            "files": files,
        }
        print(f"  -> Zenodo 10656046: {out['zenodo_10656046']['title']} | files={len(files)}", flush=True)
        for f in files[:10]:
            print(f"     {f['key']} ({f['size_mb']} MB)", flush=True)
    except Exception as e:
        out["zenodo_10656046"] = {"error": str(e)}
        print(f"  [ERROR] Zenodo: {e}", flush=True)

    try:
        h = http_get_json(
            "https://heidata.uni-heidelberg.de/api/datasets/:persistentId/",
            params={"persistentId": "doi:10.11588/data/VRJUNV"},
            timeout=30,
        )
        ver = h.get("data", {}).get("latestVersion", {})
        files = [
            {
                "label": f.get("label"),
                "size_mb": round((f.get("dataFile", {}).get("filesize", 0) or 0) / (1024 * 1024), 2),
                "restricted": f.get("restricted"),
            }
            for f in ver.get("files", [])
        ]
        out["heidata_VRJUNV"] = {
            "doi": "10.11588/data/VRJUNV",
            "n_files": len(files),
            "files": files[:30],
        }
        print(f"  -> heiDATA VRJUNV (Roider 2020): n_files={len(files)}", flush=True)
        for f in files[:10]:
            print(f"     {f['label']} ({f['size_mb']} MB, restricted={f['restricted']})", flush=True)
    except Exception as e:
        out["heidata_VRJUNV"] = {"error": str(e)}
        print(f"  [ERROR] heiDATA: {e}", flush=True)

    for name, url in [
        ("staudt_singlecell_portal", "https://llmpp.ccr.cancer.gov/local/DLBCL_singlecell/"),
        ("staudt_lymphgen_portal", "https://llmpp.ccr.cancer.gov/lymphgen/"),
    ]:
        try:
            code, raw = http_get_bytes(url, timeout=25)
            txt = raw.decode("utf-8", errors="replace")
            title_m = re.search(r"<title>(.*?)</title>", txt, re.I | re.S)
            out[name] = {
                "url": url,
                "status_code": code,
                "title": title_m.group(1).strip() if title_m else "",
            }
            print(f"  -> {name}: HTTP {code} | title={out[name]['title']}", flush=True)
        except Exception as e:
            out[name] = {"url": url, "error": str(e)}
            print(f"  [ERROR] {name}: {e}", flush=True)

    return out


def main() -> None:
    report = {
        "generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "gdc": audit_gdc(),
        "geo": audit_geo(),
        "cellxgene": audit_cellxgene(),
        "other_open_sc": audit_other_open_sc(),
    }
    json_path = OUT_DIR / "audit_summary.json"
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    print(f"\n[DONE] Saved full structured audit report to: {json_path.resolve()}", flush=True)


if __name__ == "__main__":
    main()
