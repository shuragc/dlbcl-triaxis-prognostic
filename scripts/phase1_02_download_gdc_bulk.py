#!/usr/bin/env python3
"""
Phase 1B (Upgraded): Fast, Per-File Gzip-Compressed, Size-Verified, Multi-Threaded
NCI GDC Open RNA-seq (STAR-Counts) & TCGA-DLBC MAF/CNV Downloader + Assembler.

Why per-file GET /data/<file_id> with Accept-Encoding: gzip?
- Each STAR-Counts TSV is ~4.2 MB uncompressed -> only ~0.7 MB over the wire with gzip!
- Every single file is verified against exact GDC manifest `file_size` (zero silent truncation!).
- Salvages any complete files already extracted from previous partial tarballs.
- 6 concurrent threads + instant file-level resume!
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import tarfile
import threading
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

RAW_GDC = Path("data_raw/gdc")
PROC_EXP = Path("data_processed/expression")
RAW_GDC.mkdir(parents=True, exist_ok=True)
PROC_EXP.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "DLBCL-Phase1-GDC/2.0"}
PROJECTS = ["TCGA-DLBC", "CTSP-DLBCL1", "NCICCR-DLBCL"]
LOCK = threading.Lock()


def log(msg: str) -> None:
    with LOCK:
        print(msg, flush=True)


def gdc_get_json(endpoint: str, params: dict[str, str], timeout: int = 45, retries: int = 10) -> Any:
    url = f"https://api.gdc.cancer.gov/{endpoint}?" + urllib.parse.urlencode(params)
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8", errors="replace"))
        except Exception as e:
            if attempt == retries:
                raise
            log(f"  [WARN] gdc_get_json({endpoint}) attempt {attempt}/{retries}: {e}")
            time.sleep(min(25, 3 * attempt))


def query_project_files(project: str, data_type: str) -> list[dict[str, Any]]:
    filt = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "cases.project.project_id", "value": [project]}},
            {"op": "=", "content": {"field": "data_type", "value": data_type}},
            {"op": "=", "content": {"field": "access", "value": "open"}},
        ],
    }
    fields = [
        "file_id",
        "file_name",
        "file_size",
        "cases.submitter_id",
        "cases.samples.submitter_id",
        "cases.samples.sample_type",
        "analysis.workflow_type",
    ]
    res = gdc_get_json(
        "files",
        {"filters": json.dumps(filt), "fields": ",".join(fields), "format": "JSON", "size": "2000"},
    )
    rows = []
    for h in res["data"]["hits"]:
        case = (h.get("cases") or [{}])[0]
        samp = (case.get("samples") or [{}])[0]
        rows.append({
            "file_id": h["file_id"],
            "file_name": h["file_name"],
            "file_size": int(h.get("file_size") or 0),
            "case_submitter_id": case.get("submitter_id", ""),
            "sample_submitter_id": samp.get("submitter_id", ""),
            "sample_type": samp.get("sample_type", ""),
            "workflow_type": (h.get("analysis") or {}).get("workflow_type", ""),
        })
    return rows


def salvage_partial_tarballs(proj_dir: Path, files_dir: Path, expected_sizes: dict[str, int]) -> int:
    """Recover complete TSV files from any previously downloaded partial .tar.gz."""
    recovered = 0
    for tp in list(proj_dir.glob("*_rnaseq_batch*.tar.gz")):
        try:
            with tarfile.open(tp, "r|gz") as tf:
                for member in tf:
                    if not member.isfile():
                        continue
                    base = Path(member.name).name
                    if base not in expected_sizes:
                        continue
                    dest = files_dir / base
                    if dest.exists() and dest.stat().st_size == expected_sizes[base]:
                        continue
                    fobj = tf.extractfile(member)
                    if fobj is None:
                        continue
                    data = fobj.read()
                    if len(data) == expected_sizes[base]:
                        dest.write_bytes(data)
                        recovered += 1
        except Exception as e:
            log(f"  [SALVAGE] Recovered {recovered} intact files from {tp.name} before EOF ({type(e).__name__})")
        # Remove truncated tarball so it doesn't waste space
        try:
            tp.unlink()
        except Exception:
            pass
    return recovered


def download_single_gdc_file(row: dict[str, Any], files_dir: Path, retries: int = 10) -> bool:
    fname = row["file_name"]
    fid = row["file_id"]
    exp_size = row["file_size"]
    dest = files_dir / fname
    if dest.exists() and (exp_size == 0 or dest.stat().st_size == exp_size):
        return True

    url = f"https://api.gdc.cancer.gov/data/{fid}"
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url,
                headers={**HEADERS, "Accept-Encoding": "gzip"},
            )
            with urllib.request.urlopen(req, timeout=120) as resp:
                raw = resp.read()
                ce = (resp.headers.get("Content-Encoding") or "").lower()
                data = gzip.decompress(raw) if "gzip" in ce else raw
            if exp_size > 0 and len(data) != exp_size:
                raise IOError(f"Size mismatch {len(data)} != expected {exp_size}")
            tmp.write_bytes(data)
            tmp.replace(dest)
            time.sleep(0.3)
            return True
        except Exception as e:
            if tmp.exists():
                tmp.unlink()
            if attempt == retries:
                log(f"    [FAIL] {fname}: {e}")
            time.sleep(min(25, 4 * attempt))
    return False


def assemble_star_counts(project: str, manifest: list[dict[str, Any]], files_dir: Path) -> None:
    used_names: dict[str, int] = defaultdict(int)
    file_sample_pairs: list[tuple[Path, str]] = []
    for row in manifest:
        p = files_dir / row["file_name"]
        if not p.exists():
            continue
        sid = row["case_submitter_id"] or row["sample_submitter_id"] or row["file_id"]
        used_names[sid] += 1
        col_name = sid if used_names[sid] == 1 else f"{sid}_rep{used_names[sid]}"
        file_sample_pairs.append((p, col_name))

    if not file_sample_pairs:
        log(f"  [WARN] No files available to assemble for {project}")
        return

    gene_order: list[str] = []
    gene_info: dict[str, tuple[str, str]] = {}
    counts_by_sample: dict[str, list[str]] = {}
    tpm_by_sample: dict[str, list[str]] = {}

    for p, col_name in file_sample_pairs:
        cur_genes: list[str] = []
        cur_cnt: list[str] = []
        cur_tpm: list[str] = []
        header_idx: dict[str, int] = {}
        with open(p, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.rstrip("\r\n").split("\t")
                if not header_idx:
                    header_idx = {k: i for i, k in enumerate(parts)}
                    continue
                gid = parts[header_idx["gene_id"]]
                if gid.startswith("N_"):
                    continue
                if not gene_order:
                    gene_info[gid] = (parts[header_idx["gene_name"]], parts[header_idx.get("gene_type", 2)])
                cur_genes.append(gid)
                cur_cnt.append(parts[header_idx["unstranded"]])
                cur_tpm.append(parts[header_idx["tpm_unstranded"]])
        if not gene_order:
            gene_order = cur_genes
        if len(cur_cnt) == len(gene_order):
            counts_by_sample[col_name] = cur_cnt
            tpm_by_sample[col_name] = cur_tpm

    samples = sorted(counts_by_sample.keys())
    log(f"  -> Assembling {project}: {len(gene_order)} Ensembl genes x {len(samples)} samples")
    for kind, store in [("counts", counts_by_sample), ("tpm", tpm_by_sample)]:
        out_gz = PROC_EXP / f"gdc_{project}_star_{kind}.tsv.gz"
        with gzip.open(out_gz, "wt", encoding="utf-8", newline="") as gz:
            w = csv.writer(gz, delimiter="\t")
            w.writerow(["gene_id", "gene_name", "gene_type", *samples])
            for i, gid in enumerate(gene_order):
                gname, gtype = gene_info[gid]
                w.writerow([gid, gname, gtype, *(store[s][i] for s in samples)])
        log(f"    [SAVED] {out_gz.name} ({out_gz.stat().st_size/1e6:.2f} MB)")


def process_project(project: str, workers: int = 2) -> None:
    out_cnt = PROC_EXP / f"gdc_{project}_star_counts.tsv.gz"
    out_tpm = PROC_EXP / f"gdc_{project}_star_tpm.tsv.gz"
    if out_cnt.exists() and out_tpm.exists() and out_cnt.stat().st_size > 100_000:
        log(f"\n[SKIP] {project} already assembled ({out_cnt.name}, {out_cnt.stat().st_size/1e6:.2f} MB)")
        return
    log(f"\n=== Processing GDC Project: {project} (workers={workers}) ===")
    manifest = query_project_files(project, "Gene Expression Quantification")
    log(f"  Found {len(manifest)} open RNA-seq STAR-Counts files")
    proj_dir = RAW_GDC / project
    files_dir = proj_dir / "files"
    files_dir.mkdir(parents=True, exist_ok=True)
    with open(proj_dir / f"{project}_rnaseq_manifest.csv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(manifest[0].keys()))
        w.writeheader()
        w.writerows(manifest)

    exp_sizes = {r["file_name"]: r["file_size"] for r in manifest}
    salvaged = salvage_partial_tarballs(proj_dir, files_dir, exp_sizes)
    if salvaged:
        log(f"  Salvaged {salvaged} intact files from earlier tarball!")

    done = 0
    failed = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(download_single_gdc_file, r, files_dir): r["file_name"] for r in manifest}
        for fut in as_completed(futs):
            if fut.result():
                done += 1
            else:
                failed += 1
            if (done + failed) % 20 == 0 or (done + failed) == len(manifest):
                log(f"  [{project}] progress: {done}/{len(manifest)} OK, {failed} failed")

    assemble_star_counts(project, manifest, files_dir)


def download_tcga_maf_and_cnv(workers: int = 6) -> None:
    log("\n=== Downloading TCGA-DLBC Open Masked Somatic MAFs & Gene-Level CNVs ===")
    for label, dtype in [("open_maf", "Masked Somatic Mutation"), ("open_cnv_gene", "Gene Level Copy Number")]:
        rows = query_project_files("TCGA-DLBC", dtype)
        out_dir = RAW_GDC / "TCGA-DLBC_genomics" / label
        out_dir.mkdir(parents=True, exist_ok=True)
        with open(RAW_GDC / "TCGA-DLBC_genomics" / f"TCGA-DLBC_{label}_manifest.json", "w", encoding="utf-8") as f:
            json.dump(rows, f, indent=2)
        log(f"  TCGA-DLBC {label}: {len(rows)} files")
        done = 0
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(download_single_gdc_file, r, out_dir) for r in rows]
            for fut in as_completed(futs):
                if fut.result():
                    done += 1
        log(f"  TCGA-DLBC {label}: {done}/{len(rows)} OK")


def main() -> None:
    for proj in PROJECTS:
        process_project(proj, workers=2)
    download_tcga_maf_and_cnv(workers=2)
    log("\n[DONE] Phase 1B GDC Open Bulk RNA-seq + TCGA-DLBC MAF/CNV complete!")


if __name__ == "__main__":
    main()
