#!/usr/bin/env python3
"""Inspect GEO supplementary files, series_matrix sizes, GPL platforms, and Wright 2020 PMC8459709 links."""
from __future__ import annotations

import json
import re
import urllib.request
from pathlib import Path

HEADERS = {"User-Agent": "Mozilla/5.0 (DLBCL-Phase1-Pipeline/1.0)"}

GSES = [
    "GSE125966", "GSE181063", "GSE117556", "GSE10846", "GSE87371",
    "GSE98588", "GSE23501", "GSE10524", "GSE61578", "GSE11392",
    "GSE34771", "GSE182362", "GSE182434", "GSE175510", "GSE181304",
    "GSE252455", "GSE252608",
]


def fetch_text(url: str, timeout: int = 30) -> str:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def list_ftp_dir(url: str) -> list[tuple[str, str]]:
    try:
        html = fetch_text(url)
    except Exception as e:
        return [("ERROR", str(e))]
    out = []
    for line in html.splitlines():
        m = re.search(r'href="([^"]+)"', line)
        if not m:
            continue
        href = m.group(1)
        if href.startswith("?") or href.startswith("/") or href == "../":
            continue
        # try to extract size token at end of apache directory listing
        size_m = re.search(r"(\d+(?:\.\d+)?[KMG]?)\s*$", line.strip())
        out.append((href, size_m.group(1) if size_m else ""))
    return out


def main() -> None:
    manifest: dict[str, dict] = {}
    print("=== [1] Checking GEO matrix & suppl directories ===", flush=True)
    for gse in GSES:
        stub = f"GSE{gse[3:-3]}nnn" if len(gse) > 6 else "GSEnnn"
        mat_u = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/matrix/"
        sup_u = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/suppl/"
        mats = list_ftp_dir(mat_u)
        sups = list_ftp_dir(sup_u)
        manifest[gse] = {"matrix_url": mat_u, "matrix_files": mats, "suppl_url": sup_u, "suppl_files": sups}
        print(f"  {gse}:", flush=True)
        print(f"    matrix: {mats}", flush=True)
        print(f"    suppl : {sups[:8]}", flush=True)

    print("\n=== [2] Checking Wright 2020 PMC8459709 & NIHMS supplementary links ===", flush=True)
    for label, u in [
        ("PMC8459709", "https://pmc.ncbi.nlm.nih.gov/articles/PMC8459709/"),
        ("LymphGen_NIH", "https://llmpp.ccr.cancer.gov/lymphgen/"),
    ]:
        try:
            html = fetch_text(u)
            links = re.findall(r'href="([^"]+)"', html)
            interesting = [
                l for l in dict.fromkeys(links)
                if any(k in l.lower() for k in ["xlsx", "xls", "zip", "tsv", "csv", "txt", "bin", "nihms", "mmc", "supp", "download"])
            ]
            manifest[label] = {"url": u, "links": interesting[:30]}
            print(f"  {label}: {len(interesting)} links -> {interesting[:12]}", flush=True)
        except Exception as e:
            manifest[label] = {"url": u, "error": str(e)}
            print(f"  {label} ERR: {e}", flush=True)

    out_p = Path("data_audit/phase1_download_manifest.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(manifest, f, ensure_ascii=False, indent=2)
    print(f"\n[SAVED] {out_p.resolve()}", flush=True)


if __name__ == "__main__":
    main()
