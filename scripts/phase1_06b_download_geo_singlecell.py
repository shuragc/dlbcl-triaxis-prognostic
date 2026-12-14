#!/usr/bin/env python3
"""Download open GEO Single-Cell DLBCL/PCNSL datasets (GSE182434 Steen EcoTyper + GSE181304 Wei PCNSL)
and inspect Roider 2024 GitHub countMatrices + LymphoMapR R code."""
from __future__ import annotations

import json
import re
import time
import urllib.request
from pathlib import Path

OUT_SC = Path("data_raw/singlecell")
HEADERS = {"User-Agent": "Mozilla/5.0 (DLBCL-SC-GEO/1.0)"}


def fetch_text(u: str, timeout: int = 35) -> str:
    req = urllib.request.Request(u, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def download_stream(url: str, dest: Path, retries: int = 6, timeout: int = 120) -> bool:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"  [SKIP] {dest.name} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)
        return True
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                written = 0
                last_rep = 0
                with open(tmp, "wb") as f:
                    while True:
                        chunk = resp.read(1024 * 64)
                        if not chunk:
                            break
                        f.write(chunk)
                        written += len(chunk)
                        if written - last_rep >= 5 * 1024 * 1024:
                            print(f"    ... {dest.name}: {written/1e6:.1f} MB", flush=True)
                            last_rep = written
            tmp.replace(dest)
            print(f"  [OK] {dest.name} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)
            return True
        except Exception as e:
            print(f"  [WARN] {dest.name} attempt {attempt}/{retries}: {e}", flush=True)
            if tmp.exists():
                tmp.unlink()
            time.sleep(min(20, 4 * attempt))
    return False


def main() -> None:
    print("=== [1] Checking GSE182434 (Steen EcoTyper scRNA) & GSE181304 (Wei PCNSL) ===", flush=True)
    for gse, stub in [("GSE182434", "GSE182nnn"), ("GSE181304", "GSE181nnn")]:
        u = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/suppl/"
        try:
            html = fetch_text(u)
            files = [
                m for m in re.findall(r'href="([^"]+)"', html)
                if not m.startswith("?") and not m.startswith("/") and "hhs.gov" not in m and m != "../"
            ]
            print(f"  {gse} suppl ({len(files)}): {files}", flush=True)
            for fn in files:
                if fn.endswith((".gz", ".tar", ".txt", ".tsv", ".csv", ".rds", ".h5")):
                    download_stream(u + fn, OUT_SC / gse / fn)
                    time.sleep(1.0)
        except Exception as e:
            print(f"  [WARN] {gse}: {e}", flush=True)

    print("\n=== [2] Fetching LymphoMapR R classification script & checking Roider 2024 countMatrices ===", flush=True)
    for api_u in [
        "https://api.github.com/repos/Green-Lab-MDACC/LymphoMapR/contents/R",
        "https://api.github.com/repos/Huber-group-EMBL/CITEseqLN-Tcells/contents/countMatrices",
    ]:
        try:
            items = json.loads(fetch_text(api_u))
            print(f"  {api_u.split('/repos/')[1]}: {[(x['name'], round((x.get('size',0) or 0)/1e6, 2)) for x in items[:20]]}", flush=True)
            if "LymphoMapR" in api_u:
                for x in items:
                    if x.get("download_url"):
                        download_stream(x["download_url"], OUT_SC / "LymphoMapR" / "R" / x["name"])
        except Exception as e:
            print(f"  [WARN] {api_u}: {e}", flush=True)
    print("[DONE] GEO/GitHub Single-Cell fetch finished!", flush=True)


if __name__ == "__main__":
    main()
