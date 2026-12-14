#!/usr/bin/env python3
"""Check open GitHub repos for Wright 2020 NCICCR LymphGen 7-class calls & LymphoMapR/LGsig reference files."""
from __future__ import annotations

import json
import urllib.request
from pathlib import Path

HEADERS = {"User-Agent": "DLBCL-Phase1/1.0"}


def gh_ls(repo: str, path: str = "") -> list[dict]:
    url = f"https://api.github.com/repos/{repo}/contents/{path}".rstrip("/")
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=25) as r:
        return json.loads(r.read().decode("utf-8", errors="replace"))


def main() -> None:
    repos = [
        ("Green-Lab-MDACC/LymphoMapR", ""),
        ("Green-Lab-MDACC/LymphoMapR", "data"),
        ("Lymphoma-IDIPHISA/Two-step-classifier", ""),
        ("ennishilab/ynaoi_CD79B", ""),
        ("morinlab/LymphGenerator", ""),
        ("morinlab/GAMBLR.predict", ""),
        ("BostonGene/LME", ""),
    ]
    for repo, sub in repos:
        try:
            items = gh_ls(repo, sub)
            names = [f"{x['name']}({x['type']},{x.get('size',0)//1024}K)" for x in items[:25]]
            print(f"[OK] {repo}/{sub}: {names}", flush=True)
        except Exception as e:
            print(f"[MISS] {repo}/{sub}: {e}", flush=True)

    print("\n=== Active download file sizes (MB) ===", flush=True)
    for p in sorted(Path("data_raw").rglob("*")):
        if p.is_file():
            print(f"  {str(p):75s} {p.stat().st_size/1e6:7.2f} MB", flush=True)


if __name__ == "__main__":
    main()
