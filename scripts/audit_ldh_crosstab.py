#!/usr/bin/env python3
"""Cross-tabulate serum LDH against LymphGen, Stage, Extranodal count, OS, and check LLMPP overlap."""
from __future__ import annotations

import csv
import re
from collections import Counter, defaultdict
from pathlib import Path

AUDIT = Path("data_audit")


def load_csv(name: str) -> list[dict[str, str]]:
    with open(AUDIT / name, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def main() -> None:
    print("=== GSE181063 (DLBCL-NOS + PCNSL only) LDH cross-tab ===")
    rows = load_csv("geo_GSE181063_metadata.csv")
    dlbcl = [
        r for r in rows
        if r.get("case_diagnostic_subtype_icdo3") in (
            "Diffuse large B-cell lymphoma, NOS",
            "Primary DLBCL of the CNS",
        )
    ]
    print(f"Filtered DLBCL N={len(dlbcl)}")
    print("LDH overall:", dict(Counter(r.get("ldh") or "MISSING" for r in dlbcl)))

    print("\nLDH by LymphGen (with MYC):")
    by_lg: dict[str, Counter[str]] = defaultdict(Counter)
    for r in dlbcl:
        lg = r.get("lymphgen_class_myc_pmid_32187361") or "MISSING"
        ldh = r.get("ldh") or "MISSING"
        if lg != "MISSING" and ldh in ("raised", "normal"):
            by_lg[lg][ldh] += 1
    for lg, cnt in sorted(by_lg.items(), key=lambda kv: -(kv[1]["raised"] + kv[1]["normal"])):
        tot = cnt["raised"] + cnt["normal"]
        print(f"  {lg:10s}: raised={cnt['raised']:3d}, normal={cnt['normal']:3d}, %raised={cnt['raised']/tot:5.1%}")

    print("\nLDH by Stage:")
    by_st: dict[str, Counter[str]] = defaultdict(Counter)
    for r in dlbcl:
        st = r.get("Stage") or "MISSING"
        ldh = r.get("ldh") or "MISSING"
        if st != "MISSING" and ldh in ("raised", "normal"):
            by_st[st][ldh] += 1
    for st in sorted(by_st):
        cnt = by_st[st]
        tot = cnt["raised"] + cnt["normal"]
        print(f"  Stage {st:4s}: raised={cnt['raised']:3d}, normal={cnt['normal']:3d}, %raised={cnt['raised']/tot:5.1%}")

    print("\nLDH by num_extranodal (0 vs 1 vs >=2):")
    by_en: dict[str, Counter[str]] = defaultdict(Counter)
    for r in dlbcl:
        en = r.get("num_extranodal") or ""
        ldh = r.get("ldh") or ""
        if en.isdigit() and ldh in ("raised", "normal"):
            grp = "0" if int(en) == 0 else ("1" if int(en) == 1 else ">=2")
            by_en[grp][ldh] += 1
    for grp in ("0", "1", ">=2"):
        cnt = by_en[grp]
        tot = cnt["raised"] + cnt["normal"]
        print(f"  ENI {grp:3s}: raised={cnt['raised']:3d}, normal={cnt['normal']:3d}, %raised={cnt['raised']/tot:5.1%}")

    print("\nLDH by OS event (os_status=1 dead) — all DLBCL vs R-CHOP curative:")
    for label, subset in [
        ("All filtered DLBCL", dlbcl),
        ("Curative R-CHOP", [r for r in dlbcl if "R-CHOP" in (r.get("firstline_regimen") or "")]),
    ]:
        by_os: dict[str, Counter[str]] = defaultdict(Counter)
        for r in subset:
            ldh = r.get("ldh") or ""
            os_s = r.get("os_status") or ""
            if ldh in ("raised", "normal") and os_s in ("0", "1"):
                by_os[ldh][os_s] += 1
        print(f"  [{label}]")
        for ldh in ("normal", "raised"):
            cnt = by_os[ldh]
            tot = cnt["0"] + cnt["1"]
            if tot:
                print(f"    LDH {ldh:6s}: dead={cnt['1']:3d}, alive={cnt['0']:3d}, death_rate={cnt['1']/tot:5.1%}")

    print("\n=== GSE10846 (R-CHOP only, N=233) LDH ratio cross-tab ===")
    r108 = load_csv("geo_GSE10846_metadata.csv")
    rchop = [r for r in r108 if "R-CHOP" in (r.get("Clinical info_9") or "")]
    print(f"R-CHOP N={len(rchop)}")
    grps: Counter[str] = Counter()
    os_by_ldh: dict[str, Counter[str]] = defaultdict(Counter)
    for r in rchop:
        s = r.get("Clinical info_12") or ""
        m = re.search(r"[-+]?\d*\.?\d+", s)
        st = r.get("Clinical info_7") or ""
        if m:
            val = float(m.group())
            g = "<=1x" if val <= 1.0 else ("1-3x" if val <= 3.0 else ">3x")
            grps[g] += 1
            if "DEAD" in st:
                os_by_ldh[g]["dead"] += 1
            elif "ALIVE" in st:
                os_by_ldh[g]["alive"] += 1
        else:
            grps["NA"] += 1
    print("LDH ratio bins:", dict(grps))
    for g in ("<=1x", "1-3x", ">3x"):
        d, a = os_by_ldh[g]["dead"], os_by_ldh[g]["alive"]
        if d + a:
            print(f"  LDH {g:4s}: dead={d:3d}, alive={a:3d}, death_rate={d/(d+a):5.1%}")

    def get_ids(fn: str) -> set[str]:
        return {r.get("source_name_ch1", "") for r in load_csv(fn) if r.get("source_name_ch1")}

    id108 = get_ids("geo_GSE10846_metadata.csv")
    id113 = get_ids("geo_GSE11318_part1_metadata.csv")
    id537 = get_ids("geo_GSE53786_metadata.csv")
    print(f"\nLLMPP Patient ID overlap: GSE10846∩GSE11318={len(id108 & id113)}/{len(id113)}, GSE10846∩GSE53786={len(id108 & id537)}/{len(id537)}")


if __name__ == "__main__":
    main()
