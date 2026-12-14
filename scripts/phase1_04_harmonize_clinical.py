#!/usr/bin/env python3
"""
Phase 1D: Build QC-cleaned, unified-schema clinical metadata tables across
all 14 open-access Bulk DLBCL cohorts for the Tri-Axis Framework
(Axis 1: LymphGen 7-class | Axis 2: Anatomical Site & Regional LN | Axis 3: Serum LDH).

Enforces every empirical QC rule audited in docs/01_open_dataset_metadata_audit.md:
- GSE181063: filter pure DLBCL-NOS + PCNSL (N=1047), flag CHOP-R (N=732), exclude palliative/non-DLBCL
- GSE10846 : parse Clinical info_6..13, flag R-CHOP (N=233), compute NCCN-IPI LDH ratio bins (<=1x, 1-3x, >3x)
- GSE87371 : invert reversed censoring (0=event -> 1=event, 1=censored -> 0), exclude 20 PMBL
- GSE182362: restrict strictly to GPL17077 primary gastric DLBCL patient biopsies (N=16)
- TCGA-DLBC: extract regional LN stratification (Superficial HeadNeck / AxillaInguinal vs Deep ThoracicAbdominal)
- GSE98588 : join Chapuy 2018 C1-C5 & OS/PFS from Roider2024_MetaData_Chapuy_2018.txt
- NCICCR   : join Schmitz 2018 OS/PFS/COO/GenSubtype (+ Wright 2020 7-class table if present)

Outputs:
  data_processed/clinical/<cohort>_clinical.csv
  data_processed/clinical/master_bulk_clinical.csv
  data_processed/clinical/harmonization_qc_report.md
"""
from __future__ import annotations

import csv
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

AUDIT = Path("data_audit")
LABELS = Path("data_raw/labels")
OUT_CLIN = Path("data_processed/clinical")
OUT_CLIN.mkdir(parents=True, exist_ok=True)

SCHEMA = [
    "cohort",
    "sample_id",
    "patient_id",
    "platform",
    "modality",
    "diagnosis_clean",
    "include_main_dlbcl",
    "treatment_raw",
    "is_rchop_like",
    "os_time_years",
    "os_event",
    "pfs_time_years",
    "pfs_event",
    "age",
    "sex",
    "stage",
    "ipi",
    "coo",
    "lymphgen_raw",
    "lymphgen_7",
    "hmrn_class",
    "chapuy_cluster",
    "site_raw",
    "site_domain",
    "ln_region_group",
    "num_extranodal",
    "eni_group",
    "ldh_binary",
    "ldh_ratio",
    "ldh_nccn_bin",
    "qc_notes",
]


def read_csv(path: Path, delimiter: str = ",") -> list[dict[str, str]]:
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=SCHEMA, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in SCHEMA})


def blank_row(**kwargs: Any) -> dict[str, Any]:
    d: dict[str, Any] = {k: "" for k in SCHEMA}
    d.update(kwargs)
    return d


def to_float(v: Any) -> float | None:
    if v is None:
        return None
    s = str(v).strip()
    if not s or s.upper() in ("NA", "NAN", "MISSING", "NOT REPORTED", "UNKNOWN", "NONE"):
        return None
    m = re.search(r"[-+]?\d*\.?\d+", s)
    return float(m.group()) if m else None


def norm_sex(v: str) -> str:
    s = (v or "").strip().lower()
    if s in ("m", "male"):
        return "Male"
    if s in ("f", "female"):
        return "Female"
    return ""


def norm_coo(v: str) -> str:
    s = (v or "").strip().upper()
    if "GCB" in s or s == "GC":
        return "GCB"
    if "ABC" in s:
        return "ABC"
    if "MHG" in s:
        return "MHG"
    if "PMBL" in s or "MLBCL" in s:
        return "PMBL"
    if any(k in s for k in ("UNC", "OTHER", "NC")):
        return "Unclassified"
    return ""


def map_eni_group(v: Any) -> tuple[str, str]:
    num = to_float(v)
    if num is None:
        return "", ""
    n = int(round(num))
    grp = "0" if n == 0 else ("1" if n == 1 else ">=2")
    return str(n), grp


def map_site_domain(site: str) -> tuple[str, str]:
    """Return (site_domain, ln_region_group)."""
    s = (site or "").strip().lower()
    if not s or s in ("missing", "not reported", "na", "unknown"):
        return "", ""
    # Regional lymph nodes
    if "lymph node" in s or s in ("ln", "nodal", "nodal dlbcl", "nodal diffuse large b cell lymphoma"):
        if any(k in s for k in ("head", "face", "neck", "cervical")):
            return "Nodal", "Superficial_HeadNeck"
        if any(k in s for k in ("axilla", "arm")):
            return "Nodal", "Superficial_Axilla"
        if any(k in s for k in ("inguinal", "leg")):
            return "Nodal", "Superficial_Inguinal"
        if any(k in s for k in ("intra-abdominal", "abdominal", "retroperiton", "mesenter")):
            return "Nodal", "Deep_Abdominal"
        if any(k in s for k in ("intrathoracic", "mediastin", "thorac")):
            return "Nodal", "Deep_Thoracic"
        return "Nodal", "LN_NOS"
    if "anterior mediastinum" in s:
        return "Nodal", "Deep_Thoracic"
    # Immune-privileged sites
    if any(k in s for k in ("brain", "cns", "central nervous", "cerebell", "pcnsl", "epidural")):
        return "IP_CNS", ""
    if any(k in s for k in ("testis", "testes", "testic", "tl", "ptl")):
        return "IP_Testis", ""
    # GI / Mucosal / Waldeyer
    if any(k in s for k in ("stomach", "gastric", "intestin", "colon", "jejun", "gi", "tonsil", "adenoid", "ent", "salivary", "submandibular")):
        return "GI_Mucosa", ""
    # Other extranodal organs
    if any(k in s for k in ("thyroid", "breast", "bone", "skin", "ovary", "spleen", "liver", "pleural", "pericardial", "peritoneum", "soft tissue", "connective")):
        return "Other_Extranodal", ""
    return "Other_Extranodal", ""


def norm_lymphgen7(raw: str) -> str:
    s = (raw or "").strip()
    if not s or s.upper() in ("MISSING", "NA", "NONE"):
        return ""
    if "/" in s:
        return "Composite"
    su = s.upper()
    if su in ("NEC", "OTHER", "UNCLASSIFIED"):
        return "Other"
    if su in ("EZB-MYC", "EZB-MYC+", "EZB_MYC+"):
        return "EZB-MYC+"
    if su in ("EZB-MYC-", "EZB_MYC-"):
        return "EZB-MYC-"
    if su == "EZB":
        return "EZB-MYC-"  # when parsed from lymphgen_class_myc column (where EZB-MYC is already split)
    if su in ("MCD", "BN2", "N1", "ST2", "A53"):
        return su
    return s


def build_gse181063() -> list[dict[str, Any]]:
    rows = read_csv(AUDIT / "geo_GSE181063_metadata.csv")
    out = []
    for r in rows:
        dx = (r.get("case_diagnostic_subtype_icdo3") or "").strip()
        is_dlbcl = dx in ("Diffuse large B-cell lymphoma, NOS", "Primary DLBCL of the CNS")
        reg = (r.get("firstline_regimen") or "").strip()
        is_rchop = reg == "CHOP-R"
        ldh_raw = (r.get("ldh") or "").strip().lower()
        ldh_bin = ldh_raw if ldh_raw in ("raised", "normal") else ""
        en_num, en_grp = map_eni_group(r.get("num_extranodal"))
        lg_raw = (r.get("lymphgen_class_myc_pmid_32187361") or "").strip()
        site_raw = "Primary CNS" if dx == "Primary DLBCL of the CNS" else ""
        site_dom = "IP_CNS" if dx == "Primary DLBCL of the CNS" else ("Nodal_ENI0" if en_grp == "0" else "")
        notes = []
        if not is_dlbcl:
            notes.append(f"exclude_non_dlbcl:{dx}")
        if is_dlbcl and not is_rchop:
            notes.append(f"non_rchop:{reg}")
        out.append(blank_row(
            cohort="GSE181063",
            sample_id=r["geo_accession"],
            patient_id=r.get("pid_pmid_32187361") or r.get("title", ""),
            platform=r.get("platform_id", "GPL14951"),
            modality="Illumina_DASL",
            diagnosis_clean=dx,
            include_main_dlbcl=str(is_dlbcl),
            treatment_raw=reg,
            is_rchop_like=str(is_rchop),
            os_time_years=r.get("os_followup_y", ""),
            os_event=r.get("os_status", "") if r.get("os_status") in ("0", "1") else "",
            age=r.get("age_at_diagnosis", ""),
            sex=norm_sex(r.get("Sex", "")),
            stage=r.get("Stage", ""),
            ipi=r.get("ipi_score", ""),
            coo=norm_coo(r.get("pred_combine", "")),
            lymphgen_raw=lg_raw,
            lymphgen_7=norm_lymphgen7(lg_raw),
            hmrn_class=r.get("modified_hmrn_class_pmid_32187361", ""),
            site_raw=site_raw,
            site_domain=site_dom,
            num_extranodal=en_num,
            eni_group=en_grp,
            ldh_binary=ldh_bin,
            qc_notes=";".join(notes),
        ))
    return out


def build_gse10846() -> list[dict[str, Any]]:
    rows = read_csv(AUDIT / "geo_GSE10846_metadata.csv")
    out = []
    for r in rows:
        sub_dx = (r.get("Clinical info") or "").replace("Submitting diagnosis:", "").strip()
        coo_raw = (r.get("Clinical info_6") or "").replace("Final microarray diagnosis:", "").strip()
        stat_raw = (r.get("Clinical info_7") or "").replace("Follow up status:", "").strip().upper()
        fup_raw = (r.get("Clinical info_8") or "").replace("Follow up years:", "").strip()
        tx_raw = (r.get("Clinical info_9") or "").replace("Chemotherapy:", "").strip()
        stage_raw = (r.get("Clinical info_11") or "").replace("Stage:", "").strip()
        ldh_raw = (r.get("Clinical info_12") or "").replace("LDH ratio:", "").strip()
        eni_raw = (r.get("Clinical info_13") or "").replace("Number of extranodal sites:", "").strip()

        is_dlbcl = sub_dx == "DLBCL"
        is_rchop = "R-CHOP" in tx_raw
        os_event = "1" if stat_raw == "DEAD" else ("0" if stat_raw == "ALIVE" else "")
        os_time = to_float(fup_raw)
        ldh_val = to_float(ldh_raw)
        ldh_bin = ""
        ldh_bin3 = ""
        if ldh_val is not None:
            ldh_bin = "raised" if ldh_val > 1.0 else "normal"
            ldh_bin3 = "<=1x" if ldh_val <= 1.0 else ("1-3x" if ldh_val <= 3.0 else ">3x")
        en_num, en_grp = map_eni_group(eni_raw)
        notes = []
        if not is_dlbcl:
            notes.append("exclude_non_dlbcl")
        if is_dlbcl and not is_rchop:
            notes.append("CHOP_no_rituximab")

        out.append(blank_row(
            cohort="GSE10846",
            sample_id=r["geo_accession"],
            patient_id=r.get("source_name_ch1", ""),
            platform=r.get("platform_id", "GPL570"),
            modality="Affymetrix_GPL570",
            diagnosis_clean=sub_dx,
            include_main_dlbcl=str(is_dlbcl),
            treatment_raw=tx_raw,
            is_rchop_like=str(is_rchop),
            os_time_years=f"{os_time:.4f}" if os_time is not None else "",
            os_event=os_event,
            age=r.get("Age", ""),
            sex=norm_sex(r.get("Gender", "")),
            stage=stage_raw if stage_raw != "NA" else "",
            coo=norm_coo(coo_raw),
            site_raw=r.get("Tissue", "lymph node"),
            site_domain="Nodal",
            ln_region_group="LN_NOS",
            num_extranodal=en_num,
            eni_group=en_grp,
            ldh_binary=ldh_bin,
            ldh_ratio=f"{ldh_val:.4f}" if ldh_val is not None else "",
            ldh_nccn_bin=ldh_bin3,
            qc_notes=";".join(notes),
        ))
    return out


def build_gse125966() -> list[dict[str, Any]]:
    rows = read_csv(AUDIT / "geo_GSE125966_metadata.csv")
    out = []
    for r in rows:
        ost = to_float(r.get("ostt"))
        pfst = to_float(r.get("pfstt"))
        tx = (r.get("treatment") or "").strip()
        desc = r.get("description", "")
        m_tok = re.search(r"bo21005\d+", desc)
        pid = m_tok.group(0) if m_tok else r.get("title", "")
        out.append(blank_row(
            cohort="GSE125966",
            sample_id=r["geo_accession"],
            patient_id=pid,
            platform=r.get("platform_id", "GPL16791"),
            modality="Bulk_RNAseq",
            diagnosis_clean="DLBCL",
            include_main_dlbcl="True",
            treatment_raw=tx,
            is_rchop_like="True",  # GOYA: R-CHOP (Rituximab) vs G-CHOP (GA101)
            os_time_years=f"{ost/365.25:.4f}" if ost is not None else "",
            os_event=r.get("oscs", "") if r.get("oscs") in ("0", "1") else "",
            pfs_time_years=f"{pfst/365.25:.4f}" if pfst is not None else "",
            pfs_event=r.get("pfscs", "") if r.get("pfscs") in ("0", "1") else "",
            sex=norm_sex(r.get("Sex", "")),
            ipi=r.get("ipi", ""),
            coo=norm_coo(r.get("cell of origin", "")),
            qc_notes=f"GOYA_arm:{tx}",
        ))
    return out


def build_gse87371() -> list[dict[str, Any]]:
    rows = read_csv(AUDIT / "geo_GSE87371_metadata.csv")
    out = []
    for r in rows:
        coo_c = norm_coo(r.get("coo", ""))
        is_dlbcl = coo_c != "PMBL"
        tx = (r.get("treatment") or "").strip()
        is_rchop = "R-" in tx.upper()
        # CRITICAL: GSE87371 description states CENS_OS: 0=event, 1=censored -> INVERT!
        raw_os_c = (r.get("cens_os") or "").strip()
        raw_pfs_c = (r.get("cens_pfs") or "").strip()
        os_ev = "1" if raw_os_c == "0" else ("0" if raw_os_c == "1" else "")
        pfs_ev = "1" if raw_pfs_c == "0" else ("0" if raw_pfs_c == "1" else "")
        ost = to_float(r.get("os_time"))
        pfst = to_float(r.get("pfs_time"))
        notes = ["inverted_cens_coding_fixed"]
        if not is_dlbcl:
            notes.append("exclude_PMBL")
        out.append(blank_row(
            cohort="GSE87371",
            sample_id=r["geo_accession"],
            patient_id=r.get("ID", ""),
            platform=r.get("platform_id", "GPL570"),
            modality="Affymetrix_GPL570",
            diagnosis_clean="PMBL" if not is_dlbcl else "DLBCL",
            include_main_dlbcl=str(is_dlbcl),
            treatment_raw=tx,
            is_rchop_like=str(is_rchop),
            os_time_years=f"{ost/12.0:.4f}" if ost is not None else "",
            os_event=os_ev,
            pfs_time_years=f"{pfst/12.0:.4f}" if pfst is not None else "",
            pfs_event=pfs_ev,
            age=r.get("age", ""),
            sex=norm_sex(r.get("Sex", "")),
            stage=(r.get("Stage") or "").replace("STAGE ", "").strip(),
            ipi=r.get("ipi", ""),
            coo=coo_c,
            qc_notes=";".join(notes),
        ))
    return out


def build_gse98588() -> list[dict[str, Any]]:
    rows = read_csv(AUDIT / "geo_GSE98588_metadata.csv")
    chapuy_map: dict[str, dict[str, str]] = {}
    cp = LABELS / "Roider2024_MetaData_Chapuy_2018.txt"
    if cp.exists():
        for cr in read_csv(cp, delimiter="\t"):
            pid = (cr.get("PatientID") or "").strip()
            if pid:
                chapuy_map[pid] = cr
                # Also index stripped suffix/prefix variants
                chapuy_map[pid.replace("-", "").upper()] = cr
    c_to_lg = {"1": "BN2", "2": "A53", "3": "EZB", "4": "ST2", "5": "MCD", "0": "Other"}
    out = []
    matched = 0
    for r in rows:
        desc = (r.get("description") or "").strip()
        title = (r.get("title") or "").strip()
        cm = chapuy_map.get(desc) or chapuy_map.get(title) or chapuy_map.get(desc.replace("-", "").upper()) or {}
        if cm:
            matched += 1
        cl = (cm.get("Cluster") or "").strip()
        ost = to_float(cm.get("time_os"))
        pfst = to_float(cm.get("time_pfs"))
        out.append(blank_row(
            cohort="GSE98588",
            sample_id=r["geo_accession"],
            patient_id=desc or title,
            platform=r.get("platform_id", "GPL570"),
            modality="Affymetrix_GPL570",
            diagnosis_clean="DLBCL",
            include_main_dlbcl="True",
            treatment_raw="R-CHOP_like_Chapuy2018",
            is_rchop_like="True" if cm else "",
            os_time_years=f"{ost:.4f}" if ost is not None else "",
            os_event=cm.get("status_os", ""),
            pfs_time_years=f"{pfst:.4f}" if pfst is not None else "",
            pfs_event=cm.get("status_pfs", ""),
            age=cm.get("Age", ""),
            sex=norm_sex(cm.get("Gender", "")),
            ipi=cm.get("IPI", ""),
            coo=norm_coo(cm.get("Subtype", "")),
            chapuy_cluster=f"C{cl}" if cl else "",
            lymphgen_raw=f"Chapuy_C{cl}" if cl else "",
            lymphgen_7=c_to_lg.get(cl, ""),
            qc_notes=f"chapuy_matched:{bool(cm)}",
        ))
    print(f"  GSE98588 matched to Chapuy 2018 metadata: {matched}/{len(rows)}", flush=True)
    return out


def build_gse117556() -> list[dict[str, Any]]:
    rows = read_csv(AUDIT / "geo_GSE117556_metadata.csv")
    out = []
    for r in rows:
        ms = (r.get("molecular subtype") or "").strip()
        out.append(blank_row(
            cohort="GSE117556",
            sample_id=r["geo_accession"],
            patient_id=r.get("source_name_ch1", ""),
            platform=r.get("platform_id", "GPL14951"),
            modality="Illumina_DASL",
            diagnosis_clean="DLBCL",
            include_main_dlbcl="True",
            treatment_raw="REMoDL-B_RCHOP_vs_RBCHOP",
            is_rchop_like="True",
            coo=norm_coo(r.get("molecular coo subtype", "")),
            lymphgen_raw=ms if ms == "MHG" else "",
            qc_notes="MHG_calibration_cohort",
        ))
    return out


def build_gse23501() -> list[dict[str, Any]]:
    rows = read_csv(AUDIT / "geo_GSE23501_metadata.csv")
    out = []
    for r in rows:
        site = (r.get("tissue") or "").strip()
        sdom, lnreg = map_site_domain(site)
        tx = (r.get("txprimary") or "").strip()
        is_rchop = "RITU" in tx.upper() and "CHOP" in tx.upper()
        os_ev = "1" if (r.get("code_os") or "").lower() == "dead" else ("0" if (r.get("code_os") or "").lower() == "alive" else "")
        pfs_ev = "1" if (r.get("code_pfs") or "").lower() == "dead" else ("0" if (r.get("code_pfs") or "").lower() == "alive" else "")
        out.append(blank_row(
            cohort="GSE23501",
            sample_id=r["geo_accession"],
            patient_id=r.get("description", ""),
            platform=r.get("platform_id", "GPL570"),
            modality="Affymetrix_GPL570",
            diagnosis_clean=r.get("pathology", "DLBCL"),
            include_main_dlbcl="True",
            treatment_raw=tx,
            is_rchop_like=str(is_rchop),
            os_time_years=r.get("overall_survival (years)", ""),
            os_event=os_ev,
            pfs_time_years=r.get("progression-free_survival (years)", ""),
            pfs_event=pfs_ev,
            age=r.get("age", ""),
            sex=norm_sex(r.get("gender", "")),
            stage=r.get("ipi_stage", ""),
            coo=norm_coo(r.get("molecular_subtype_by_gene_expression", "")),
            site_raw=site,
            site_domain=sdom,
            ln_region_group=lnreg,
        ))
    return out


def build_site_cohorts() -> dict[str, list[dict[str, Any]]]:
    cohorts: dict[str, list[dict[str, Any]]] = {}

    # GSE10524 (GPL570 RNA part2)
    r105 = read_csv(AUDIT / "geo_GSE10524_part2_metadata.csv")
    out = []
    for r in r105:
        src = (r.get("source_name_ch1") or "").strip()
        sdom, lnreg = map_site_domain(src)
        t_txt = r.get("Tissue", "")
        sex = "Male" if "Gender: Male" in t_txt else ("Female" if "Gender: Female" in t_txt else "")
        out.append(blank_row(
            cohort="GSE10524",
            sample_id=r["geo_accession"],
            patient_id=r.get("title", ""),
            platform="GPL570",
            modality="Affymetrix_GPL570",
            diagnosis_clean=src,
            include_main_dlbcl="True",
            sex=sex,
            site_raw=src,
            site_domain=sdom,
            ln_region_group=lnreg,
        ))
    cohorts["GSE10524"] = out

    # GSE61578 (GPL570 expression part1)
    r615 = read_csv(AUDIT / "geo_GSE61578_part1_metadata.csv")
    out = []
    for r in r615:
        src = (r.get("source_name_ch1") or "").strip()
        sdom, lnreg = ("Nodal", "LN_NOS") if src == "DLBCL" else map_site_domain(src)
        out.append(blank_row(
            cohort="GSE61578",
            sample_id=r["geo_accession"],
            patient_id=r.get("title", ""),
            platform="GPL570",
            modality="Affymetrix_GPL570",
            diagnosis_clean=src,
            include_main_dlbcl="True",
            site_raw=src,
            site_domain=sdom,
            ln_region_group=lnreg,
        ))
    cohorts["GSE61578"] = out

    # GSE11392
    r113 = read_csv(AUDIT / "geo_GSE11392_metadata.csv")
    out = []
    for r in r113:
        tis = (r.get("Tissue") or "").strip()
        sdom, lnreg = map_site_domain(tis)
        out.append(blank_row(
            cohort="GSE11392",
            sample_id=r["geo_accession"],
            patient_id=r.get("title", ""),
            platform=r.get("platform_id", "GPL6848"),
            modality="Agilent_TwoColor",
            diagnosis_clean=r.get("source_name_ch1", "DLBCL"),
            include_main_dlbcl="True",
            site_raw=tis,
            site_domain=sdom,
            ln_region_group=lnreg,
        ))
    cohorts["GSE11392"] = out

    # GSE34771 (PCNSL with survival)
    r347 = read_csv(AUDIT / "geo_GSE34771_metadata.csv")
    out = []
    for r in r347:
        st_raw = (r.get("outcome") or "").strip().lower()
        os_ev = "1" if any(k in st_raw for k in ("dead", "death", "1")) else ("0" if any(k in st_raw for k in ("alive", "0")) else "")
        st_str = (r.get("survival time") or "").strip().lower()
        if "less than 1" in st_str:
            surv_yr = 0.5
        elif "1-2" in st_str:
            surv_yr = 1.5
        elif "2-3" in st_str:
            surv_yr = 2.5
        elif "more than 3" in st_str:
            surv_yr = 3.5
        else:
            surv_yr = None
        out.append(blank_row(
            cohort="GSE34771",
            sample_id=r["geo_accession"],
            patient_id=r.get("title", ""),
            platform=r.get("platform_id", "GPL570"),
            modality="Affymetrix_GPL570",
            diagnosis_clean="PCNSL",
            include_main_dlbcl="True",
            treatment_raw="PCNSL_HD_MTX_based",
            is_rchop_like="False",
            os_time_years=f"{surv_yr:.4f}" if surv_yr is not None else "",
            os_event=os_ev,
            site_raw="brain",
            site_domain="IP_CNS",
            qc_notes="PCNSL_independent_survival_do_not_pool_with_RCHOP",
        ))
    cohorts["GSE34771"] = out

    # GSE182362 (ONLY GPL17077 part2 = 16 pretreatment primary gastric DLBCL)
    r182 = read_csv(AUDIT / "geo_GSE182362_part2_metadata.csv")
    out = []
    for r in r182:
        out.append(blank_row(
            cohort="GSE182362",
            sample_id=r["geo_accession"],
            patient_id=r.get("title", ""),
            platform="GPL17077",
            modality="Agilent_GPL17077",
            diagnosis_clean="Primary gastric DLBCL",
            include_main_dlbcl="True",
            site_raw="stomach",
            site_domain="GI_Mucosa",
            qc_notes="GPL17077_pretreatment_patient_biopsies_only",
        ))
    cohorts["GSE182362"] = out

    return cohorts


def build_gdc_cohorts() -> dict[str, list[dict[str, Any]]]:
    cohorts: dict[str, list[dict[str, Any]]] = {}

    # Load Roider2024_MetaData_Schmitz_2018.txt for NCICCR survival & subtype
    schmitz_map: dict[str, dict[str, str]] = {}
    sp = LABELS / "Roider2024_MetaData_Schmitz_2018.txt"
    if sp.exists():
        for sr in read_csv(sp, delimiter="\t"):
            pid = (sr.get("PatientID") or "").strip()
            if pid:
                schmitz_map[pid] = sr

    for proj in ["NCICCR-DLBCL", "TCGA-DLBC", "CTSP-DLBCL1"]:
        rows = read_csv(AUDIT / f"gdc_{proj}_clinical.csv")
        out = []
        n_schmitz_match = 0
        for r in rows:
            sid = r["submitter_id"]
            sm = schmitz_map.get(sid, {}) if proj == "NCICCR-DLBCL" else {}
            if sm:
                n_schmitz_match += 1
            vs = (r.get("vital_status") or "").strip().lower()
            dtd = to_float(r.get("days_to_death"))
            dtf = to_float(r.get("days_to_last_follow_up"))
            os_ev = sm.get("status_os") or ("1" if vs == "dead" else ("0" if vs == "alive" else ""))
            os_y = to_float(sm.get("time_os"))
            if os_y is None:
                days = dtd if (vs == "dead" and dtd is not None) else (dtf if dtf is not None else dtd)
                os_y = days / 365.25 if days is not None else None
            pfs_y = to_float(sm.get("time_pfs"))
            pfs_ev = sm.get("status_pfs", "")

            organ = (r.get("tissue_or_organ_of_origin") or "").strip()
            biopsy = (r.get("site_of_resection_or_biopsy") or "").strip()
            site_raw = organ if organ and organ not in ("MISSING", "Not Reported") else biopsy
            if proj == "NCICCR-DLBCL":
                site_dom, ln_reg = "", ""  # GDC hardcoded all 489 to Lymph node, NOS; do NOT treat as true pure nodal!
            else:
                site_dom, ln_reg = map_site_domain(site_raw)

            lg_raw = (sm.get("GenSubtype") or "").strip()
            out.append(blank_row(
                cohort=proj,
                sample_id=sid,
                patient_id=sid,
                platform="GDC_STAR_RNAseq",
                modality="Bulk_RNAseq",
                diagnosis_clean="DLBCL",
                include_main_dlbcl="True",
                treatment_raw="R-CHOP_like" if (proj == "NCICCR-DLBCL" and sm) else "",
                is_rchop_like="True" if (proj == "NCICCR-DLBCL" and sm) else "",
                os_time_years=f"{os_y:.4f}" if os_y is not None else "",
                os_event=os_ev,
                pfs_time_years=f"{pfs_y:.4f}" if pfs_y is not None else "",
                pfs_event=pfs_ev,
                age=sm.get("Age") or r.get("age_at_index", ""),
                sex=norm_sex(sm.get("Gender") or r.get("gender", "")),
                stage=r.get("ann_arbor_stage", ""),
                ipi=sm.get("IPIgroup", ""),
                coo=norm_coo(sm.get("Subtype", "")),
                lymphgen_raw=lg_raw,
                lymphgen_7=norm_lymphgen7(lg_raw),
                site_raw=site_raw,
                site_domain=site_dom,
                ln_region_group=ln_reg,
                qc_notes="GDC_site_hardcoded_NOS_masked" if proj == "NCICCR-DLBCL" else "",
            ))
        if proj == "NCICCR-DLBCL":
            print(f"  NCICCR-DLBCL matched to Schmitz 2018 survival/subtype: {n_schmitz_match}/{len(rows)}", flush=True)
        cohorts[proj] = out
    return cohorts


def main() -> None:
    all_cohorts: dict[str, list[dict[str, Any]]] = {}
    all_cohorts["GSE181063"] = build_gse181063()
    all_cohorts["GSE10846"] = build_gse10846()
    all_cohorts["GSE125966"] = build_gse125966()
    all_cohorts["GSE87371"] = build_gse87371()
    all_cohorts["GSE98588"] = build_gse98588()
    all_cohorts["GSE117556"] = build_gse117556()
    all_cohorts["GSE23501"] = build_gse23501()
    all_cohorts.update(build_site_cohorts())
    all_cohorts.update(build_gdc_cohorts())

    master: list[dict[str, Any]] = []
    md_lines = [
        "# Phase 1D Unified Clinical Harmonization QC Report",
        "",
        "| Cohort | Total N | Pure DLBCL | R-CHOP-like | With OS | With LymphGen | With Site Domain | With Regional LN | With LDH |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for name, rows in all_cohorts.items():
        write_csv(OUT_CLIN / f"{name}_clinical.csv", rows)
        master.extend(rows)
        n_tot = len(rows)
        n_dlbcl = sum(r["include_main_dlbcl"] == "True" for r in rows)
        n_rchop = sum(r["include_main_dlbcl"] == "True" and r["is_rchop_like"] == "True" for r in rows)
        n_os = sum(r["include_main_dlbcl"] == "True" and r["os_time_years"] != "" and r["os_event"] != "" for r in rows)
        n_lg = sum(r["include_main_dlbcl"] == "True" and r["lymphgen_7"] != "" for r in rows)
        n_site = sum(r["include_main_dlbcl"] == "True" and r["site_domain"] not in ("", "Nodal_ENI0") for r in rows)
        n_lnreg = sum(r["include_main_dlbcl"] == "True" and r["ln_region_group"] not in ("", "LN_NOS") for r in rows)
        n_ldh = sum(r["include_main_dlbcl"] == "True" and r["ldh_binary"] != "" for r in rows)
        md_lines.append(
            f"| **{name}** | {n_tot} | {n_dlbcl} | {n_rchop} | {n_os} | {n_lg} | {n_site} | {n_lnreg} | {n_ldh} |"
        )

    write_csv(OUT_CLIN / "master_bulk_clinical.csv", master)

    # Site domain totals across pure DLBCL
    dom_cnt = Counter(r["site_domain"] for r in master if r["include_main_dlbcl"] == "True" and r["site_domain"])
    ln_cnt = Counter(r["ln_region_group"] for r in master if r["include_main_dlbcl"] == "True" and r["ln_region_group"] not in ("", "LN_NOS"))
    lg_cnt = Counter(r["lymphgen_7"] for r in master if r["include_main_dlbcl"] == "True" and r["lymphgen_7"])
    ldh_cnt = Counter(r["ldh_binary"] for r in master if r["include_main_dlbcl"] == "True" and r["ldh_binary"])

    md_lines += [
        "",
        "## Cross-Cohort Summary (Pure DLBCL Included)",
        f"- **Total harmonized rows**: {len(master)} (Pure DLBCL: {sum(r['include_main_dlbcl']=='True' for r in master)})",
        f"- **Site domains**: `{dict(dom_cnt)}`",
        f"- **Regional LN strata (TCGA-DLBC)**: `{dict(ln_cnt)}`",
        f"- **LymphGen / Chapuy mapped labels (before adding full Wright 2020 7-class)**: `{dict(lg_cnt)}`",
        f"- **Serum LDH binary labels**: `{dict(ldh_cnt)}`",
    ]
    report_p = OUT_CLIN / "harmonization_qc_report.md"
    report_p.write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    print("\n".join(md_lines), flush=True)


if __name__ == "__main__":
    main()
