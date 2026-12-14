#!/usr/bin/env python3
"""
Phase 5C: Generate Self-Contained Interactive HTML Clinical Report &
          Live Tri-Axis DLBCL Risk Calculator / Dynamic Nomogram
          -> manuscript/TriAxis_DLBCL_Interactive_Clinical_Report.html
"""
import csv
import json
from pathlib import Path

ROOT = Path(".")
OUT_HTML = ROOT / "manuscript" / "TriAxis_DLBCL_Interactive_Clinical_Report.html"


def read_csv_dicts(rel_path: str):
    p = ROOT / rel_path
    with p.open("r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


# Load all exact verified results directly from Phase 2-4 CSVs
data_payload = {
    "cohorts": read_csv_dicts("results/phase4/Table1_cohort_summary_exact.csv"),
    "axis1_core": read_csv_dicts("results/phase3/axis1_lg7_4core_validation.csv"),
    "axis1_orth": read_csv_dicts("results/phase3/axis1_lg7_3orthogonal_validation.csv"),
    "axis2_vp": read_csv_dicts("results/phase3/axis2_variance_partitioning_genotype_vs_site.csv"),
    "axis2_drift": read_csv_dicts("results/phase3/axis2_biopsy_site_drift_audit.csv"),
    "axis3_val": read_csv_dicts("results/phase3/axis3_ldh_rna_external_validation.csv"),
    "axis3_2x2": read_csv_dicts("results/phase3/axis3_2x2_discordant_biology_and_5yrOS.csv"),
    "cox_locked": read_csv_dicts("results/phase4/triaxis_cox_locked_coefficients.csv"),
    "val_6coh": read_csv_dicts("results/phase4/triaxis_6cohort_validation_metrics.csv"),
    "bench_m04": read_csv_dicts("results/phase4/benchmark_M0_to_M4_metrics.csv"),
    "bench_inc": read_csv_dicts("results/phase4/benchmark_M4_incremental_LRT_cNRI_IDI.csv"),
    "cal_3yr": read_csv_dicts("results/phase4/external_3yr_calibration_M4.csv"),
    "targets": read_csv_dicts("results/phase4/triaxis_therapeutic_target_vulnerabilities.csv"),
    "goya_int": read_csv_dicts("results/phase4/goya_treatment_interaction_GA101_vs_R.csv"),
    "all_comp": read_csv_dicts("results/phase4/comprehensive_mainstream_model_comparison.csv"),
}

# Exact verified model constants from phase5_00_manuscript_exact_numbers.R (Hierarchical Ridge Cox, alpha=0)
model_constants = {
    "mu_score": -0.000023,
    "sd_score": 0.304938,
    "cut_low": -0.5316,
    "cut_high": 0.4389,
    "coefs": {
        "M_LDH": 0.13020,
        "g_MYC_DZ": 0.08250,
        "g_N1": 0.08188,
        "g_MCD": 0.06458,
        "g_ST2": -0.06142,
        "g_EZB": -0.05506,
        "E_TME_FMAC_SPP1": 0.04197,
        "E_IP_Adaptation": 0.04094,
        "E_TME_LN_Protect": -0.03883,
        "g_BN2": 0.02557,
        "g_A53": -0.02135,
        "E_TME_TEX_Exhaust": -0.01941,
        "E_ImmuneEscape_MHC": -0.01231,
        "g_EZB_x_E_TME_LN_Protect": -0.03433,
        "E_TME_FMAC_SPP1_x_M_LDH": 0.02758,
        "g_MYC_DZ_x_M_LDH": 0.02627,
        "E_TME_LN_Protect_x_M_LDH": -0.02332,
        "g_A53_x_M_LDH": -0.02039,
        "E_TME_TEX_Exhaust_x_M_LDH": 0.01928,
        "g_MCD_x_E_TME_FMAC_SPP1": -0.00745,
        "g_MCD_x_E_IP_Adaptation": 0.00493,
        "g_MCD_x_M_LDH": -0.00480,
        "g_MYC_DZ_x_E_ImmuneEscape_MHC": -0.00007,
    },
    # Frozen Training M4 Slopes (GSE181063+NCICCR) + External R-CHOP (N=971) CITL Breslow Baseline
    "m4_ipi_coef": 0.402783,
    "m4_tri_coef": 0.339285,
    # Exact uncentered Breslow cumulative baseline hazards H0_CITL(t) at t = 0, 1, 2, 3, 5 years
    "H0_grid": [
        {"t": 0, "h": 0.0},
        {"t": 1, "h": 0.03734},
        {"t": 2, "h": 0.06367},
        {"t": 3, "h": 0.07333},
        {"t": 5, "h": 0.11434},
    ],
}

html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Tri-Axis DLBCL Clinical Explorer & Interactive Risk Calculator</title>
<style>
  :root {{
    --navy: #0F2942;
    --navy-light: #1E446A;
    --crimson: #C0392B;
    --amber: #D97706;
    --emerald: #15803D;
    --blue: #2563EB;
    --purple: #7C3AED;
    --bg: #F4F7FB;
    --card: #FFFFFF;
    --border: #E2E8F0;
    --text: #1E293B;
    --muted: #64748B;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
    background: var(--bg); color: var(--text); line-height: 1.5;
  }}
  header {{
    background: linear-gradient(135deg, var(--navy) 0%, #1B3B5C 60%, #244B73 100%);
    color: #fff; padding: 26px 32px 22px; box-shadow: 0 3px 14px rgba(15,41,66,0.18);
  }}
  .header-inner {{ max-width: 1380px; margin: 0 auto; }}
  .badge-top {{
    display: inline-block; background: rgba(255,255,255,0.14); border: 1px solid rgba(255,255,255,0.28);
    padding: 3px 11px; border-radius: 999px; font-size: 12px; letter-spacing: 0.4px; margin-bottom: 8px;
  }}
  header h1 {{ margin: 0 0 6px; font-size: 24px; font-weight: 700; letter-spacing: -0.3px; }}
  header p {{ margin: 0; opacity: 0.9; font-size: 14px; max-width: 980px; }}
  .kpi-strip {{
    max-width: 1380px; margin: -14px auto 18px; padding: 0 24px;
    display: grid; grid-template-columns: repeat(auto-fit, minmax(190px, 1fr)); gap: 12px;
  }}
  .kpi {{
    background: var(--card); border: 1px solid var(--border); border-radius: 10px;
    padding: 13px 16px; box-shadow: 0 2px 8px rgba(15,41,66,0.06);
  }}
  .kpi .val {{ font-size: 22px; font-weight: 800; color: var(--navy); }}
  .kpi .val.accent {{ color: var(--crimson); }}
  .kpi .val.good {{ color: var(--emerald); }}
  .kpi .lbl {{ font-size: 12px; color: var(--muted); margin-top: 2px; }}
  .nav-tabs {{
    max-width: 1380px; margin: 0 auto 18px; padding: 0 24px;
    display: flex; flex-wrap: wrap; gap: 8px;
  }}
  .tab-btn {{
    background: var(--card); border: 1px solid var(--border); color: var(--navy);
    padding: 10px 18px; border-radius: 8px; font-weight: 600; font-size: 13.5px;
    cursor: pointer; transition: all 0.16s ease;
  }}
  .tab-btn:hover {{ border-color: var(--navy-light); background: #EFF5FB; }}
  .tab-btn.active {{ background: var(--navy); color: #fff; border-color: var(--navy); box-shadow: 0 2px 8px rgba(15,41,66,0.22); }}
  main {{ max-width: 1380px; margin: 0 auto 48px; padding: 0 24px; }}
  .tab-panel {{ display: none; }}
  .tab-panel.active {{ display: block; }}
  .grid-2 {{ display: grid; grid-template-columns: 1.05fr 1fr; gap: 18px; align-items: start; }}
  .grid-2-eq {{ display: grid; grid-template-columns: 1fr 1fr; gap: 18px; align-items: start; }}
  @media (max-width: 980px) {{ .grid-2, .grid-2-eq {{ grid-template-columns: 1fr; }} }}
  .card {{
    background: var(--card); border: 1px solid var(--border); border-radius: 12px;
    padding: 20px 22px; box-shadow: 0 2px 8px rgba(15,41,66,0.04); margin-bottom: 18px;
  }}
  .card h2 {{
    margin: 0 0 12px; font-size: 16.5px; color: var(--navy); border-bottom: 1px solid var(--border);
    padding-bottom: 8px; display: flex; justify-content: space-between; align-items: center;
  }}
  .card h3 {{ margin: 14px 0 8px; font-size: 13.5px; color: var(--navy-light); text-transform: uppercase; letter-spacing: 0.4px; }}
  .preset-bar {{ display: flex; flex-wrap: wrap; gap: 7px; margin-bottom: 14px; }}
  .preset-btn {{
    background: #F1F5F9; border: 1px solid #CBD5E1; color: var(--navy);
    padding: 5px 10px; border-radius: 6px; font-size: 12px; font-weight: 600; cursor: pointer;
  }}
  .preset-btn:hover {{ background: #E2E8F0; border-color: var(--navy); }}
  .ctrl-grid {{ display: grid; grid-template-columns: 1fr 1fr; gap: 10px 18px; }}
  @media (max-width: 640px) {{ .ctrl-grid {{ grid-template-columns: 1fr; }} }}
  .slider-row {{ margin-bottom: 6px; }}
  .slider-hdr {{ display: flex; justify-content: space-between; font-size: 12.5px; font-weight: 600; margin-bottom: 2px; }}
  .slider-hdr .tag {{ font-weight: 700; font-family: ui-monospace, Consolas, monospace; color: var(--navy); }}
  .slider-sub {{ font-size: 11px; color: var(--muted); margin-bottom: 3px; }}
  input[type=range] {{ width: 100%; accent-color: var(--navy); cursor: pointer; }}
  select, input[type=search] {{
    width: 100%; padding: 7px 10px; border: 1px solid #CBD5E1; border-radius: 7px;
    font-size: 13px; background: #fff; color: var(--text);
  }}
  .score-banner {{
    border-radius: 10px; padding: 16px 18px; color: #fff; margin-bottom: 14px;
    display: flex; justify-content: space-between; align-items: center; flex-wrap: wrap; gap: 12px;
  }}
  .score-banner.low {{ background: linear-gradient(135deg, #1E4E79, #2563EB); }}
  .score-banner.int {{ background: linear-gradient(135deg, #B45309, #D97706); }}
  .score-banner.high {{ background: linear-gradient(135deg, #991B1B, #DC2626); }}
  .score-big {{ font-size: 32px; font-weight: 800; line-height: 1.05; }}
  .pill {{
    display: inline-block; padding: 3px 10px; border-radius: 999px; font-size: 12px; font-weight: 700;
    background: rgba(255,255,255,0.2); border: 1px solid rgba(255,255,255,0.35);
  }}
  .mini-metrics {{ display: grid; grid-template-columns: repeat(3, 1fr); gap: 10px; margin-bottom: 14px; }}
  .mini-box {{
    background: #F8FAFC; border: 1px solid var(--border); border-radius: 8px; padding: 10px 12px; text-align: center;
  }}
  .mini-box .mv {{ font-size: 20px; font-weight: 800; color: var(--navy); }}
  .mini-box .ml {{ font-size: 11.5px; color: var(--muted); }}
  .alert-box {{
    border-left: 4px solid var(--navy); background: #F8FAFC; padding: 11px 14px;
    border-radius: 6px; font-size: 13px; margin-top: 10px;
  }}
  .alert-box.warn {{ border-left-color: var(--crimson); background: #FEF2F2; }}
  .alert-box.good {{ border-left-color: var(--emerald); background: #F0FDF4; }}
  .alert-box.info {{ border-left-color: var(--amber); background: #FFFBEB; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 12.5px; }}
  th {{
    background: #F1F5F9; color: var(--navy); text-align: left; padding: 8px 10px;
    border-bottom: 2px solid #CBD5E1; font-weight: 700; white-space: nowrap;
  }}
  td {{ padding: 7px 10px; border-bottom: 1px solid var(--border); }}
  tr:hover td {{ background: #F8FAFC; }}
  .num {{ text-align: right; font-family: ui-monospace, Consolas, monospace; }}
  .quad-grid {{ display: grid; grid-template-columns: 1fr 1fr; gap: 12px; }}
  .quad {{
    border: 1px solid var(--border); border-radius: 10px; padding: 14px; background: #fff;
    border-top: 4px solid var(--navy);
  }}
  .quad.q1 {{ border-top-color: #2563EB; }}
  .quad.q2 {{ border-top-color: #D97706; }}
  .quad.q3 {{ border-top-color: #0D9488; }}
  .quad.q4 {{ border-top-color: #DC2626; }}
  .fig-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(380px, 1fr)); gap: 16px; }}
  .fig-card {{
    background: #fff; border: 1px solid var(--border); border-radius: 10px; overflow: hidden;
    cursor: pointer; transition: transform 0.15s ease, box-shadow 0.15s ease;
  }}
  .fig-card:hover {{ transform: translateY(-2px); box-shadow: 0 8px 20px rgba(15,41,66,0.12); }}
  .fig-card img {{ width: 100%; height: 250px; object-fit: contain; background: #fff; padding: 8px; border-bottom: 1px solid var(--border); }}
  .fig-card .fc-body {{ padding: 12px 14px; }}
  .fig-card .fc-title {{ font-weight: 700; font-size: 13.5px; color: var(--navy); margin-bottom: 4px; }}
  .fig-card .fc-desc {{ font-size: 12px; color: var(--muted); }}
  #lightbox {{
    display: none; position: fixed; inset: 0; background: rgba(15,23,42,0.88); z-index: 9999;
    align-items: center; justify-content: center; padding: 24px; cursor: zoom-out;
  }}
  #lightbox img {{ max-width: 95vw; max-height: 92vh; background: #fff; border-radius: 8px; padding: 8px; }}
  footer {{
    text-align: center; font-size: 12px; color: var(--muted); padding: 16px 24px 32px;
    border-top: 1px solid var(--border); max-width: 1380px; margin: 0 auto;
  }}
</style>
</head>
<body>

<header>
  <div class="header-inner">
    <div class="badge-top">Tri-Axis DLBCL Multi-Omic Framework • 100% Open-Access • Research Use Only</div>
    <h1>Tri-Axis Transcriptomic Disentanglement &amp; Interactive Prognostic Calculator in DLBCL</h1>
    <p>Integrating <strong>Axis 1 (LG7-RNA 7-Class Genetics)</strong> &times; <strong>Axis 2 (PEF-Cleaned Site-TME Niche)</strong> &times; <strong>Axis 3 (Burden-Independent LDH-RNA Metabolic Axis)</strong> across <strong>15 harmonized bulk cohorts (N = 4,083 pure DLBCL)</strong> &amp; <strong>3 single-cell atlases (65,780 raw / 64,467 post-QC cells)</strong>.</p>
  </div>
</header>

<div class="kpi-strip">
  <div class="kpi"><div class="val">4,083</div><div class="lbl">Pure DLBCL Across 15 Cohorts</div></div>
  <div class="kpi"><div class="val good">0.948</div><div class="lbl">Held-Out LG7-RNA Macro-AUROC</div></div>
  <div class="kpi"><div class="val accent">24.3%</div><div class="lbl">GI Flip Rate Without G_PEF Filter</div></div>
  <div class="kpi"><div class="val accent">1.59&times;</div><div class="lbl">Concordant vs Bulk High-LDH HR</div></div>
  <div class="kpi"><div class="val">1.77&times;</div><div class="lbl">External 5-Cohort R-CHOP HR (C=0.651)</div></div>
  <div class="kpi"><div class="val good">0.776</div><div class="lbl">Zero-Refit Ext NCCN-IPI + TriAxis C</div></div>
</div>

<div class="nav-tabs">
  <button class="tab-btn active" onclick="openTab('calc', this)">1. Interactive Risk Calculator &amp; Nomogram</button>
  <button class="tab-btn" onclick="openTab('triaxis', this)">2. Tri-Axis Disentanglement &amp; 2&times;2 LDH Explorer</button>
  <button class="tab-btn" onclick="openTab('val', this)">3. Validation &amp; Strictly-External Benchmarks</button>
  <button class="tab-btn" onclick="openTab('figs', this)">4. Publication Figures Gallery (Fig 1&ndash;8)</button>
</div>

<main>
  <!-- ==================== TAB 1: CALCULATOR ==================== -->
  <section id="tab-calc" class="tab-panel active">
    <div class="grid-2">
      <div class="card">
        <h2>Individual Patient Tri-Axis Profile Input <span style="font-size:12px;color:var(--muted);font-weight:500;">(Standardized Z-Scores)</span></h2>
        <div class="preset-bar">
          <button class="preset-btn" onclick="applyPreset('ezb_low')">Nodal EZB Low-Risk</button>
          <button class="preset-btn" onclick="applyPreset('occult')">Occult Metabolic-High (Normal LDH)</button>
          <button class="preset-btn" onclick="applyPreset('bulk')">Bulk-Driven High (Raised LDH)</button>
          <button class="preset-btn" onclick="applyPreset('conc_hi')">Concordant High-LDH Aggressive</button>
          <button class="preset-btn" onclick="applyPreset('ptl')">IP-Testis MCD-TEX</button>
          <button class="preset-btn" onclick="applyPreset('pcnsl')">IP-CNS (PCNSL) MCD-FMAC</button>
        </div>

        <h3>Clinical Baseline Context</h3>
        <div class="ctrl-grid" style="margin-bottom:10px;">
          <div>
            <div class="slider-hdr"><span>Clinical IPI Score (0–5)</span><span class="tag" id="v-ipi">2</span></div>
            <input type="range" id="in-ipi" min="0" max="5" step="1" value="2" oninput="recalc()">
          </div>
          <div>
            <div class="slider-hdr"><span>Baseline Clinical Serum LDH</span></div>
            <select id="in-clin-ldh" onchange="recalc()">
              <option value="normal">Normal (&le; 1&times; ULN)</option>
              <option value="raised" selected>Raised (&gt; 1&times; ULN)</option>
            </select>
          </div>
          <div>
            <div class="slider-hdr"><span>Biopsy Anatomic Domain</span></div>
            <select id="in-site" onchange="recalc()">
              <option value="Nodal" selected>Nodal (Lymph Node)</option>
              <option value="IP_CNS">Immune-Privileged: CNS (PCNSL)</option>
              <option value="IP_Testis">Immune-Privileged: Testis (PTL)</option>
              <option value="GI_Mucosa">Extranodal: GI / Gastric Mucosa</option>
              <option value="Other_Extranodal">Other Extranodal Organ</option>
            </select>
          </div>
          <div>
            <div class="slider-hdr"><span>E_TME_TEX_Exhaust (T-Cell Exhausted)</span><span class="tag" id="v-E_TME_TEX_Exhaust">0.00</span></div>
            <input type="range" id="in-E_TME_TEX_Exhaust" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
        </div>

        <h3>Axis 1: LG7-RNA Genetic Subtype Space (7 Locked Coordinates)</h3>
        <div class="ctrl-grid">
          <div class="slider-row">
            <div class="slider-hdr"><span>g_MYC_DZ (EZB-MYC+ / MHG)</span><span class="tag" id="v-g_MYC_DZ">0.00</span></div>
            <div class="slider-sub">Adverse (HR=1.086, 100% boot) + M_LDH synergy</div>
            <input type="range" id="in-g_MYC_DZ" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
          <div class="slider-row">
            <div class="slider-hdr"><span>g_N1 (NOTCH1 / Memory-B)</span><span class="tag" id="v-g_N1">0.00</span></div>
            <div class="slider-sub">Adverse (HR=1.085, 100% boot)</div>
            <input type="range" id="in-g_N1" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
          <div class="slider-row">
            <div class="slider-hdr"><span>g_MCD (MYD88/CD79B BCR-NF&kappa;B)</span><span class="tag" id="v-g_MCD">0.00</span></div>
            <div class="slider-sub">Adverse (HR=1.067, 100% boot)</div>
            <input type="range" id="in-g_MCD" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
          <div class="slider-row">
            <div class="slider-hdr"><span>g_BN2 (BCL6 / NOTCH2)</span><span class="tag" id="v-g_BN2">0.00</span></div>
            <div class="slider-sub">Mild adverse (HR=1.026, 89% boot)</div>
            <input type="range" id="in-g_BN2" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
          <div class="slider-row">
            <div class="slider-hdr"><span>g_EZB (EZH2/BCL2 GCB)</span><span class="tag" id="v-g_EZB">0.00</span></div>
            <div class="slider-sub">Protective (HR=0.946, 100% boot) + LN synergy</div>
            <input type="range" id="in-g_EZB" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
          <div class="slider-row">
            <div class="slider-hdr"><span>g_ST2 (SGK1/TET2)</span><span class="tag" id="v-g_ST2">0.00</span></div>
            <div class="slider-sub">Protective (HR=0.940, 100% boot)</div>
            <input type="range" id="in-g_ST2" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
          <div class="slider-row">
            <div class="slider-hdr"><span>g_A53 (TP53 / Aneuploidy)</span><span class="tag" id="v-g_A53">0.00</span></div>
            <div class="slider-sub">Ridge-shrunk orthogonal term (HR=0.979)</div>
            <input type="range" id="in-g_A53" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
        </div>

        <h3>Axis 2 (Site-TME) &amp; Axis 3 (LDH-RNA Metabolic Acidification)</h3>
        <div class="ctrl-grid">
          <div class="slider-row">
            <div class="slider-hdr"><span>M_LDH (Burden-Indep. Glycolysis)</span><span class="tag" id="v-M_LDH">0.00</span></div>
            <div class="slider-sub">Strongest adverse driver (HR=1.139, 100% boot)</div>
            <input type="range" id="in-M_LDH" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
          <div class="slider-row">
            <div class="slider-hdr"><span>E_TME_FMAC_SPP1 (Fibro/M2 TAM)</span><span class="tag" id="v-E_TME_FMAC_SPP1">0.00</span></div>
            <div class="slider-sub">Adverse TME (HR=1.043, 98% boot) + M_LDH synergy</div>
            <input type="range" id="in-E_TME_FMAC_SPP1" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
          <div class="slider-row">
            <div class="slider-hdr"><span>E_IP_Adaptation (Organ IP Niche)</span><span class="tag" id="v-E_IP_Adaptation">0.00</span></div>
            <div class="slider-sub">Genotype-orthogonal IP niche (HR=1.042, 99% boot)</div>
            <input type="range" id="in-E_IP_Adaptation" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
          <div class="slider-row">
            <div class="slider-hdr"><span>E_TME_LN_Protect (FRC/GC Stroma)</span><span class="tag" id="v-E_TME_LN_Protect">0.00</span></div>
            <div class="slider-sub">Protective nodal niche (HR=0.962, 98% boot)</div>
            <input type="range" id="in-E_TME_LN_Protect" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
          <div class="slider-row">
            <div class="slider-hdr"><span>E_ImmuneEscape_MHC</span><span class="tag" id="v-E_ImmuneEscape_MHC">0.00</span></div>
            <div class="slider-sub">MHC-II/I loss index (Ridge-shrunk near null)</div>
            <input type="range" id="in-E_ImmuneEscape_MHC" min="-2.5" max="2.5" step="0.1" value="0.0" oninput="recalc()">
          </div>
        </div>
      </div>

      <div>
        <div class="card">
          <h2>Individualized Prognostic Prediction (R-CHOP Calibrated)</h2>
          <div id="score-banner" class="score-banner int">
            <div>
              <div style="font-size:12px;opacity:0.9;">Standardized TriAxisScore (Z)</div>
              <div class="score-big" id="out-score">0.00</div>
            </div>
            <div style="text-align:right;">
              <div class="pill" id="out-risk-grp">Intermediate Risk</div>
              <div style="font-size:12px;margin-top:6px;opacity:0.95;" id="out-disc-lbl">LDH Class: —</div>
            </div>
          </div>

          <div class="mini-metrics">
            <div class="mini-box"><div class="mv" id="out-os1">—</div><div class="ml">Predicted 1-Yr OS</div></div>
            <div class="mini-box"><div class="mv" id="out-os3">—</div><div class="ml">Predicted 3-Yr OS</div></div>
            <div class="mini-box"><div class="mv" id="out-os5">—</div><div class="ml">Predicted 5-Yr OS</div></div>
          </div>

          <div style="margin-bottom:14px;">
            <div style="font-size:12.5px;font-weight:700;color:var(--navy);margin-bottom:6px;">
              Individualized Survival Curve (M4: IPI + TriAxisScore vs. IPI-Only Baseline)
            </div>
            <svg id="svg-surv" viewBox="0 0 540 215" style="width:100%;height:auto;background:#FAFCFF;border:1px solid var(--border);border-radius:8px;"></svg>
          </div>

          <div>
            <div style="font-size:12.5px;font-weight:700;color:var(--navy);margin-bottom:6px;">
              Dynamic Nomogram: Log-Hazard Contribution by Tri-Axis Term
            </div>
            <svg id="svg-wf" viewBox="0 0 540 235" style="width:100%;height:auto;background:#FAFCFF;border:1px solid var(--border);border-radius:8px;"></svg>
          </div>

          <div id="out-hints"></div>
        </div>
      </div>
    </div>
  </section>

  <!-- ==================== TAB 2: TRI-AXIS & 2x2 LDH ==================== -->
  <section id="tab-triaxis" class="tab-panel">
    <div class="card">
      <h2>2&times;2 Clinical Serum LDH &times; LDH-RNA Discordant Subtypes (4 R-CHOP Cohorts, N = 1,061, Log-Rank p = 3&times;10<sup>-15</sup>)</h2>
      <p style="font-size:13px;color:var(--muted);margin-top:0;">Continuous <code>M_LDH</code> independently predicts OS after adjusting for clinical serum LDH (<strong>HR = 1.360, p = 7.57&times;10<sup>-8</sup></strong>) and IPI (<strong>HR = 1.222, p = 0.0022</strong>). Among clinically elevated-LDH patients (n = 619), <code>LDH-RNA</code> resolves a <strong>15.2-percentage-point 5-year OS gap (68.5% vs. 53.3%)</strong>.</p>
      <div class="quad-grid" id="quad-container"></div>
    </div>

    <div class="grid-2-eq">
      <div class="card">
        <h2>Axis 1 (LG7-RNA): Cross-Platform &amp; Orthogonal Validation</h2>
        <div id="tbl-axis1"></div>
      </div>
      <div class="card">
        <h2>Axis 2: Biopsy-Site Drift Without G_PEF &amp; Top Site-Intrinsic Programs</h2>
        <div id="tbl-drift" style="margin-bottom:16px;"></div>
        <h3>Top Site-Unique Programs (Adjusted for All 7 LG7 Axes + Cohort, N = 224)</h3>
        <div id="tbl-vp"></div>
      </div>
    </div>
  </section>

  <!-- ==================== TAB 3: VALIDATION & BENCHMARKS ==================== -->
  <section id="tab-val" class="tab-panel">
    <div class="card">
      <h2>Comprehensive Head-to-Head Comparison: Strictly-External &amp; Nested-CV Arenas (Zero Data Leakage)</h2>
      <div style="margin-bottom:10px;max-width:480px;">
        <select id="arena-select" onchange="renderArenaTable()">
          <option value="Arena1_StrictlyExternal_4_RCHOP_N971">Arena 1 (Strictly External): 4 R-CHOP IPI Cohorts (N = 971, Zero Overlap)</option>
          <option value="Arena2_StrictlyExternal_FullIPI_GSE10846+GSE98588" selected>Arena 2 (Strictly External): Full IPI Family GSE10846+GSE98588 (N = 230)</option>
          <option value="Arena3_NestedCV_DNA_LymphGen7_N555">Arena 3 (Strict Nested-CV): Ridge DNA LymphGen 7-Class vs TriAxis (N = 555)</option>
          <option value="Arena4a_StrictlyExternal_Young_aaIPI_N200">Arena 4a (Strictly External): Young Age &le; 60 aaIPI (N = 200)</option>
          <option value="Arena4b_NestedCV_Young_aaIPI_N481">Arena 4b (Strict Nested-CV): Pooled Young Age &le; 60 aaIPI (N = 481)</option>
          <option value="Arena5_NestedCV_LimitedStage_smIPI_N396">Arena 5 (Strict Nested-CV): Limited-Stage (Stage I/II) smIPI (N = 396)</option>
        </select>
      </div>
      <div id="tbl-arena" style="overflow-x:auto;"></div>
    </div>

    <div class="grid-2-eq">
      <div class="card">
        <h2>Zero-Refit 6-Cohort External Validation (OS &amp; PFS)</h2>
        <div id="tbl-val6"></div>
      </div>
      <div class="card">
        <h2>5-Tier Clinical Incremental Benchmark (M0 &rarr; M4)</h2>
        <div id="tbl-m04"></div>
        <h3>Incremental Significance (Nested LRT, cNRI &amp; IDI)</h3>
        <div id="tbl-inc"></div>
      </div>
    </div>

    <div class="grid-2-eq">
      <div class="card">
        <h2>Actionable Therapeutic Target Vulnerabilities (N = 4,083 Pure DLBCL)</h2>
        <div id="tbl-targets"></div>
      </div>
      <div class="card">
        <h2>Exploratory GOYA Phase III RCT (N = 553): GA101 vs. Rituximab (BH-FDR Controlled)</h2>
        <div id="tbl-goya"></div>
      </div>
    </div>

    <div class="card">
      <h2>Complete 15-Cohort Harmonized DLBCL Atlas (N = 4,083)</h2>
      <div style="margin-bottom:10px;max-width:340px;">
        <input type="search" id="coh-search" placeholder="Filter cohort or platform (e.g., RNAseq, GPL570)..." oninput="renderCohortTable()">
      </div>
      <div id="tbl-cohorts" style="overflow-x:auto;"></div>
    </div>
  </section>

  <!-- ==================== TAB 4: FIGURES GALLERY ==================== -->
  <section id="tab-figs" class="tab-panel">
    <div class="card">
      <h2>Publication-Grade Figures Gallery (Click Any Figure to Zoom Full-Screen)</h2>
      <div class="fig-grid" id="fig-grid"></div>
    </div>
  </section>
</main>

<div id="lightbox" onclick="this.style.display='none'"><img id="lb-img" src="" alt="Enlarged figure"></div>

<footer>
  <strong>Tri-Axis DLBCL Transcriptomic Framework (LG7-RNA &times; Site-TME &times; LDH-RNA)</strong> &bull;
  All metrics derived directly from verified Phase 1–4 open-access outputs (N = 4,083 pure DLBCL).
  <strong>Disclaimer:</strong> Research-use-only decision-support prototype; not intended for standalone clinical diagnosis or treatment without prospective clinical validation.
</footer>

<script>
const DATA = {json.dumps(data_payload, ensure_ascii=False)};
const MODEL = {json.dumps(model_constants, ensure_ascii=False)};

const PRESETS = {{
  ezb_low:  {{ ipi: 1, clin_ldh: "normal", site: "Nodal", E_TME_TEX_Exhaust: -0.4, g_N1: -0.6, g_MYC_DZ: -0.9, g_MCD: -1.1, g_BN2: -0.3, g_A53: -0.4, g_EZB: 1.8, g_ST2: 0.4, M_LDH: -1.0, E_TME_FMAC_SPP1: -0.8, E_IP_Adaptation: -0.6, E_TME_LN_Protect: 1.1, E_ImmuneEscape_MHC: -0.4 }},
  occult:   {{ ipi: 1, clin_ldh: "normal", site: "Nodal", E_TME_TEX_Exhaust: 0.2,  g_N1: 0.2,  g_MYC_DZ: 0.8,  g_MCD: 0.4,  g_BN2: 0.2,  g_A53: 0.2,  g_EZB: -0.5, g_ST2: -0.3, M_LDH: 1.5, E_TME_FMAC_SPP1: 0.7,  E_IP_Adaptation: 0.1,  E_TME_LN_Protect: -0.6, E_ImmuneEscape_MHC: 0.3 }},
  bulk:     {{ ipi: 3, clin_ldh: "raised", site: "Nodal", E_TME_TEX_Exhaust: -0.2, g_N1: -0.4, g_MYC_DZ: -0.5, g_MCD: -0.5, g_BN2: 0.0,  g_A53: -0.3, g_EZB: 0.9, g_ST2: 0.6, M_LDH: -1.1, E_TME_FMAC_SPP1: -0.7, E_IP_Adaptation: -0.4, E_TME_LN_Protect: 0.9, E_ImmuneEscape_MHC: -0.2 }},
  conc_hi:  {{ ipi: 4, clin_ldh: "raised", site: "Nodal", E_TME_TEX_Exhaust: -0.3, g_N1: 1.1,  g_MYC_DZ: 1.6,  g_MCD: 0.9,  g_BN2: 0.4,  g_A53: 0.5,  g_EZB: -1.0, g_ST2: -0.9, M_LDH: 1.8, E_TME_FMAC_SPP1: 1.2,  E_IP_Adaptation: 0.4,  E_TME_LN_Protect: -1.1, E_ImmuneEscape_MHC: 0.2 }},
  ptl:      {{ ipi: 2, clin_ldh: "raised", site: "IP_Testis", E_TME_TEX_Exhaust: 1.4, g_N1: 0.1, g_MYC_DZ: 0.8, g_MCD: 1.6, g_BN2: -0.2, g_A53: 0.2, g_EZB: -1.7, g_ST2: -0.8, M_LDH: 0.4, E_TME_FMAC_SPP1: 0.6, E_IP_Adaptation: 0.9, E_TME_LN_Protect: -1.2, E_ImmuneEscape_MHC: -0.5 }},
  pcnsl:    {{ ipi: 3, clin_ldh: "raised", site: "IP_CNS", E_TME_TEX_Exhaust: -0.4, g_N1: 0.2, g_MYC_DZ: 1.1, g_MCD: 1.2, g_BN2: -0.2, g_A53: 0.3, g_EZB: -1.4, g_ST2: -0.8, M_LDH: 0.3, E_TME_FMAC_SPP1: 0.5, E_IP_Adaptation: 1.1, E_TME_LN_Protect: -1.3, E_ImmuneEscape_MHC: 0.4 }}
}};

const SLIDER_KEYS = ["g_MYC_DZ", "g_N1", "g_MCD", "g_BN2", "g_A53", "g_EZB", "g_ST2", "M_LDH", "E_TME_FMAC_SPP1", "E_IP_Adaptation", "E_TME_LN_Protect", "E_TME_TEX_Exhaust", "E_ImmuneEscape_MHC"];

function openTab(id, btn) {{
  document.querySelectorAll('.tab-panel').forEach(p => p.classList.remove('active'));
  document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
  document.getElementById('tab-' + id).classList.add('active');
  btn.classList.add('active');
}}

function applyPreset(key) {{
  const p = PRESETS[key];
  document.getElementById('in-ipi').value = p.ipi;
  document.getElementById('in-clin-ldh').value = p.clin_ldh;
  document.getElementById('in-site').value = p.site;
  SLIDER_KEYS.forEach(k => {{ document.getElementById('in-' + k).value = p[k]; }});
  recalc();
}}

function recalc() {{
  const ipi = parseFloat(document.getElementById('in-ipi').value);
  const clinLdh = document.getElementById('in-clin-ldh').value;
  const site = document.getElementById('in-site').value;
  document.getElementById('v-ipi').textContent = ipi.toFixed(0);

  const vals = {{}};
  SLIDER_KEYS.forEach(k => {{
    const v = parseFloat(document.getElementById('in-' + k).value);
    vals[k] = v;
    document.getElementById('v-' + k).textContent = (v >= 0 ? "+" : "") + v.toFixed(2);
  }});
  const tex = vals["E_TME_TEX_Exhaust"];
  // Exact 10 second-order interaction terms from locked Hierarchical Ridge Cox model
  vals["g_EZB_x_E_TME_LN_Protect"]      = vals["g_EZB"] * vals["E_TME_LN_Protect"];
  vals["E_TME_FMAC_SPP1_x_M_LDH"]       = vals["E_TME_FMAC_SPP1"] * vals["M_LDH"];
  vals["g_MYC_DZ_x_M_LDH"]              = vals["g_MYC_DZ"] * vals["M_LDH"];
  vals["E_TME_LN_Protect_x_M_LDH"]      = vals["E_TME_LN_Protect"] * vals["M_LDH"];
  vals["g_A53_x_M_LDH"]                 = vals["g_A53"] * vals["M_LDH"];
  vals["E_TME_TEX_Exhaust_x_M_LDH"]     = vals["E_TME_TEX_Exhaust"] * vals["M_LDH"];
  vals["g_MCD_x_E_TME_FMAC_SPP1"]       = vals["g_MCD"] * vals["E_TME_FMAC_SPP1"];
  vals["g_MCD_x_E_IP_Adaptation"]       = vals["g_MCD"] * vals["E_IP_Adaptation"];
  vals["g_MCD_x_M_LDH"]                 = vals["g_MCD"] * vals["M_LDH"];
  vals["g_MYC_DZ_x_E_ImmuneEscape_MHC"] = vals["g_MYC_DZ"] * vals["E_ImmuneEscape_MHC"];

  let raw_lp = 0;
  const contribs = [];
  for (const [k, b] of Object.entries(MODEL.coefs)) {{
    const c = b * vals[k];
    raw_lp += c;
    contribs.push({{ name: k.replace("_x_", " × "), val: c }});
  }}
  const zScore = (raw_lp - MODEL.mu_score) / MODEL.sd_score;

  // Risk group using exact frozen training OOF cutoffs
  let riskGrp = "Intermediate Risk", cls = "int";
  if (zScore < MODEL.cut_low) {{ riskGrp = "Low Risk"; cls = "low"; }}
  else if (zScore >= MODEL.cut_high) {{ riskGrp = "High Risk"; cls = "high"; }}

  // 2x2 Clinical LDH x LDH-RNA Discordant Class
  let discLbl = "";
  if (clinLdh === "normal" && vals.M_LDH < 0) discLbl = "Concordant Low (5y OS ~81.3%)";
  else if (clinLdh === "normal" && vals.M_LDH >= 0) discLbl = "Occult Metabolic-High (Hidden Risk Alert!)";
  else if (clinLdh === "raised" && vals.M_LDH < 0) discLbl = "Bulk-Driven High (Intact LN Niche, 5y OS ~68.5%)";
  else discLbl = "Concordant High (Acidified/FMAC, 5y OS ~53.3%)";

  const banner = document.getElementById('score-banner');
  banner.className = "score-banner " + cls;
  document.getElementById('out-score').textContent = (zScore >= 0 ? "+" : "") + zScore.toFixed(2);
  document.getElementById('out-risk-grp').textContent = riskGrp;
  document.getElementById('out-disc-lbl').textContent = discLbl;

  // Individualized survival probabilities (M4 vs IPI-only baseline)
  const hrM4 = Math.exp(MODEL.m4_ipi_coef * ipi + MODEL.m4_tri_coef * zScore);
  const hrM0 = Math.exp(MODEL.m4_ipi_coef * ipi);
  const survM4 = MODEL.H0_grid.map(pt => ({{ t: pt.t, s: Math.exp(-pt.h * hrM4) * 100 }}));
  const survM0 = MODEL.H0_grid.map(pt => ({{ t: pt.t, s: Math.exp(-pt.h * hrM0) * 100 }}));

  document.getElementById('out-os1').textContent = survM4[1].s.toFixed(1) + "%";
  document.getElementById('out-os3').textContent = survM4[3].s.toFixed(1) + "%";
  document.getElementById('out-os5').textContent = survM4[4].s.toFixed(1) + "%";

  drawSurvSVG(survM4, survM0, cls);
  drawWaterfallSVG(contribs);
  renderHints(zScore, riskGrp, clinLdh, site, tex, vals);
}}

function drawSurvSVG(sM4, sM0, cls) {{
  const svg = document.getElementById('svg-surv');
  const W = 540, H = 215, padL = 48, padR = 20, padT = 18, padB = 34;
  const x = t => padL + (t / 5) * (W - padL - padR);
  const y = s => padT + ((100 - s) / 100) * (H - padT - padB);
  const pathOf = arr => arr.map((p, i) => (i === 0 ? "M" : "L") + x(p.t).toFixed(1) + "," + y(p.s).toFixed(1)).join(" ");
  const col = cls === "high" ? "#C0392B" : (cls === "low" ? "#2563EB" : "#D97706");

  let grid = "";
  [0, 25, 50, 75, 100].forEach(v => {{
    grid += `<line x1="${{padL}}" y1="${{y(v)}}" x2="${{W-padR}}" y2="${{y(v)}}" stroke="#E2E8F0" stroke-dasharray="3,3"/>`;
    grid += `<text x="${{padL-6}}" y="${{y(v)+4}}" text-anchor="end" font-size="10.5" fill="#64748B">${{v}}%</text>`;
  }});
  [0, 1, 2, 3, 4, 5].forEach(t => {{
    grid += `<text x="${{x(t)}}" y="${{H-12}}" text-anchor="middle" font-size="10.5" fill="#64748B">Yr ${{t}}</text>`;
  }});
  const dots = sM4.slice(1).map(p => `<circle cx="${{x(p.t)}}" cy="${{y(p.s)}}" r="3.8" fill="${{col}}"/><text x="${{x(p.t)}}" y="${{y(p.s)-8}}" text-anchor="middle" font-size="10" font-weight="700" fill="${{col}}">${{p.s.toFixed(0)}}%</text>`).join("");
  svg.innerHTML = grid +
    `<path d="${{pathOf(sM0)}}" fill="none" stroke="#94A3B8" stroke-width="2" stroke-dasharray="5,4"/>` +
    `<path d="${{pathOf(sM4)}}" fill="none" stroke="${{col}}" stroke-width="3"/>` + dots +
    `<rect x="${{padL+10}}" y="${{H-62}}" width="12" height="3" fill="${{col}}"/><text x="${{padL+26}}" y="${{H-57}}" font-size="10.5" font-weight="700" fill="${{col}}">M4: IPI + TriAxisScore</text>` +
    `<line x1="${{padL+10}}" y1="${{H-44}}" x2="${{padL+22}}" y2="${{H-44}}" stroke="#94A3B8" stroke-width="2" stroke-dasharray="4,3"/><text x="${{padL+26}}" y="${{H-40}}" font-size="10.5" fill="#64748B">M0: IPI-Only Baseline</text>`;
}}

function drawWaterfallSVG(contribs) {{
  const svg = document.getElementById('svg-wf');
  contribs.sort((a, b) => Math.abs(b.val) - Math.abs(a.val));
  const topC = contribs.slice(0, 10);
  const W = 540, H = 235, padL = 165, padR = 54, padT = 12, rowH = 21;
  const maxAbs = Math.max(0.20, ...topC.map(c => Math.abs(c.val)));
  const zeroX = padL + (W - padL - padR) / 2;
  const scale = ((W - padL - padR) / 2) / maxAbs;

  let out = `<line x1="${{zeroX}}" y1="${{padT}}" x2="${{zeroX}}" y2="${{H-10}}" stroke="#64748B" stroke-width="1"/>`;
  topC.forEach((c, i) => {{
    const yy = padT + i * rowH;
    const bw = Math.abs(c.val) * scale;
    const bx = c.val >= 0 ? zeroX : zeroX - bw;
    const col = c.val >= 0 ? "#C0392B" : "#2563EB";
    const lblX = c.val >= 0 ? bx + bw + 5 : bx - 5;
    const anc = c.val >= 0 ? "start" : "end";
    out += `<text x="${{padL-8}}" y="${{yy+13}}" text-anchor="end" font-size="10.5" font-weight="600" fill="#1E293B">${{c.name}}</text>`;
    out += `<rect x="${{bx.toFixed(1)}}" y="${{yy+3}}" width="${{Math.max(1.5, bw).toFixed(1)}}" height="13" rx="2.5" fill="${{col}}" opacity="0.88"/>`;
    out += `<text x="${{lblX.toFixed(1)}}" y="${{yy+13}}" text-anchor="${{anc}}" font-size="10" font-weight="700" fill="${{col}}">${{(c.val>=0?"+":"") + c.val.toFixed(3)}}</text>`;
  }});
  svg.innerHTML = out;
}}

function renderHints(zScore, riskGrp, clinLdh, site, tex, vals) {{
  const box = document.getElementById('out-hints');
  const msgs = [];
  if (site === "IP_CNS") {{
    msgs.push(`<div class="alert-box warn"><strong>Immune-Privileged CNS Notice:</strong> R-CHOP survival probabilities do not directly apply to HD-MTX–treated PCNSL. In external <code>GSE34771</code>, 28/30 (93.3%) of PCNSL cases score above the nodal High-Risk cutoff (Wilcoxon p = 2.4&times;10<sup>-8</sup>); ensure CNS-penetrant therapy and PEF-cleaned RNA profiling.</div>`);
  }}
  if (clinLdh === "normal" && vals.M_LDH >= 0.4) {{
    msgs.push(`<div class="alert-box info"><strong>Occult Metabolic-High Alert:</strong> Despite normal peripheral serum LDH, tumor-intrinsic <code>LDH-RNA</code> is elevated (HR = 1.42 vs. Concordant Low, p = 0.066), reflecting early glycolytic/<code>FMAC</code> microenvironment conversion.</div>`);
  }} else if (clinLdh === "raised" && vals.M_LDH <= -0.4) {{
    msgs.push(`<div class="alert-box good"><strong>Bulk-Driven High-LDH Phenotype:</strong> Despite elevated serum LDH, low <code>LDH-RNA</code> indicates preserved lymph node architectural TME (5-year OS 68.5% vs. 53.3% in Concordant High; HR = 1.59, p = 0.00038).</div>`);
  }}
  if (riskGrp === "High Risk" || vals.g_MCD >= 0.8 || vals.M_LDH >= 0.8) {{
    msgs.push(`<div class="alert-box warn"><strong>Exploratory Target Vulnerabilities (4,083-Sample Atlas):</strong> High Tri-Axis risk strongly enriches for <strong>BTK/BCR-NF-&kappa;B</strong> (&rho; = +0.312, p = 6.2&times;10<sup>-93</sup>; BTKi / Pola-R-CHP rationale) and <strong>HK2/MCT1 lactate transport</strong> (&rho; = +0.113), while exhibiting depleted <strong>MHC-II &amp; T-cell bispecific substrate</strong> (&rho; = -0.315 / -0.264).</div>`);
  }} else {{
    msgs.push(`<div class="alert-box good"><strong>Favorable Microenvironment Profile:</strong> Preserved MHC-II/LN stroma and lower metabolic acidification favor standard immunochemotherapy efficacy; EZB-enriched profiles align with epigenetic (EZH2) target retention.</div>`);
  }}
  if (tex >= 0.5) {{
    msgs.push(`<div class="alert-box info"><strong>Exploratory GOYA RCT Signal (Hypothesis-Generating):</strong> Elevated <code>E_TME_TEX_Exhaust</code> showed a nominal OS interaction favoring glycoengineered type-II anti-CD20 <strong>obinutuzumab (GA101)</strong> over rituximab (nominal p<sub>int</sub> = 0.025; within-OS BH-FDR = 0.20; all-16 BH-FDR = 0.40; High-TEX OS HR = 0.58, p = 0.15). Requires prospective validation.</div>`);
  }}
  box.innerHTML = msgs.join("");
}}

function makeTable(rows, cols, numCols = []) {{
  const th = cols.map(c => `<th class="${{numCols.includes(c.k)?'num':''}}">${{c.l}}</th>`).join("");
  const trs = rows.map(r => "<tr>" + cols.map(c => `<td class="${{numCols.includes(c.k)?'num':''}}">${{r[c.k] ?? "—"}}</td>`).join("") + "</tr>").join("");
  return `<table><thead><tr>${{th}}</tr></thead><tbody>${{trs}}</tbody></table>`;
}}

function initStaticTables() {{
  // 2x2 Quadrants
  const qMeta = [
    {{ cls:"q1", title:"1. Concordant Low", sub:"Normal Serum LDH + Low LDH-RNA" }},
    {{ cls:"q2", title:"2. Occult Metabolic-High", sub:"Normal Serum LDH + High LDH-RNA (HR=1.42, p=0.066)" }},
    {{ cls:"q3", title:"3. Bulk-Driven High", sub:"Raised Serum LDH + Low LDH-RNA (Intact LN Niche)" }},
    {{ cls:"q4", title:"4. Concordant High", sub:"Raised Serum LDH + High LDH-RNA (HR=1.59 vs Bulk, p=3.8e-4)" }}
  ];
  document.getElementById('quad-container').innerHTML = DATA.axis3_2x2.map((r, i) => `
    <div class="quad ${{qMeta[i].cls}}">
      <div style="font-weight:800;font-size:14.5px;color:var(--navy);">${{qMeta[i].title}}</div>
      <div style="font-size:12px;color:var(--muted);margin-bottom:10px;">${{qMeta[i].sub}}</div>
      <div style="display:grid;grid-template-columns:repeat(3,1fr);gap:8px;font-size:12px;">
        <div><strong style="font-size:18px;color:var(--navy);">${{r.OS_5yr_pct}}%</strong><br><span style="color:var(--muted);">5-Yr OS (n=${{r.n}})</span></div>
        <div><strong style="font-size:16px;">${{r.pct_LN}}% / ${{r.pct_FMAC}}%</strong><br><span style="color:var(--muted);">LN / FMAC TME</span></div>
        <div><strong style="font-size:16px;">${{r.mean_IPI}}</strong><br><span style="color:var(--muted);">Mean IPI (St3/4: ${{r.pct_Stage34}}%)</span></div>
      </div>
    </div>`).join("");

  // Axis 1 combined table
  const a1Html = "<h3>4-Core Multinomial LG7-RNA</h3>" + makeTable(DATA.axis1_core, [
    {{k:"eval_set",l:"Evaluation Set"}},{{k:"n",l:"N"}},{{k:"AUC_MCD",l:"MCD"}},{{k:"AUC_BN2",l:"BN2"}},{{k:"AUC_EZB",l:"EZB"}},{{k:"AUC_ST2",l:"ST2"}},{{k:"Macro_AUC",l:"Macro"}}
  ], ["n","AUC_MCD","AUC_BN2","AUC_EZB","AUC_ST2","Macro_AUC"]) +
  "<h3>3 Orthogonal Axes (MYC/DZ, N1, A53)</h3>" + makeTable(DATA.axis1_orth, [
    {{k:"axis",l:"Axis"}},{{k:"eval_set",l:"Validation Cohort"}},{{k:"n_pos",l:"Pos"}},{{k:"AUROC",l:"AUROC"}},{{k:"CI_lo",l:"95% Lo"}},{{k:"CI_hi",l:"95% Hi"}}
  ], ["n_pos","AUROC","CI_lo","CI_hi"]);
  document.getElementById('tbl-axis1').innerHTML = a1Html;

  // Drift & Variance Partitioning
  document.getElementById('tbl-drift').innerHTML = makeTable(DATA.axis2_drift, [
    {{k:"site_domain",l:"Site"}},{{k:"n",l:"N"}},{{k:"LG7_FlipRate_pct",l:"LG7 Flip %"}},{{k:"LG7_mean_L1_drift",l:"LG7 L1"}},{{k:"LymphoMAP_FlipRate_pct",l:"LM Flip %"}},{{k:"COO_FlipRate_pct",l:"COO Flip %"}}
  ], ["n","LG7_FlipRate_pct","LG7_mean_L1_drift","LymphoMAP_FlipRate_pct","COO_FlipRate_pct"]);

  document.getElementById('tbl-vp').innerHTML = makeTable(DATA.axis2_vp.slice(0, 10), [
    {{k:"phenotype",l:"Program"}},{{k:"R2_Genotype_unique",l:"G-Uniq%"}},{{k:"R2_Site_unique",l:"Site-Uniq%"}},{{k:"R2_Shared_G_S",l:"Shared%"}},{{k:"FDR_Site_given_G",l:"Site FDR"}}
  ], ["R2_Genotype_unique","R2_Site_unique","R2_Shared_G_S","FDR_Site_given_G"]);

  // Validation & M0-M4 Benchmarks
  document.getElementById('tbl-val6').innerHTML = makeTable(DATA.val_6coh, [
    {{k:"Cohort",l:"Cohort"}},{{k:"Endpoint",l:"EP"}},{{k:"N",l:"N"}},{{k:"HR_per_SD",l:"HR/SD"}},{{k:"Cox_p",l:"Cox p"}},{{k:"C_index",l:"C-idx"}},{{k:"AUC_5yr",l:"5y AUC"}}
  ], ["N","HR_per_SD","Cox_p","C_index","AUC_5yr"]);

  document.getElementById('tbl-m04').innerHTML = makeTable(DATA.bench_m04.filter(r => ["Ext_4_RCHOP_IPI","All_6_RCHOP_IPI","Ext_GSE10846_NCCN_IPI_0to8"].includes(r.Benchmark)), [
    {{k:"Benchmark",l:"Benchmark"}},{{k:"Model",l:"Model"}},{{k:"C_index",l:"C-idx"}},{{k:"Delta_C_vs_M0",l:"&Delta;C"}},{{k:"AUC_5yr",l:"5y AUC"}},{{k:"IBS",l:"IBS"}}
  ], ["C_index","Delta_C_vs_M0","AUC_5yr","IBS"]);

  document.getElementById('tbl-inc').innerHTML = makeTable(DATA.bench_inc, [
    {{k:"Benchmark",l:"Benchmark"}},{{k:"LRT_p_M4_vs_M0",l:"LRT vs M0"}},{{k:"LRT_p_M4_vs_M2_LGsigProxy",l:"LRT vs Proxy"}},{{k:"cNRI_vs_M0",l:"cNRI"}},{{k:"IDI_vs_M0",l:"IDI"}}
  ], ["LRT_p_M4_vs_M0","LRT_p_M4_vs_M2_LGsigProxy","cNRI_vs_M0","IDI_vs_M0"]);

  document.getElementById('tbl-targets').innerHTML = makeTable(DATA.targets, [
    {{k:"Target_Pathway",l:"Target Pathway"}},{{k:"Mean_LowRisk",l:"Low"}},{{k:"Mean_HighRisk",l:"High"}},{{k:"Spearman_rho_TriAxis",l:"&rho;"}},{{k:"p_value",l:"p-value"}}
  ], ["Mean_LowRisk","Mean_HighRisk","Spearman_rho_TriAxis","p_value"]);

  document.getElementById('tbl-goya').innerHTML = makeTable(DATA.goya_int.slice(0, 8), [
    {{k:"Endpoint",l:"EP"}},{{k:"Marker",l:"Marker"}},{{k:"HR_GA101_in_High",l:"HR (Hi)"}},{{k:"HR_GA101_in_Low",l:"HR (Lo)"}},{{k:"p_interaction",l:"p_int"}},{{k:"FDR_within_Endpoint",l:"FDR"}}
  ], ["HR_GA101_in_High","HR_GA101_in_Low","p_interaction","FDR_within_Endpoint"]);

  renderArenaTable();
  renderCohortTable();

  // Figures Gallery
  const figs = [
    {{ src: "../results/phase2/Fig1_SingleCell_PEF_and_SitePrograms.png", title: "Figure 1. Single-Cell Dissection & PEF Niche Programs", desc: "PCNSL brain UMAP (33,539 cells), 3-site Harmony malignant B integration (64,467 post-QC cells), and PEF-cleaned intrinsic programs." }},
    {{ src: "../results/phase2/Fig2B_ParenchymaContamination_and_LymphoMAP.png", title: "Figure S1. Site Parenchyma Contamination & LymphoMAP", desc: "18% brain & 12% GI contamination in Top-50 naive site DEGs; 4,083-sample LymphoMAP landscape across anatomic sites and serum LDH." }},
    {{ src: "../results/phase3/Fig2_Axis1_LG7_RNA_Validation.png", title: "Figure 2. Axis 1 (LG7-RNA) Validation & TCGA Genomics", desc: "0.948 held-out Macro-AUROC, 0.982 external GSE117556 MHG AUROC, TCGA FGA (rho=0.44) & TP53 (AUROC=0.84), and spontaneous IP MCD recovery." }},
    {{ src: "../results/phase3/Fig3_Axis2_Site_Disentanglement_and_RegionalLN.png", title: "Figure 3. Axis 2 Site Disentanglement, Within-MCD & Regional LN", desc: "Partial variance partitioning (6 site-unique FDR<0.05 programs), Within-MCD organ rewiring (Testis -> 55% TEX, 9% LN), and TCGA-DLBC regional LN B=5,000 permutation test." }},
    {{ src: "../results/phase3/Fig4_Axis3_LDH_RNA_and_2x2_Discordant.png", title: "Figure 4. Axis 3 (LDH-RNA) & 2×2 Clinical Discordance Survival", desc: "Burden-adjusted HK2/PLIN2/IL7R signature, GSE10846 continuous dose-response, 4-cohort validation, and N=1,061 2×2 KM curves with risk table (68.5% vs 53.3% 5y OS)." }},
    {{ src: "../results/phase3/Fig5_BiopsyDrift_and_TriAxis_Coupling.png", title: "Figure 5. Biopsy-Site Drift Audit & 13D Tri-Axis Matrix", desc: "24.3% GI flip rate without G_PEF filtering, 13×13 non-redundancy heatmap (N=4,083), platform-anchored site profiles, and M_LDH across LymphGen 7." }},
    {{ src: "../results/phase4/Fig6_TriAxis_Cox_Model_and_6Cohort_Validation.png", title: "Figure 6. Hierarchical Ridge TriAxisScore & Zero-Refit Validation", desc: "Penalized Ridge Tri-Axis effects (1,000 bootstraps), zero-test-peeking platform-anchored validation across 5 external R-CHOP cohorts (N=1,105, C=0.651, HR=1.77) + PCNSL (93.3% High Risk)." }},
    {{ src: "../results/phase4/Fig7_Incremental_Benchmark_DCA_GOYA_Translation.png", title: "Figure 7. Zero-Refit Clinical Benchmarks, DCA, Calibration & Targets", desc: "Zero-refit M0–M4 C-index progression (0.708 IPI / 0.776 NCCN-IPI), 3-year DCA & calibration (CITL slope 1.13, Brier 0.139), ENI strata, exploratory GOYA RCT, and 4,083-sample target landscape." }},
    {{ src: "../results/phase4/Fig8_Comprehensive_Model_Comparison_IPI_COO_LymphGen.png", title: "Figure 8. Strictly-External & Nested-CV Head-to-Head Leaderboard", desc: "Zero-overlap external IPI-family arenas (N=971 & N=230, NCCN-IPI+TriAxis C=0.767) and strict nested-CV Ridge DNA-LymphGen-7 benchmark (N=555, C=0.719)." }}
  ];
  document.getElementById('fig-grid').innerHTML = figs.map(f => `
    <div class="fig-card" onclick="openLightbox('${{f.src}}')">
      <img src="${{f.src}}" alt="${{f.title}}" loading="lazy">
      <div class="fc-body"><div class="fc-title">${{f.title}}</div><div class="fc-desc">${{f.desc}}</div></div>
    </div>`).join("");
}}

function renderArenaTable() {{
  const ar = document.getElementById('arena-select').value;
  const rows = DATA.all_comp.filter(r => r.Arena === ar).sort((a, b) => parseFloat(b.C_index_OOF) - parseFloat(a.C_index_OOF));
  document.getElementById('tbl-arena').innerHTML = makeTable(rows, [
    {{k:"Model",l:"Prognostic Model"}},{{k:"Category",l:"Group"}},{{k:"N",l:"N"}},{{k:"df_model",l:"df"}},
    {{k:"C_index_OOF",l:"OOF C-idx"}},{{k:"AUC_1yr",l:"1y AUC"}},{{k:"AUC_3yr",l:"3y AUC"}},{{k:"AUC_5yr",l:"5y AUC"}},
    {{k:"Brier_5yr",l:"5y Brier"}},{{k:"AIC",l:"AIC"}},{{k:"LRT_p_Adding_TriAxis",l:"LRT (+TriAxis)"}}
  ], ["N","df_model","C_index_OOF","AUC_1yr","AUC_3yr","AUC_5yr","Brier_5yr","AIC","LRT_p_Adding_TriAxis"]);
}}

function renderCohortTable() {{
  const q = (document.getElementById('coh-search').value || "").toLowerCase();
  const rows = DATA.cohorts.filter(r => (r.cohort + " " + r.Modality + " " + r.Platform).toLowerCase().includes(q));
  document.getElementById('tbl-cohorts').innerHTML = makeTable(rows, [
    {{k:"cohort",l:"Cohort"}},{{k:"Modality",l:"Modality"}},{{k:"Platform",l:"Platform"}},{{k:"N_pure_DLBCL",l:"Pure DLBCL"}},
    {{k:"N_RCHOP",l:"R-CHOP"}},{{k:"N_OS",l:"OS N"}},{{k:"Events_OS",l:"Deaths"}},{{k:"Med_FU_yr",l:"Med FU (yr)"}},
    {{k:"With_LG7",l:"LG7"}},{{k:"With_Site",l:"Site"}},{{k:"With_LDH",l:"LDH"}},{{k:"With_IPI",l:"IPI"}}
  ], ["N_pure_DLBCL","N_RCHOP","N_OS","Events_OS","Med_FU_yr","With_LG7","With_Site","With_LDH","With_IPI"]);
}}

function openLightbox(src) {{
  document.getElementById('lb-img').src = src;
  document.getElementById('lightbox').style.display = 'flex';
}}

initStaticTables();
recalc();
</script>
</body>
</html>
"""

OUT_HTML.parent.mkdir(parents=True, exist_ok=True)
OUT_HTML.write_text(html, encoding="utf-8")
print(f"[DONE] Saved self-contained interactive HTML clinical report -> {OUT_HTML} ({OUT_HTML.stat().st_size / 1024:.1f} KB)")
