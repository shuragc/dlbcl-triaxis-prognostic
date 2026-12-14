#!/usr/bin/env Rscript
# ==============================================================================
# Phase 5B: Build Publication-Ready Multi-Sheet Supplementary Tables S1-S12
#           Excel Workbook (manuscript/Supplementary_Tables_S1_to_S12.xlsx)
# ==============================================================================
suppressPackageStartupMessages({
  library(openxlsx)
  library(data.table)
})

dir.create("manuscript", recursive = TRUE, showWarnings = FALSE)
wb <- createWorkbook()
modifyBaseFont(wb, fontSize = 10, fontName = "Calibri")

# Styles
st_title <- createStyle(fontSize = 12, fontColour = "#FFFFFF", fgFill = "#1F4E79",
                        textDecoration = "bold", halign = "left", valign = "center")
st_sub   <- createStyle(fontSize = 10.5, fontColour = "#1F4E79", fgFill = "#D9E1F2",
                        textDecoration = "bold", halign = "left", valign = "center", border = "Bottom")
st_hdr   <- createStyle(fontSize = 10, fontColour = "#FFFFFF", fgFill = "#2C3E50",
                        textDecoration = "bold", halign = "center", valign = "center",
                        border = "TopBottomLeftRight", wrapText = TRUE)
st_cell  <- createStyle(fontSize = 9.5, valign = "center", border = "Bottom", borderColour = "#E0E0E0")
st_zebra <- createStyle(fontSize = 9.5, fgFill = "#F7F9FC", valign = "center", border = "Bottom", borderColour = "#E0E0E0")

# Helper to add a formatted sheet with 1 or more stacked titled tables
add_styled_sheet <- function(wb, sheet_name, sheet_title, table_list) {
  addWorksheet(wb, sheet_name, gridLines = TRUE)
  # Title banner
  max_c <- max(sapply(table_list, function(x) ncol(x$df)), 6)
  writeData(wb, sheet_name, x = sheet_title, startCol = 1, startRow = 1)
  mergeCells(wb, sheet_name, cols = 1:max_c, rows = 1)
  addStyle(wb, sheet_name, st_title, rows = 1, cols = 1:max_c, gridExpand = TRUE)
  setRowHeights(wb, sheet_name, rows = 1, heights = 24)

  cur_row <- 3
  for (tb in table_list) {
    df <- as.data.frame(tb$df)
    nc <- ncol(df); nr <- nrow(df)
    # Section subheader
    writeData(wb, sheet_name, x = tb$subtitle, startCol = 1, startRow = cur_row)
    mergeCells(wb, sheet_name, cols = 1:max(nc, 4), rows = cur_row)
    addStyle(wb, sheet_name, st_sub, rows = cur_row, cols = 1:max(nc, 4), gridExpand = TRUE)
    setRowHeights(wb, sheet_name, rows = cur_row, heights = 20)
    cur_row <- cur_row + 1

    # Table header + body
    writeData(wb, sheet_name, x = df, startCol = 1, startRow = cur_row, headerStyle = st_hdr)
    setRowHeights(wb, sheet_name, rows = cur_row, heights = 22)
    if (nr > 0) {
      odd_r  <- cur_row + seq(1, nr, by = 2)
      even_r <- if (nr >= 2) cur_row + seq(2, nr, by = 2) else integer(0)
      addStyle(wb, sheet_name, st_cell, rows = odd_r, cols = 1:nc, gridExpand = TRUE, stack = TRUE)
      if (length(even_r) > 0) addStyle(wb, sheet_name, st_zebra, rows = even_r, cols = 1:nc, gridExpand = TRUE, stack = TRUE)
    }
    cur_row <- cur_row + nr + 2
  }
  setColWidths(wb, sheet_name, cols = 1:max_c, widths = "auto")
  # Cap excessively wide columns cleanly
  freezePane(wb, sheet_name, firstActiveRow = 5)
}

# Load all verified tables
t1_coh   <- fread("results/phase4/Table1_cohort_summary_exact.csv")
t1_qc    <- fread("data_processed/expression_clean/expression_qc_summary.csv")
t1_join  <- merge(t1_coh, t1_qc[, .(cohort, HGNC_Genes = n_genes, Expr_p01 = p01, Expr_Median = median, Expr_p99 = p99, NA_pct = na_pct)], by = "cohort", sort = FALSE)

t2_pef   <- fread("data_processed/singlecell/PEF_exclusion_genes.csv")
t2_leak  <- fread("results/phase2/PEF_anti_leakage_audit_table.csv")[order(-lm_nodal_med_logTPM)][1:35]

t3_cont  <- fread("results/phase2/biopsy_site_parenchyma_contamination_audit.csv")
t3_scw   <- fread("results/phase2/scRNA_malignantB_site_wilcox_tests.csv")
t3_gly   <- fread("results/phase2/scRNA_glycolysis_tme_coupling.csv")
t3_lm_s  <- fread("results/phase2/summary_tme_lymphomap_by_site.csv")
t3_lm_l  <- fread("results/phase2/summary_tme_lymphomap_by_LDH.csv")

t4_core  <- fread("results/phase3/axis1_lg7_4core_validation.csv")
t4_orth  <- fread("results/phase3/axis1_lg7_3orthogonal_validation.csv")
t4_oth   <- fread("results/phase3/axis1_dna_other_reclassification_audit.csv")
t4_site  <- fread("results/phase3/axis1_lg7_rna_by_site_sanity.csv")
t4_tcga  <- fread("data_processed/triaxis/tcga_genomic_validation.csv")[, .(sample_id, lymphgen_7, site_domain, ln_region_group, FGA, ploidy, mut_TP53, del_TP53, TP53_biallelic_or_alt, g_A53, g_MCD, g_EZB, g_MYC_DZ, LG7_RNA_call)]

t5_vp    <- fread("results/phase3/axis2_variance_partitioning_genotype_vs_site.csv")

t6_mcd   <- fread("results/phase3/axis2_within_mcd_plasticity.csv")
t6_lm    <- fread("results/phase3/axis2_within_mcd_lymphomap.csv")

t7_lnp   <- fread("results/phase3/axis2_regional_ln_permutation_B5000.csv")
t7_ln5   <- fread("results/phase3/axis2_regional_ln_5regions_summary.csv")

t8_drift <- fread("results/phase3/axis2_biopsy_site_drift_audit.csv")
t8_cor   <- fread("results/phase3/triaxis_13x13_spearman_correlation.csv")
t8_prof  <- fread("results/phase3/triaxis_site_domain_zscore_profile.csv")

t9_deg   <- fread("results/phase3/axis3_ldh_burden_adjusted_deg_meta.csv")[concordant_cross == TRUE & p_meta < 0.01][order(p_meta)]
t9_mod   <- fread("results/phase3/axis3_ldh_rna_model_genes.csv")[1:150]

t10_val  <- fread("results/phase3/axis3_ldh_rna_external_validation.csv")
t10_ind  <- fread("results/phase3/axis3_ldh_rna_survival_independence.csv")
t10_2x2  <- fread("results/phase3/axis3_2x2_discordant_biology_and_5yrOS.csv")

t11_lock <- fread("results/phase4/triaxis_cox_locked_coefficients.csv")
t11_boot <- fread("results/phase4/triaxis_cox_bootstrap_stability.csv")
t11_val6 <- fread("results/phase4/triaxis_6cohort_validation_metrics.csv")
t11_eni  <- fread("results/phase4/triaxis_eni_stratified_robustness.csv")

t12_m04  <- fread("results/phase4/benchmark_M0_to_M4_metrics.csv")
t12_inc  <- fread("results/phase4/benchmark_M4_incremental_LRT_cNRI_IDI.csv")
t12_cal  <- fread("results/phase4/external_3yr_calibration_M4.csv")
t12_goya <- fread("results/phase4/goya_treatment_interaction_GA101_vs_R.csv")
t12_targ <- fread("results/phase4/triaxis_therapeutic_target_vulnerabilities.csv")
t13_comp <- fread("results/phase4/comprehensive_mainstream_model_comparison.csv")

# Sheet 0: README Index
idx_dt <- data.table(
  Table = paste0("Table S", 1:13),
  Sheet_Name = c(
    "Table_S1_Cohorts_QC", "Table_S2_PEF_202Genes", "Table_S3_SiteContam_scRNA",
    "Table_S4_Axis1_LG7_Val", "Table_S5_Axis2_VarPart", "Table_S6_Within_MCD",
    "Table_S7_Regional_LN", "Table_S8_Drift_TriCor", "Table_S9_Axis3_LDH_DEG",
    "Table_S10_Axis3_LDH_2x2", "Table_S11_Cox_6CohortVal", "Table_S12_Bench_GOYA_Targ",
    "Table_S13_AllModel_Bench"
  ),
  Title = c(
    "15 Harmonized Open-Access Pure DLBCL Cohorts (N=4,083) Clinical & Expression QC Summary",
    "Purified 202-Gene Multi-Compartment Parenchymal Exclusion Filter (G_PEF) & Anti-Leakage Audit",
    "Bulk Site-DEG Parenchyma Contamination Audit (11 Contrasts), Single-Cell Niche Tests & LymphoMAP",
    "Axis 1 (LG7-RNA): 4-Core & 3-Orthogonal Validation, DNA-Other Reclassification & TCGA MAF/ASCAT CNV",
    "Axis 2 (Site-TME): Two-Way Genotype x Site Partial Variance Partitioning (Multi-Site Pool N=224)",
    "Axis 2 (Within-MCD): Same-Genotype Cross-Organ Plasticity & LymphoMAP Rewiring",
    "Axis 2 (Regional LN): TCGA-DLBC Superficial vs Deep LN Permutation Test (B=5,000) & 5-Region Summary",
    "Biopsy-Site Classifier Drift Audit (Raw vs PEF), 13x13 Tri-Axis Correlation & Site Z-Score Profiles",
    "Axis 3 (LDH-RNA): Burden- & Genotype-Adjusted Concordant LDH Meta-DEGs & Top Model Weights",
    "Axis 3 (LDH-RNA): 4-Cohort Zero-Leakage Validation, Survival Independence & 2x2 Discordant Subtypes",
    "TriAxisScore Stratified Cox Coefficients, 1,000-Bootstrap Stability, 6-Cohort Validation & ENI Strata",
    "M0-M4 Zero-Refit Clinical Benchmarks (IPI/NCCN-IPI/LGsig-like Proxy), External Calibration, Exploratory GOYA & Targets",
    "Fair Head-to-Head Comparison Across 6 Strictly External & Nested-CV Arenas: IPI Family, COO, Regularized DNA/RNA LymphGen-7, Proxy & LymphoMAP"
  ),
  Primary_Figure = c("Table 1", "Figure 1", "Figure 1 / 1S", "Figure 2", "Figure 3A", "Figure 3B-C",
                     "Figure 3D", "Figure 5", "Figure 4A", "Figure 4B-D", "Figure 6", "Figure 7", "Figure 8")
)
add_styled_sheet(wb, "README_Index",
                 "Supplementary Tables Index: Tri-Axis Transcriptomic Disentanglement & Prognostication in DLBCL (N=4,083)",
                 list(list(subtitle = "Overview of Supplementary Tables S1-S13", df = idx_dt)))

# Populate Tables S1 to S12
add_styled_sheet(wb, "Table_S1_Cohorts_QC",
                 "Table S1. Harmonized Clinical, Survival & Expression QC Summary Across 15 Open-Access Pure DLBCL Cohorts (N=4,083)",
                 list(list(subtitle = "S1A. Cohort-Level Clinical Harmonization & Standardized Expression Metrics", df = t1_join)))

add_styled_sheet(wb, "Table_S2_PEF_202Genes",
                 "Table S2. Multi-Compartment Purified Parenchymal Exclusion Filter (G_PEF, 202 Genes) & Anti-Leakage Audit",
                 list(
                   list(subtitle = "S2A. Final 202 Pure Non-Immune Organ Parenchyma Exclusion Genes (0% TME Overlap)", df = t2_pef),
                   list(subtitle = "S2B. Top Audited Candidate Genes Flagged & Removed by Multi-Compartment Anti-Leakage Guard", df = t2_leak)
                 ))

add_styled_sheet(wb, "Table_S3_SiteContam_scRNA",
                 "Table S3. Bulk Site-DEG Parenchyma Contamination (11 Contrasts), Single-Cell Site Tests & LymphoMAP Landscape",
                 list(
                   list(subtitle = "S3A. Naive Bulk Site-vs-Nodal Top-50 DEG Contamination Rate by G_PEF", df = t3_cont),
                   list(subtitle = "S3B. Single-Cell Malignant B-Cell Intrinsic Program Wilcoxon Tests (PCNSL Brain & CSF vs Nodal)", df = t3_scw),
                   list(subtitle = "S3C. Single-Cell Patient-Level Glycolysis/LDHA vs CD8 Exhaustion & TME Coupling", df = t3_gly),
                   list(subtitle = "S3D. Official 2025 LymphoMAP & TME Means by Anatomic Site Domain (N=700 Site-Annotated)", df = t3_lm_s),
                   list(subtitle = "S3E. Official 2025 LymphoMAP & TME Means by Clinical Serum LDH Status", df = t3_lm_l)
                 ))

add_styled_sheet(wb, "Table_S4_Axis1_LG7_Val",
                 "Table S4. Axis 1 (LG7-RNA): 4-Core & 3-Orthogonal External Validation, DNA-Other & TCGA Open Genomics",
                 list(
                   list(subtitle = "S4A. 4-Core LG7-RNA AUROC: 10-Fold OOF, Cross-Platform Transfer & Held-Out External Cohorts", df = t4_core),
                   list(subtitle = "S4B. 3 Orthogonal Axes (g_MYC_DZ, g_N1, g_A53) Validation with 95% Bootstrap CIs", df = t4_orth),
                   list(subtitle = "S4C. Biological Reclassification of 490 DNA-Other Tumors by Single-Sample LG7-RNA", df = t4_oth),
                   list(subtitle = "S4D. Single-Sample LG7-RNA Distribution Across Anatomic Sites (Zero Site Labels in Training)", df = t4_site),
                   list(subtitle = "S4E. TCGA-DLBC Patient-Level Open MAF/ASCAT Genomic Grounding (FGA & TP53 vs g_A53)", df = t4_tcga)
                 ))

add_styled_sheet(wb, "Table_S5_Axis2_VarPart",
                 "Table S5. Axis 2: Two-Way Genotype x Site Partial Variance Partitioning (5 Within-Cohort Multi-Site Cohorts, N=224)",
                 list(list(subtitle = "S5A. Cohort-Residualized Unique Genotype, Unique Site, Shared & GxS Variance Across 21 Programs", df = t5_vp)))

add_styled_sheet(wb, "Table_S6_Within_MCD",
                 "Table S6. Axis 2: Within-MCD Same-Genotype Cross-Organ Plasticity & LymphoMAP Rewiring",
                 list(
                   list(subtitle = "S6A. Within-MCD Program Differences Across Nodal, IP_CNS, IP_Testis & GI_Mucosa", df = t6_mcd),
                   list(subtitle = "S6B. Within-MCD LymphoMAP Archetype Rewiring by Organ Niche", df = t6_lm)
                 ))

add_styled_sheet(wb, "Table_S7_Regional_LN",
                 "Table S7. Axis 2 Exploratory Analysis: TCGA-DLBC Regional Lymph Node Stratification (Superficial n=20 vs Deep n=5)",
                 list(
                   list(subtitle = "S7A. Two-Sided Exact Permutation Test (B=5,000) & Standardized Cohen's d (Deep vs Superficial LN)", df = t7_lnp),
                   list(subtitle = "S7B. Granular 5-Region Lymph Node Summary (HeadNeck, Axilla, Inguinal, Abdominal, Thoracic)", df = t7_ln5)
                 ))

add_styled_sheet(wb, "Table_S8_Drift_TriCor",
                 "Table S8. Biopsy-Site Classifier Drift Audit & Unified 13D Tri-Axis Non-Redundancy Matrix (N=4,083)",
                 list(
                   list(subtitle = "S8A. Raw vs PEF-Cleaned Classifier Probability Shift (L1) & Flip Rates Across Sites", df = t8_drift),
                   list(subtitle = "S8B. 13x13 Tri-Axis Spearman Correlation Matrix Across All 4,083 Pure DLBCLs", df = t8_cor),
                   list(subtitle = "S8C. Tri-Axis Mean Z-Score Signature Profile Across Anatomic Site Domains", df = t8_prof)
                 ))

add_styled_sheet(wb, "Table_S9_Axis3_LDH_DEG",
                 "Table S9. Axis 3 (LDH-RNA): Burden- & Genotype-Adjusted Concordant Meta-DEGs & Top Model Weights",
                 list(
                   list(subtitle = "S9A. Cross-Platform Concordant Burden- & LG7-Adjusted LDH DEGs (GSE181063 + GSE10846, p_meta < 0.01)", df = t9_deg),
                   list(subtitle = "S9B. Top 150 Nonzero Elastic-Net Model Weights of Stage-Balanced M_LDH (Trained on GSE181063)", df = t9_mod)
                 ))

add_styled_sheet(wb, "Table_S10_Axis3_LDH_2x2",
                 "Table S10. Axis 3 (LDH-RNA): 4-Cohort Zero-Leakage Validation, OS Independence & 2x2 Clinical Discordance",
                 list(
                   list(subtitle = "S10A. Zero-Leakage Cross-Platform M_LDH Validation (Internal Stage-Stratified OOF & 4 External Cohorts)", df = t10_val),
                   list(subtitle = "S10B. Continuous M_LDH Survival Independence Over Clinical Serum LDH & IPI Across 4 R-CHOP Cohorts (N=1,061)", df = t10_ind),
                   list(subtitle = "S10C. 2x2 Clinical Serum LDH x LDH-RNA Discordant Subtypes: TME Biology & 5-Year OS (N=1,061)", df = t10_2x2)
                 ))

add_styled_sheet(wb, "Table_S11_Cox_6CohortVal",
                 "Table S11. TriAxisScore Hierarchical Penalized Cox Formula, 1,000-Bootstrap CIs, 6-Cohort Zero-Refit Validation & ENI Strata",
                 list(
                   list(subtitle = "S11A. Locked Hierarchical Penalized Stratified Cox Model (Platform-Anchored, Training N=975, 441 Events)", df = t11_lock),
                   list(subtitle = "S11B. Complete 23-Feature Stratified Bootstrap Confidence Intervals & Sign Consistency (1,000 Resamples)", df = t11_boot),
                   list(subtitle = "S11C. Zero-Refit Platform-Anchored Validation Across Training OOF, 5 Independent R-CHOP Cohorts (OS & PFS) & PCNSL", df = t11_val6),
                   list(subtitle = "S11D. Extranodal Involvement (ENI = 0, 1, >=2) Stratified Prognostic Robustness", df = t11_eni)
                 ))

add_styled_sheet(wb, "Table_S12_Bench_GOYA_Targ",
                 "Table S12. Zero-Refit 5-Tier Clinical Benchmarks (M0-M4), External Calibration, Exploratory GOYA RCT & Actionable Targets",
                 list(
                   list(subtitle = "S12A. Zero-Refit 5-Tier Benchmarking (M0 IPI/NCCN-IPI -> M1 COO -> M2 LGsig-like Proxy -> M3 Dual -> M4 TriAxis)", df = t12_m04),
                   list(subtitle = "S12B. Incremental Nested LRT p-Values, Frozen-Slope cNRI & IDI (M4 vs M0, M1, M2, M3)", df = t12_inc),
                   list(subtitle = "S12C. True Zero-Refit & Frozen-Slope CITL External 3-Year Calibration Quintiles (M4: IPI + TriAxis, N=971)", df = t12_cal),
                   list(subtitle = "S12D. Exploratory GOYA Phase III RCT (N=553) Obinutuzumab (GA101) vs Rituximab Interactions (With Exact BH-FDR)", df = t12_goya),
                   list(subtitle = "S12E. Actionable Therapeutic Target Pathway Z-Scores Across TriAxis Risk Groups (N=4,083)", df = t12_targ)
                 ))

add_styled_sheet(wb, "Table_S13_AllModel_Bench",
                 "Table S13. Fair Strictly External & Nested-CV Head-to-Head Comparison Across 6 Arenas (IPI Family, COO, Regularized DNA/RNA LymphGen-7, LGsig-like Proxy & LymphoMAP)",
                 list(list(subtitle = "S13A. All 6 Strictly External & Nested-CV Benchmark Arenas (C-Index, 1-5yr timeROC AUROC, Brier, AIC, Nested LRT & Paired Bootstrap Delta-C)", df = t13_comp)))

out_xlsx <- "manuscript/Supplementary_Tables_S1_to_S13.xlsx"
saveWorkbook(wb, out_xlsx, overwrite = TRUE)
if (file.exists("manuscript/Supplementary_Tables_S1_to_S12.xlsx")) file.remove("manuscript/Supplementary_Tables_S1_to_S12.xlsx")
message(sprintf("[DONE] Saved styled 14-sheet Supplementary Tables workbook -> %s (%.1f KB)",
                out_xlsx, file.info(out_xlsx)$size / 1024))
