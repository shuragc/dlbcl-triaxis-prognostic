#!/usr/bin/env Rscript
# ==============================================================================
# Phase 3B (Axis 2): Two-Way Genotype x Site Disentanglement, Within-MCD
#                    Plasticity, Regional LN Permutation Test (B=5,000),
#                    Biopsy-Site Drift Audit & 5D Site-TME Vector E_i^site
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(glmnet)
  library(ggplot2)
  library(patchwork)
})

set.seed(2026)
dir.create("data_processed/triaxis", recursive = TRUE, showWarnings = FALSE)
dir.create("results/phase3", recursive = TRUE, showWarnings = FALSE)

# Load unified clinical + TME + LymphoMAP + Axis 1 LG7-RNA (4,083 pure DLBCL)
master <- fread("data_processed/tme/master_clinical_tme_lymphomap.csv", data.table = TRUE)
a1     <- fread("data_processed/triaxis/axis1_lg7_rna_scores.csv", data.table = TRUE)
df     <- merge(master, a1, by = c("cohort", "sample_id"), sort = FALSE)

tme_cols <- c(
  "Malig_Glycolysis_Lactate", "Malig_MYC_DarkZone", "Malig_BCR_NFkB_MCD",
  "Malig_GCB_LightZone", "Malig_MHC_I", "Malig_MHC_II", "Malig_Hypoxia_Necrosis",
  "TME_CD8_Effector", "TME_CD8_Exhausted", "TME_CD4_TFH", "TME_Treg",
  "TME_NK_Cells", "TME_Macrophage_SPP1_M2", "TME_Macrophage_IFN_TAM",
  "TME_Stromal1_ECM_Fibro", "TME_Stromal2_Angio_Endo", "TME_LN_FRC_GC_Niche",
  "TME_Lactate_LR_Axis"
)
# Add logit-transformed LymphoMAP archetype probabilities for linear modeling
clip_p <- function(p) pmin(pmax(p, 1e-3), 1 - 1e-3)
df[, `:=`(
  LM_logit_FMAC = log(clip_p(prob_FMAC) / (1 - clip_p(prob_FMAC))),
  LM_logit_LN   = log(clip_p(prob_LN)   / (1 - clip_p(prob_LN))),
  LM_logit_TEX  = log(clip_p(prob_TEX)  / (1 - clip_p(prob_TEX)))
)]
pheno_cols <- c(tme_cols, "LM_logit_FMAC", "LM_logit_LN", "LM_logit_TEX")
lg7_cols   <- c("g_MCD", "g_BN2", "g_EZB", "g_ST2", "g_MYC_DZ", "g_N1", "g_A53")

# ==============================================================================
# 1. Two-Way Genotype x Site Partial Variance Partitioning (Y ~ G + S + G*S + Cohort)
#    Strictly on Multi-Site Within-Cohort Controlled Pool (5 cohorts, N=224:
#    GSE10524, GSE61578, GSE11392, TCGA-DLBC, GSE23501 — ZERO cohort-site confounding!)
# ==============================================================================
message("=== [1/5] Two-Way Genotype x Site Variance Partitioning (Multi-Site Controlled Pool) ===")
multi_site_cohorts <- c("GSE10524", "GSE61578", "GSE11392", "TCGA-DLBC", "GSE23501")
ms_dt <- df[cohort %in% multi_site_cohorts &
            site_domain %in% c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa", "Other_Extranodal")]
ms_dt[, site_f := factor(site_domain, levels = c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa", "Other_Extranodal"))]
ms_dt[, coh_f  := factor(cohort)]
# Standardize each phenotype within cohort? No, include coh_f directly so variance partitioning is exact!
message(sprintf("  Multi-site controlled pool: N=%d across 5 cohorts", nrow(ms_dt)))
print(table(ms_dt$cohort, ms_dt$site_f))

vp_rows <- list()
for (ph in pheno_cols) {
  d_sub <- ms_dt[!is.na(get(ph))]
  y <- d_sub[[ph]]
  # Residualize cohort first so R^2 reflects biological variance BEYOND cohort/platform offsets!
  m0   <- lm(y ~ coh_f, data = d_sub)
  m_G  <- lm(y ~ coh_f + g_MCD + g_BN2 + g_EZB + g_ST2 + g_MYC_DZ + g_N1 + g_A53, data = d_sub)
  m_S  <- lm(y ~ coh_f + site_f, data = d_sub)
  m_GS <- lm(y ~ coh_f + g_MCD + g_BN2 + g_EZB + g_ST2 + g_MYC_DZ + g_N1 + g_A53 + site_f, data = d_sub)
  m_Int <- lm(y ~ coh_f + g_MCD + g_BN2 + g_EZB + g_ST2 + g_MYC_DZ + g_N1 + g_A53 + site_f + g_MCD:site_f, data = d_sub)

  sse0   <- sum(residuals(m0)^2)
  sse_G  <- sum(residuals(m_G)^2)
  sse_S  <- sum(residuals(m_S)^2)
  sse_GS <- sum(residuals(m_GS)^2)
  sse_Int <- sum(residuals(m_Int)^2)

  # Partial R^2 relative to cohort-residualized biological variance (sse0)
  r2_G_tot   <- max(0, (sse0 - sse_G) / sse0)
  r2_S_tot   <- max(0, (sse0 - sse_S) / sse0)
  r2_GS_tot  <- max(0, (sse0 - sse_GS) / sse0)
  r2_G_uniq  <- max(0, (sse_S - sse_GS) / sse0)
  r2_S_uniq  <- max(0, (sse_G - sse_GS) / sse0)
  r2_shared  <- max(0, r2_G_tot + r2_S_tot - r2_GS_tot)
  r2_GxS     <- max(0, (sse_GS - sse_Int) / sse0)

  p_S_given_G <- anova(m_G, m_GS)$`Pr(>F)`[2]
  p_G_given_S <- anova(m_S, m_GS)$`Pr(>F)`[2]
  p_GxS       <- anova(m_GS, m_Int)$`Pr(>F)`[2]

  # Extract adjusted beta (Site vs Nodal given Genotype + Cohort)
  sm_gs <- summary(m_GS)$coefficients
  get_b <- function(term) if (term %in% rownames(sm_gs)) round(sm_gs[term, "Estimate"], 4) else NA_real_
  get_p <- function(term) if (term %in% rownames(sm_gs)) signif(sm_gs[term, "Pr(>|t|)"], 3) else NA_real_

  vp_rows[[ph]] <- data.table(
    phenotype = ph,
    R2_Genotype_unique = round(100 * r2_G_uniq, 2),
    R2_Site_unique     = round(100 * r2_S_uniq, 2),
    R2_Shared_G_S      = round(100 * r2_shared, 2),
    R2_GxS_interaction = round(100 * r2_GxS, 2),
    R2_Total_Bio       = round(100 * max(0, (sse0 - sse_Int) / sse0), 2),
    p_Site_given_G     = signif(p_S_given_G, 4),
    p_G_given_Site     = signif(p_G_given_S, 4),
    p_GxS              = signif(p_GxS, 4),
    beta_IP_CNS        = get_b("site_fIP_CNS"),
    p_IP_CNS           = get_p("site_fIP_CNS"),
    beta_IP_Testis     = get_b("site_fIP_Testis"),
    p_IP_Testis        = get_p("site_fIP_Testis"),
    beta_GI_Mucosa     = get_b("site_fGI_Mucosa"),
    p_GI_Mucosa        = get_p("site_fGI_Mucosa")
  )
}
vp_dt <- rbindlist(vp_rows)
vp_dt[, `:=`(
  FDR_Site_given_G = signif(p.adjust(p_Site_given_G, method = "BH"), 4),
  FDR_G_given_Site = signif(p.adjust(p_G_given_Site, method = "BH"), 4),
  FDR_GxS          = signif(p.adjust(p_GxS, method = "BH"), 4)
)]
vp_dt <- vp_dt[order(-R2_Site_unique)]
fwrite(vp_dt, "results/phase3/axis2_variance_partitioning_genotype_vs_site.csv")
message("\n  === Top Site-Intrinsic Programs (Adjusted for LG7-RNA Genotype + Cohort) ===")
print(vp_dt[1:12, .(phenotype, R2_Genotype_unique, R2_Site_unique, R2_Shared_G_S, FDR_Site_given_G, beta_IP_CNS, beta_IP_Testis, beta_GI_Mucosa)])

# ==============================================================================
# 2. Within-MCD Same-Genotype Cross-Site Plasticity Analysis
#    Compares Nodal-MCD vs IP_CNS-MCD vs IP_Testis-MCD vs GI_Mucosa-MCD!
# ==============================================================================
message("\n=== [2/5] Within-MCD Same-Genotype Cross-Site Plasticity ===")
# Tier A: Multi-site controlled MCD subset + Tier B: All site-annotated MCD samples (incl. GSE34771, GSE10846, GSE182362)
mcd_all <- df[LG7_RNA_core == "MCD" & site_domain %in% c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa")]
mcd_ms  <- ms_dt[LG7_RNA_core == "MCD" & site_domain %in% c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa")]
message("  Within-MCD sample counts (All site-annotated vs Multi-site controlled):")
print(table(mcd_all$site_domain))
print(table(mcd_ms$site_domain))

# Cohort-residualized phenotype z-scores within multi-site cohorts for clean Within-MCD comparison
mcd_rows <- list()
for (ph in pheno_cols) {
  # Fit cohort-adjusted model strictly inside MCD tumors of multi-site cohorts!
  d_m <- mcd_ms[!is.na(get(ph))]
  d_m[, site_m := factor(site_domain, levels = c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa"))]
  fit_m <- lm(as.formula(paste(ph, "~ coh_f + site_m")), data = d_m)
  sm_m  <- summary(fit_m)$coefficients
  # Also compute raw unadjusted means & Wilcoxon p on full MCD pool (Nodal vs IP_CNS, Nodal vs IP_Testis)
  x_nod  <- mcd_all[site_domain == "Nodal"][[ph]]
  x_cns  <- mcd_all[site_domain == "IP_CNS"][[ph]]
  x_tes  <- mcd_all[site_domain == "IP_Testis"][[ph]]
  x_gi   <- mcd_all[site_domain == "GI_Mucosa"][[ph]]
  p_cns_w <- tryCatch(wilcox.test(x_cns, x_nod)$p.value, error = function(e) NA_real_)
  p_tes_w <- tryCatch(wilcox.test(x_tes, x_nod)$p.value, error = function(e) NA_real_)
  p_gi_w  <- tryCatch(wilcox.test(x_gi,  x_nod)$p.value, error = function(e) NA_real_)

  mcd_rows[[ph]] <- data.table(
    phenotype = ph,
    n_Nodal_MCD = length(x_nod), n_CNS_MCD = length(x_cns), n_Testis_MCD = length(x_tes), n_GI_MCD = length(x_gi),
    mean_Nodal_MCD  = round(mean(x_nod, na.rm = TRUE), 4),
    mean_CNS_MCD    = round(mean(x_cns, na.rm = TRUE), 4),
    mean_Testis_MCD = round(mean(x_tes, na.rm = TRUE), 4),
    mean_GI_MCD     = round(mean(x_gi,  na.rm = TRUE), 4),
    beta_CNS_vs_Nodal_MCD_adj    = if ("site_mIP_CNS" %in% rownames(sm_m)) round(sm_m["site_mIP_CNS", "Estimate"], 4) else NA_real_,
    p_CNS_vs_Nodal_MCD_adj       = if ("site_mIP_CNS" %in% rownames(sm_m)) signif(sm_m["site_mIP_CNS", "Pr(>|t|)"], 4) else NA_real_,
    beta_Testis_vs_Nodal_MCD_adj = if ("site_mIP_Testis" %in% rownames(sm_m)) round(sm_m["site_mIP_Testis", "Estimate"], 4) else NA_real_,
    p_Testis_vs_Nodal_MCD_adj    = if ("site_mIP_Testis" %in% rownames(sm_m)) signif(sm_m["site_mIP_Testis", "Pr(>|t|)"], 4) else NA_real_,
    beta_GI_vs_Nodal_MCD_adj     = if ("site_mGI_Mucosa" %in% rownames(sm_m)) round(sm_m["site_mGI_Mucosa", "Estimate"], 4) else NA_real_,
    p_GI_vs_Nodal_MCD_adj        = if ("site_mGI_Mucosa" %in% rownames(sm_m)) signif(sm_m["site_mGI_Mucosa", "Pr(>|t|)"], 4) else NA_real_,
    p_wilcox_CNS_all             = signif(p_cns_w, 4),
    p_wilcox_Testis_all          = signif(p_tes_w, 4),
    p_wilcox_GI_all              = signif(p_gi_w, 4)
  )
}
mcd_dt <- rbindlist(mcd_rows)
mcd_dt[, `:=`(
  FDR_CNS_MCD_adj    = signif(p.adjust(p_CNS_vs_Nodal_MCD_adj, method = "BH"), 4),
  FDR_Testis_MCD_adj = signif(p.adjust(p_Testis_vs_Nodal_MCD_adj, method = "BH"), 4)
)]
fwrite(mcd_dt, "results/phase3/axis2_within_mcd_plasticity.csv")
message("  === Top Within-MCD Cross-Site Plasticity Findings ===")
print(mcd_dt[order(pmin(p_CNS_vs_Nodal_MCD_adj, p_Testis_vs_Nodal_MCD_adj, na.rm = TRUE))][1:10,
      .(phenotype, mean_Nodal_MCD, mean_CNS_MCD, mean_Testis_MCD, beta_CNS_vs_Nodal_MCD_adj, p_CNS_vs_Nodal_MCD_adj, beta_Testis_vs_Nodal_MCD_adj, p_Testis_vs_Nodal_MCD_adj)])

# Also LymphoMAP distribution strictly within MCD by site!
mcd_lm <- mcd_all[, .(
  n = .N,
  pct_FMAC = round(100 * mean(LymphoMAP == "FMAC"), 1),
  pct_LN   = round(100 * mean(LymphoMAP == "LN"), 1),
  pct_TEX  = round(100 * mean(LymphoMAP == "TEX"), 1)
), by = site_domain]
fwrite(mcd_lm, "results/phase3/axis2_within_mcd_lymphomap.csv")
message("  === Within-MCD LymphoMAP Archetype Shift Across Organs ===")
print(mcd_lm)

# ==============================================================================
# 3. Regional Lymph Node Exploratory Stratification (TCGA-DLBC, n=25, B=5,000)
#    Superficial (HeadNeck=12, Axilla=4, Inguinal=4; n=20) vs Deep (Abdominal=3, Thoracic=2; n=5)
# ==============================================================================
message("\n=== [3/5] Regional Lymph Node Permutation Test (TCGA-DLBC, n=25, B=5,000) ===")
ln_dt <- df[cohort == "TCGA-DLBC" & ln_region_group %in% c(
  "Superficial_HeadNeck", "Superficial_Axilla", "Superficial_Inguinal", "Deep_Abdominal", "Deep_Thoracic"
)]
ln_dt[, ln_depth := ifelse(grepl("^Superficial", ln_region_group), "Superficial_LN", "Deep_LN")]

B_perm <- 5000L
test_feats_ln <- c(pheno_cols, lg7_cols)
perm_rows <- list()
set.seed(2026)
idx_deep_obs <- which(ln_dt$ln_depth == "Deep_LN")
n_ln <- nrow(ln_dt)
n_deep <- length(idx_deep_obs)
perm_idx_mat <- replicate(B_perm, sample.int(n_ln, n_deep))

for (ft in test_feats_ln) {
  v <- ln_dt[[ft]]
  mu_d <- mean(v[idx_deep_obs], na.rm = TRUE)
  mu_s <- mean(v[-idx_deep_obs], na.rm = TRUE)
  diff_obs <- mu_d - mu_s
  # Vectorized permutation means
  tot_sum <- sum(v, na.rm = TRUE)
  perm_d <- apply(perm_idx_mat, 2, function(ii) mean(v[ii], na.rm = TRUE))
  perm_s <- (tot_sum - perm_d * n_deep) / (n_ln - n_deep)
  perm_diff <- perm_d - perm_s
  p_perm <- (1 + sum(abs(perm_diff) >= abs(diff_obs))) / (B_perm + 1)
  perm_rows[[ft]] <- data.table(
    feature = ft,
    mean_Superficial_n20 = round(mu_s, 4),
    mean_Deep_n5         = round(mu_d, 4),
    diff_Deep_minus_Sup  = round(diff_obs, 4),
    perm_p_B5000         = signif(p_perm, 4)
  )
}
ln_perm_dt <- rbindlist(perm_rows)[order(perm_p_B5000)]
ln_perm_dt[, perm_FDR := signif(p.adjust(perm_p_B5000, method = "BH"), 4)]
fwrite(ln_perm_dt, "results/phase3/axis2_regional_ln_permutation_B5000.csv")

# Granular 5-region LN summary
ln_5reg <- ln_dt[, .(
  n = .N,
  pct_FMAC = round(100 * mean(LymphoMAP == "FMAC"), 1),
  pct_LN   = round(100 * mean(LymphoMAP == "LN"), 1),
  pct_TEX  = round(100 * mean(LymphoMAP == "TEX"), 1),
  mean_Hypoxia = round(mean(Malig_Hypoxia_Necrosis), 3),
  mean_CD8Exh  = round(mean(TME_CD8_Exhausted), 3),
  mean_Stromal1 = round(mean(TME_Stromal1_ECM_Fibro), 3),
  mean_g_MCD   = round(mean(g_MCD), 3),
  mean_g_EZB   = round(mean(g_EZB), 3),
  mean_g_ST2   = round(mean(g_ST2), 3)
), by = ln_region_group]
fwrite(ln_5reg, "results/phase3/axis2_regional_ln_5regions_summary.csv")
message("  === Top Regional LN Differences (Deep n=5 vs Superficial n=20, Exploratory B=5,000) ===")
print(head(ln_perm_dt, 10))
print(ln_5reg)

# ==============================================================================
# 4. Full Biopsy-Site Drift Audit: Raw vs PEF-Cleaned Classifiers
#    (LymphoMAP + LG7-RNA + COO Wright LPS Score across Anatomic Sites!)
# ==============================================================================
message("\n=== [4/5] Quantifying Biopsy-Site Drift: Raw vs PEF-Cleaned (LG7-RNA, LymphoMAP, COO) ===")
pef_genes <- unique(fread("data_processed/singlecell/PEF_exclusion_genes.csv")$gene)
rds_files <- sort(list.files("data_processed/expression_clean", pattern = "_log2expr\\.rds$", full.names = TRUE))
cohorts_all <- sub("_log2expr\\.rds$", "", basename(rds_files))
raw_mats <- setNames(lapply(rds_files, readRDS), cohorts_all)
all_common_with_pef <- Reduce(intersect, lapply(raw_mats, rownames))
pef_in_common <- intersect(all_common_with_pef, pef_genes)
message(sprintf("  Common 15-cohort genes WITH G_PEF: %d (includes %d G_PEF genes)",
                length(all_common_with_pef), length(pef_in_common)))

rank_int_mat <- function(mat) {
  if (anyNA(mat)) {
    for (i in which(rowSums(is.na(mat)) > 0)) {
      med <- median(mat[i, ], na.rm = TRUE)
      mat[i, is.na(mat[i, ])] <- if (is.na(med)) 0 else med
    }
  }
  p <- nrow(mat)
  res <- apply(mat, 2, function(col) qnorm((rank(col, ties.method = "average") - 0.5) / p))
  rownames(res) <- rownames(mat); colnames(res) <- colnames(mat); res
}

# Build Raw (Unfiltered, WITH G_PEF!) Rank-INT matrix on site-annotated cohorts + training anchors
drift_cohorts <- unique(c("NCICCR-DLBCL", "GSE181063", multi_site_cohorts, "GSE34771", "GSE182362", "GSE10846"))
rint_with_pef <- setNames(lapply(drift_cohorts, function(c) rank_int_mat(raw_mats[[c]][all_common_with_pef, , drop = FALSE])), drift_cohorts)
rm(raw_mats); gc()

pull_X <- function(dt_sub, rlist, gvec) {
  X <- matrix(NA_real_, nrow = nrow(dt_sub), ncol = length(gvec), dimnames = list(NULL, gvec))
  for (coh in unique(dt_sub$cohort)) {
    idx <- which(dt_sub$cohort == coh)
    X[idx, ] <- t(rlist[[coh]][gvec, dt_sub$sample_id[idx], drop = FALSE])
  }
  X
}

# Fit identical 4-core LG7-RNA WITH G_PEF intact (raw) vs already-fitted PEF-cleaned model!
core_classes <- c("MCD", "BN2", "EZB", "ST2")
df[, lg_core := fcase(
  lymphgen_7 == "MCD", "MCD", lymphgen_7 == "BN2", "BN2",
  lymphgen_7 %in% c("EZB", "EZB-MYC-", "EZB-MYC+"), "EZB",
  lymphgen_7 == "ST2", "ST2", default = NA_character_
)]
tr_c <- df[cohort %in% c("NCICCR-DLBCL", "GSE181063") & lg_core %in% core_classes]
X_tr_unfilt <- pull_X(tr_c, rint_with_pef, all_common_with_pef)
mu_u <- colMeans(X_tr_unfilt); sd_u <- apply(X_tr_unfilt, 2, sd); sd_u[sd_u < 1e-6] <- 1
X_tr_us <- sweep(sweep(X_tr_unfilt, 2, mu_u, "-"), 2, sd_u, "/")
strata_cc <- paste0(tr_c$cohort, "_", tr_c$lg_core)
tab_cc <- table(strata_cc)
w_tr <- as.numeric(nrow(tr_c) / (length(tab_cc) * tab_cc[strata_cc])); w_tr <- w_tr / mean(w_tr)
set.seed(2026)
fit_lg_unfilt <- cv.glmnet(X_tr_us, factor(tr_c$lg_core, levels = core_classes),
                           family = "multinomial", type.multinomial = "ungrouped",
                           alpha = 0.2, weights = w_tr, nfolds = 10, standardize = FALSE)

# Predict raw vs PEF-cleaned on all site-annotated samples!
site_dt <- df[cohort %in% drift_cohorts & site_domain %in% c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa", "Other_Extranodal")]
X_site_u <- sweep(sweep(pull_X(site_dt, rint_with_pef, all_common_with_pef), 2, mu_u, "-"), 2, sd_u, "/")
p4_unfilt <- predict(fit_lg_unfilt, newx = X_site_u, s = "lambda.min", type = "response")[, , 1]
colnames(p4_unfilt) <- core_classes
call_unfilt <- core_classes[max.col(p4_unfilt, ties.method = "first")]

# Check how many G_PEF genes entered fit_lg_unfilt & compute L1 drift + FlipRate per site!
coefs_u <- coef(fit_lg_unfilt, s = "lambda.min")
nz_u <- unique(unlist(lapply(coefs_u, function(cm) rownames(cm)[-1][abs(as.numeric(cm)[-1]) > 1e-8])))
pef_in_lg_unfilt <- intersect(nz_u, pef_genes)
message(sprintf("  Unfiltered LG7-RNA selected %d genes, including %d G_PEF genes (%s)",
                length(nz_u), length(pef_in_lg_unfilt), paste(pef_in_lg_unfilt, collapse = ",")))

# Also compute COO Wright 20-gene Linear Predictor Score (ABC vs GCB) drift when Rank-INT includes vs excludes G_PEF!
abc_g <- intersect(c("TNFRSF13B", "LIMD1", "IRF4", "CREB3L2", "PIM2", "CYB5R2", "RAB29", "CCDC50", "SH3BP5", "FOXP1"), all_common_with_pef)
gcb_g <- intersect(c("MME", "LMO2", "MYBL1", "BCL6", "SERPINA9", "LRMP", "NEK6", "STAG3", "S1PR2", "ITPKB"), all_common_with_pef)
# Compare ABC-GCB score on Rank-INT WITH vs WITHOUT G_PEF
X_site_u_raw <- pull_X(site_dt, rint_with_pef, all_common_with_pef)
coo_raw <- rowMeans(X_site_u_raw[, abc_g, drop = FALSE]) - rowMeans(X_site_u_raw[, gcb_g, drop = FALSE])
# Rank-INT without PEF on site_dt
common_no_pef <- setdiff(all_common_with_pef, pef_genes)
X_site_pef <- t(apply(X_site_u_raw[, common_no_pef, drop = FALSE], 1, function(r) qnorm((rank(r) - 0.5) / length(r))))
colnames(X_site_pef) <- common_no_pef
coo_pef <- rowMeans(X_site_pef[, abc_g, drop = FALSE]) - rowMeans(X_site_pef[, gcb_g, drop = FALSE])

site_dt[, `:=`(
  LG7_drift_L1 = abs(p4_unfilt[, "MCD"] - prob_MCD) + abs(p4_unfilt[, "BN2"] - prob_BN2) +
                 abs(p4_unfilt[, "EZB"] - prob_EZB) + abs(p4_unfilt[, "ST2"] - prob_ST2),
  LG7_flipped  = as.integer(call_unfilt != LG7_RNA_core),
  COO_abs_shift = abs(coo_raw - coo_pef),
  COO_flipped   = as.integer((coo_raw > 0) != (coo_pef > 0))
)]

drift_sum <- site_dt[, .(
  n = .N,
  LymphoMAP_mean_L1_drift = round(mean(D_drift_L1, na.rm = TRUE), 4),
  LymphoMAP_FlipRate_pct  = round(100 * mean(flipped, na.rm = TRUE), 2),
  LG7_mean_L1_drift       = round(mean(LG7_drift_L1, na.rm = TRUE), 4),
  LG7_FlipRate_pct        = round(100 * mean(LG7_flipped, na.rm = TRUE), 2),
  COO_mean_shift          = round(mean(COO_abs_shift, na.rm = TRUE), 4),
  COO_FlipRate_pct        = round(100 * mean(COO_flipped, na.rm = TRUE), 2)
), by = site_domain]
fwrite(drift_sum, "results/phase3/axis2_biopsy_site_drift_audit.csv")
message("\n  === Biopsy-Site Drift Audit Across Classifiers (Raw vs PEF-Cleaned) ===")
print(drift_sum)

# ==============================================================================
# 5. Construct Unified 5-Dimensional Site-Microenvironment Axis Vector E_i^site
#    Across ALL 4,083 Pure DLBCL Patients + Render Figure 3
# ==============================================================================
message("\n=== [5/5] Building 5D Site-TME Vector E_i^site Across All 4,083 Patients & Rendering Figure 3 ===")

# Anchor z-score helper strictly on NCICCR + GSE181063 training distribution (zero leakage!)
idx_z <- which(df$cohort %in% c("NCICCR-DLBCL", "GSE181063"))
z_anc <- function(v) (v - mean(v[idx_z], na.rm = TRUE)) / sd(v[idx_z], na.rm = TRUE)

# (a) 4 Mechanistic Site-TME Axes anchored in Phase 2 scRNA + LymphoMAP + Phase 3B Variance Partitioning:
E_ImmuneEscape_MHC <- z_anc(-z_anc(df$Malig_MHC_II) - 0.5 * z_anc(df$Malig_MHC_I))
E_TME_TEX_Exhaust  <- z_anc(z_anc(df$TME_CD8_Exhausted) + z_anc(df$LM_logit_TEX))
E_TME_FMAC_SPP1    <- z_anc(z_anc(df$TME_Macrophage_SPP1_M2) + z_anc(df$LM_logit_FMAC))
E_TME_LN_Protect   <- z_anc(z_anc(df$TME_LN_FRC_GC_Niche) + z_anc(df$TME_Stromal1_ECM_Fibro) + z_anc(df$LM_logit_LN))

# (b) 5th Axis: Supervised PEF-Cleaned, Genotype-Adjusted IP Adaptation Score (E_IP_Adaptation)
#     Trained via Ridge regression on multi-site cohorts (IP_CNS + IP_Testis vs Nodal)
#     using residualized (Genotype-free!) 18 PEF-cleaned TME/malignant features!
feat_for_ip <- pheno_cols
# Residualize LG7-RNA genotype out of the 21 TME/malignant features using anchor cohorts
X_ph_all <- as.matrix(df[, ..feat_for_ip])
G_all    <- as.matrix(df[, ..lg7_cols])
# Fit linear projection on anchor cohorts (NCICCR + GSE181063) to extract genotype-orthogonal TME residuals
B_g2ph <- coef(lm(X_ph_all[idx_z, ] ~ G_all[idx_z, ]))
X_ph_orth <- X_ph_all - cbind(1, G_all) %*% B_g2ph

ms_ip_idx <- which(df$cohort %in% multi_site_cohorts & df$site_domain %in% c("IP_CNS", "IP_Testis", "Nodal"))
y_ip <- as.integer(df$site_domain[ms_ip_idx] %in% c("IP_CNS", "IP_Testis"))
# Standardize predictors on multi-site training set
X_ip_tr <- X_ph_orth[ms_ip_idx, , drop = FALSE]
mu_ip <- colMeans(X_ip_tr, na.rm = TRUE); sd_ip <- apply(X_ip_tr, 2, sd, na.rm = TRUE); sd_ip[sd_ip < 1e-6] <- 1
X_ip_tr_s <- sweep(sweep(X_ip_tr, 2, mu_ip, "-"), 2, sd_ip, "/")
X_ip_all_s <- sweep(sweep(X_ph_orth, 2, mu_ip, "-"), 2, sd_ip, "/")
w_ip <- ifelse(y_ip == 1L, length(y_ip) / (2 * sum(y_ip == 1L)), length(y_ip) / (2 * sum(y_ip == 0L)))
set.seed(2026)
fit_ip <- cv.glmnet(X_ip_tr_s, y_ip, family = "binomial", alpha = 0.0, weights = w_ip, nfolds = 10, keep = TRUE, standardize = FALSE)
oof_ip <- fit_ip$fit.preval[, which.min(fit_ip$cvm)]
# OOF AUROC on multi-site cohorts + External AUROC on completely unseen GSE34771 (IP_CNS n=34) vs GSE10846 (Nodal n=414)
calc_auroc <- function(s, y) {
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  (sum(rank(s)[y == 1L]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * as.numeric(n0))
}
auc_ip_oof <- calc_auroc(oof_ip, y_ip)
raw_ip_all <- as.numeric(predict(fit_ip, newx = X_ip_all_s, s = "lambda.min", type = "link"))
ext_ip_idx <- which(df$cohort %in% c("GSE34771", "GSE10846"))
auc_ip_ext <- calc_auroc(raw_ip_all[ext_ip_idx], as.integer(df$cohort[ext_ip_idx] == "GSE34771"))
message(sprintf("  Genotype-Orthogonal E_IP_Adaptation Score: 10-fold OOF AUROC=%.3f (multi-site n=%d) | Unseen External AUROC (GSE34771 PCNSL vs GSE10846 Nodal)=%.3f",
                auc_ip_oof, length(y_ip), auc_ip_ext))

E_IP_Adaptation <- z_anc(raw_ip_all)

axis2_dt <- data.table(
  cohort = df$cohort,
  sample_id = df$sample_id,
  E_ImmuneEscape_MHC = round(E_ImmuneEscape_MHC, 4),
  E_TME_TEX_Exhaust  = round(E_TME_TEX_Exhaust, 4),
  E_TME_FMAC_SPP1    = round(E_TME_FMAC_SPP1, 4),
  E_TME_LN_Protect   = round(E_TME_LN_Protect, 4),
  E_IP_Adaptation    = round(E_IP_Adaptation, 4)
)
fwrite(axis2_dt, "data_processed/triaxis/axis2_site_tme_scores.csv")
saveRDS(list(B_g2ph = B_g2ph, fit_ip = fit_ip, mu_ip = mu_ip, sd_ip = sd_ip,
             auc_ip_oof = auc_ip_oof, auc_ip_ext = auc_ip_ext),
        "data_processed/triaxis/axis2_site_models.rds")

# --- Publication-Grade Figure 3: Genotype vs Site Disentanglement, Within-MCD & Regional LN ---
# Panel A: Partial Variance Partitioning Stacked Bar (Genotype Unique vs Site Unique vs Shared vs GxS)
vp_top <- copy(vp_dt[order(-(R2_Site_unique + R2_Genotype_unique + R2_Shared_G_S))])
vp_top[, pheno_lbl := gsub("^(Malig_|TME_|LM_logit_)", "", phenotype)]
vp_top[, pheno_lbl := paste0(pheno_lbl, ifelse(FDR_Site_given_G < 0.05, " *", ""))]
vp_long <- melt(vp_top[, .(pheno_lbl, Genotype_Unique = R2_Genotype_unique,
                           Shared_G_S = R2_Shared_G_S, Site_Unique = R2_Site_unique,
                           GxS_Interact = R2_GxS_interaction)],
                id.vars = "pheno_lbl", variable.name = "Source", value.name = "VarPct")
ord_ph <- vp_top[order(R2_Site_unique)]$pheno_lbl
vp_long[, pheno_lbl := factor(pheno_lbl, levels = ord_ph)]
vp_long[, Source := factor(Source, levels = c("GxS_Interact", "Site_Unique", "Shared_G_S", "Genotype_Unique"))]

p3A <- ggplot(vp_long, aes(x = pheno_lbl, y = VarPct, fill = Source)) +
  geom_col(width = 0.72) +
  coord_flip() +
  scale_fill_manual(values = c(
    "Genotype_Unique" = "#2C3E50",
    "Shared_G_S"      = "#95A5A6",
    "Site_Unique"     = "#C0392B",
    "GxS_Interact"    = "#F39C12"
  ), labels = c("G×S Interaction", "Site-Unique (|G,Cohort)", "Shared (G+S Confounded)", "Genotype-Unique (|S,Cohort)")) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.5)) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "A. Variance Partitioning: LG7-RNA Genotype vs Anatomic Site (* Site FDR<0.05)",
       x = NULL, y = "% of Cohort-Adjusted Biological Variance Explained")

# Panel B: Within-MCD Same-Genotype Cross-Site Plasticity (Key Pathways Box/Violin)
mcd_plot_feats <- c("TME_LN_FRC_GC_Niche", "TME_Stromal1_ECM_Fibro", "TME_Macrophage_SPP1_M2",
                    "TME_CD8_Exhausted", "Malig_Glycolysis_Lactate", "Malig_MHC_II")
mcd_p <- melt(mcd_all[, c("site_domain", mcd_plot_feats), with = FALSE],
              id.vars = "site_domain", variable.name = "Program", value.name = "Score")
mcd_p[, Program := gsub("^(Malig_|TME_)", "", Program)]
mcd_p[, site_domain := factor(site_domain, levels = c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa"))]
p3B <- ggplot(mcd_p, aes(x = site_domain, y = Score, fill = site_domain)) +
  geom_boxplot(outlier.size = 0.8, alpha = 0.85, width = 0.6) +
  facet_wrap(~ Program, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c("Nodal" = "#2B5C8F", "IP_CNS" = "#C0392B", "IP_Testis" = "#8E44AD", "GI_Mucosa" = "#27AE60")) +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 28, hjust = 1), legend.position = "none",
        plot.title = element_text(face = "bold", size = 10.5)) +
  labs(title = "B. Within-MCD Same-Genotype Plasticity Across Organs (Nodal vs CNS vs Testis vs GI)",
       x = NULL, y = "PEF-Cleaned ssGSEA Score")

# Panel C: Within-MCD LymphoMAP Shift Across Organs
mcd_lm[, site_lbl := paste0(site_domain, "\n(n=", n, ")")]
mcd_lm_long <- melt(mcd_lm[, .(site_lbl, FMAC = pct_FMAC, LN = pct_LN, TEX = pct_TEX)],
                    id.vars = "site_lbl", variable.name = "LymphoMAP", value.name = "Pct")
p3C <- ggplot(mcd_lm_long, aes(x = site_lbl, y = Pct, fill = LymphoMAP)) +
  geom_col(position = "stack", width = 0.62) +
  geom_text(aes(label = ifelse(Pct >= 10, paste0(round(Pct, 0), "%"), "")),
            position = position_stack(vjust = 0.5), color = "white", size = 3, fontface = "bold") +
  scale_fill_manual(values = c("FMAC" = "#D98880", "LN" = "#5499C7", "TEX" = "#884EA0")) +
  theme_classic(base_size = 9.8) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 10.5)) +
  labs(title = "C. Within-MCD LymphoMAP Rewiring by Organ Niche", x = NULL, y = "Percentage (%)")

# Panel D: TCGA-DLBC Regional Lymph Node Exploratory Stratification (Superficial n=20 vs Deep n=5)
ln_top6 <- ln_perm_dt[1:8]
ln_top6[, feat_lbl := gsub("^(Malig_|TME_|LM_logit_)", "", feature)]
p3D <- ggplot(ln_top6, aes(x = reorder(feat_lbl, diff_Deep_minus_Sup), y = diff_Deep_minus_Sup,
                           fill = diff_Deep_minus_Sup > 0)) +
  geom_col(width = 0.65, alpha = 0.88) +
  geom_hline(yintercept = 0, color = "grey30") +
  geom_text(aes(label = sprintf("p=%.3f", perm_p_B5000),
                hjust = ifelse(diff_Deep_minus_Sup > 0, -0.1, 1.1)), size = 2.8, fontface = "bold") +
  coord_flip(ylim = c(min(ln_top6$diff_Deep_minus_Sup) * 1.38, max(ln_top6$diff_Deep_minus_Sup) * 1.38)) +
  scale_fill_manual(values = c("TRUE" = "#8E44AD", "FALSE" = "#2980B9"),
                    labels = c("Higher in Superficial LN (n=20)", "Higher in Deep LN (n=5)")) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.5)) +
  labs(title = "D. TCGA-DLBC Regional LN Exploratory Stratification (B=5,000 Perm)",
       x = NULL, y = "Mean Difference (Deep LN - Superficial LN)")

fig3 <- (p3A | p3B) / (p3C | p3D) + plot_layout(heights = c(1.2, 0.9))
ggsave("results/phase3/Fig3_Axis2_Site_Disentanglement_and_RegionalLN.pdf", fig3, width = 16, height = 11.2)
ggsave("results/phase3/Fig3_Axis2_Site_Disentanglement_and_RegionalLN.png", fig3, width = 16, height = 11.2, dpi = 300)
message("\n[DONE] Phase 3B Axis 2 (Site Disentanglement, Within-MCD, Regional LN & Drift Audit) complete!")
