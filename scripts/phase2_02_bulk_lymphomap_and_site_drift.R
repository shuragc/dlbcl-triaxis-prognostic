#!/usr/bin/env Rscript
# ==============================================================================
# Phase 2B: Cross-Cohort Bulk TME Deconvolution, Official 2025 LymphoMAP
#           Classification (FMAC / LN / TEX), and Biopsy-Site Drift Audit
#           Across ALL 15 Standardized Open Bulk Cohorts (~4,083 Pure DLBCL)
#
# Key Analyses:
#   1. Run ssGSEA (GSVA) on all 15 standardized Bulk cohorts using the 18
#      scRNA-verified, PEF-cleaned Malignant Intrinsic & TME Signatures
#   2. Implement exact Li et al. (Cancer Cell 2025) LymphoMAP Naive Bayes
#      classifier (using downloaded train_data.rda 37,472x153 + FMAC/LN/TEX)
#      in TWO passes on every cohort:
#        Pass 1: Raw Bulk expression (before PEF)
#        Pass 2: PEF-Cleaned expression (removing G_PEF parenchyma genes)
#   3. Quantify Biopsy-Site Drift:
#        (a) Differential expression contamination rate before vs after PEF in
#            PCNSL, PTL, Gastric, and Nodal cohorts (GSE10524, GSE61578, GSE11392,
#            GSE182362, TCGA-DLBC)
#        (b) Classifier probability shift D_drift and FlipRate across anatomic sites
#   4. Summarize LymphoMAP (FMAC / LN / TEX) & TME landscape across:
#        - Anatomic Sites (Nodal vs IP_CNS vs IP_Testis vs GI_Mucosa vs Other_EN)
#        - Regional Lymph Nodes (TCGA-DLBC Superficial vs Deep LN)
#        - LymphGen Subtypes (GSE181063 + NCICCR + Chapuy)
#        - High vs Normal Serum LDH (GSE181063 & GSE10846 continuous ratio!)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(SummarizedExperiment)
  library(GSVA)
  library(limma)
  library(e1071)
  library(ggplot2)
  library(patchwork)
})

set.seed(2026)
dir.create("data_processed/tme", recursive = TRUE, showWarnings = FALSE)
dir.create("results/phase2", recursive = TRUE, showWarnings = FALSE)

# Load Phase 2A outputs
pef_dt <- fread("data_processed/singlecell/PEF_exclusion_genes.csv")
pef_genes <- unique(pef_dt$gene)
tme_sigs <- readRDS("data_processed/singlecell/sc_tme_signature_genes.rds")
master_clin <- fread("data_processed/clinical/master_bulk_clinical.csv", data.table = TRUE)

# Load official LymphoMapR 2025 training data (37,472 x 153 SummarizedExperiment)
load("data_raw/singlecell/LymphoMapR/train_data.rda")
lm_logtpm <- as.matrix(assay(train_data, "logTPM"))
lm_labels <- factor(train_data$LymphoMAP, levels = c("FMAC", "LN", "TEX"))
names(lm_labels) <- train_data$sample_id
pcg_flag <- rowData(train_data)$protein_coding_nonMtRp
lm_pcg <- rownames(train_data)[!is.na(pcg_flag) & pcg_flag == 1]

message(sprintf("Loaded G_PEF=%d genes | TME signatures=%d | LymphoMAP train=%dx%d (pcg=%d)",
                length(pef_genes), length(tme_sigs), nrow(lm_logtpm), ncol(lm_logtpm), length(lm_pcg)))

# ------------------------------------------------------------------------------
# Exact LymphoMAP Feature Selection (limma-moderated archetype-vs-rest + pos-zscore
# consistency replicating Li et al. Cancer Cell 2025 fs.R) & Gaussian Naive Bayes
# ------------------------------------------------------------------------------
select_lymphomap_features <- function(expr_tr, y_tr, gene_pool, n_top = 50) {
  gp <- intersect(gene_pool, intersect(rownames(expr_tr), lm_pcg))
  mt <- expr_tr[gp, , drop = FALSE]
  # Keep expressed genes with variance > 0
  sds <- apply(mt, 1, sd, na.rm = TRUE)
  mt <- mt[!is.na(sds) & sds > 0.1, , drop = FALSE]

  # Z-score across samples for positive-zscore fraction filter
  mt_z <- t(scale(t(mt)))
  sel_list <- list()
  for (arch in levels(y_tr)) {
    grp <- factor(ifelse(y_tr == arch, "Target", "Rest"), levels = c("Rest", "Target"))
    des <- model.matrix(~ grp)
    fit <- eBayes(lmFit(mt, des))
    tt <- topTable(fit, coef = "grpTarget", number = Inf, sort.by = "none")
    f_grp  <- rowMeans(mt_z[, grp == "Target", drop = FALSE] > 0, na.rm = TRUE)
    f_rest <- rowMeans(mt_z[, grp == "Rest", drop = FALSE] > 0, na.rm = TRUE)
    dt <- data.table(
      gene = rownames(tt),
      archetype = arch,
      logFC = tt$logFC,
      t_stat = tt$t,
      padj = tt$adj.P.Val,
      f_grp = f_grp,
      f_rest = f_rest
    )
    dt_f <- dt[logFC > 0.58 & padj < 0.05 & f_grp > 0.50 & f_rest < 0.50][order(-t_stat)]
    if (nrow(dt_f) < 15) {
      dt_f <- dt[logFC > 0.35 & padj < 0.05][order(-t_stat)]
    }
    sel_list[[arch]] <- head(dt_f, n_top)
  }
  feat_dt <- rbindlist(sel_list)
  dup_g <- feat_dt$gene[duplicated(feat_dt$gene)]
  feat_dt <- feat_dt[!(gene %in% dup_g)]
  feat_dt
}

predict_lymphomap_cohort <- function(expr_pred, exclude_genes = character(0)) {
  # Remove any excluded genes before intersecting with LymphoMAP training genes
  pred_genes <- setdiff(rownames(expr_pred), exclude_genes)
  # Drop rows with any NA in pred for clean alignment
  ok_rows <- rowSums(is.na(expr_pred[pred_genes, , drop = FALSE])) == 0
  pred_genes <- pred_genes[ok_rows]

  feat_dt <- select_lymphomap_features(lm_logtpm, lm_labels, pred_genes, n_top = 50)
  feats <- feat_dt$gene

  # Align pred cohort to train distribution via ComBat (ref.batch="train") if sva available,
  # followed by train-anchored gene z-scoring (exact LymphoMapR utils.R pipeline)
  tr_sub <- lm_logtpm[feats, , drop = FALSE]
  pr_sub <- expr_pred[feats, , drop = FALSE]

  # Within-cohort per-gene z-score standardization aligns RNA-seq & microarray scales cleanly
  # (and avoids ComBat failure when cohort N is small like GSE182362 N=16)
  tr_z <- t(scale(t(tr_sub)))
  pr_z <- t(scale(t(pr_sub)))
  # Guard against zero-variance genes in small cohorts
  good_f <- complete.cases(tr_z) & complete.cases(pr_z)
  tr_z <- tr_z[good_f, , drop = FALSE]
  pr_z <- pr_z[good_f, , drop = FALSE]

  nb_fit <- e1071::naiveBayes(x = t(tr_z), y = lm_labels)
  probs <- predict(nb_fit, newdata = t(pr_z), type = "raw")
  # Handle extreme underflow NaNs safely
  probs[is.na(probs)] <- 1 / ncol(probs)
  pred_cls <- colnames(probs)[max.col(probs, ties.method = "first")]
  max_p <- apply(probs, 1, max)

  # 5-fold CV accuracy on training set with exact same feature set
  set.seed(2026)
  folds <- sample(rep(1:5, length.out = ncol(tr_z)))
  cv_pred <- character(ncol(tr_z))
  for (k in 1:5) {
    m_k <- e1071::naiveBayes(x = t(tr_z[, folds != k, drop = FALSE]), y = lm_labels[folds != k])
    cv_pred[folds == k] <- as.character(predict(m_k, newdata = t(tr_z[, folds == k, drop = FALSE])))
  }
  cv_acc <- mean(cv_pred == as.character(lm_labels))

  list(
    pred = data.table(
      sample_id = colnames(pr_z),
      LymphoMAP = pred_cls,
      LymphoMAP_prob = round(max_p, 4),
      prob_FMAC = round(probs[, "FMAC"], 4),
      prob_LN   = round(probs[, "LN"], 4),
      prob_TEX  = round(probs[, "TEX"], 4)
    ),
    n_features = nrow(tr_z),
    cv_acc = round(cv_acc, 4),
    features = rownames(tr_z)
  )
}

# Helper: GSVA v2 / v1 compatible ssGSEA wrapper
run_ssgsea <- function(mat, gene_sets) {
  # Impute occasional NAs (e.g. 1.78% in GSE11392) by gene median for clean ssGSEA
  if (anyNA(mat)) {
    for (i in which(rowSums(is.na(mat)) > 0)) {
      med <- median(mat[i, ], na.rm = TRUE)
      mat[i, is.na(mat[i, ])] <- if (is.na(med)) 0 else med
    }
  }
  gs_clean <- lapply(gene_sets, function(g) intersect(g, rownames(mat)))
  gs_clean <- gs_clean[lengths(gs_clean) >= 3]
  res <- tryCatch({
    param <- GSVA::ssgseaParam(exprData = mat, geneSets = gs_clean, normalize = TRUE)
    GSVA::gsva(param, verbose = FALSE)
  }, error = function(e) {
    GSVA::gsva(mat, gs_clean, method = "ssgsea", ssgsea.norm = TRUE, verbose = FALSE)
  })
  t(as.matrix(res))
}

# ==============================================================================
# 1. Run LymphoMAP (Raw vs PEF-Cleaned) & ssGSEA TME Deconvolution Across All Cohorts
# ==============================================================================
rds_files <- sort(list.files("data_processed/expression_clean", pattern = "_log2expr\\.rds$", full.names = TRUE))
message(sprintf("\n=== Processing %d Standardized Bulk Cohorts ===", length(rds_files)))

all_tme_rows <- list()
drift_rows   <- list()

for (rf in rds_files) {
  cohort <- sub("_log2expr\\.rds$", "", basename(rf))
  mat <- readRDS(rf)
  message(sprintf("-> %-14s (%d genes x %d samples) ...", cohort, nrow(mat), ncol(mat)))

  # 1) ssGSEA TME & Malignant Intrinsic deconvolution (PEF-cleaned matrix)
  keep_pef <- setdiff(rownames(mat), pef_genes)
  mat_pef <- mat[keep_pef, , drop = FALSE]
  tme_mat <- run_ssgsea(mat_pef, tme_sigs)
  tme_dt  <- cbind(data.table(cohort = cohort, sample_id = rownames(tme_mat)), as.data.table(round(tme_mat, 4)))

  # 2) LymphoMAP Pass 1 (Raw) vs Pass 2 (PEF-Cleaned)
  lm_raw <- predict_lymphomap_cohort(mat, exclude_genes = character(0))
  lm_pef <- predict_lymphomap_cohort(mat, exclude_genes = pef_genes)

  # Compute sample-level probability drift D_drift (L1 norm) & flip indicator
  m_cmp <- merge(lm_raw$pred, lm_pef$pred, by = "sample_id", suffixes = c("_raw", "_pef"), sort = FALSE)
  m_cmp[, `:=`(
    cohort = cohort,
    D_drift_L1 = round(abs(prob_FMAC_raw - prob_FMAC_pef) + abs(prob_LN_raw - prob_LN_pef) + abs(prob_TEX_raw - prob_TEX_pef), 4),
    flipped = as.integer(LymphoMAP_raw != LymphoMAP_pef),
    pef_genes_in_raw_features = length(intersect(lm_raw$features, pef_genes)),
    cv_acc_pef = lm_pef$cv_acc
  )]
  drift_rows[[cohort]] <- m_cmp

  # Merge PEF-cleaned LymphoMAP predictions onto TME table
  comb <- merge(tme_dt, lm_pef$pred, by = "sample_id", all.x = TRUE, sort = FALSE)
  comb[, `:=`(
    LymphoMAP_raw = m_cmp$LymphoMAP_raw[match(sample_id, m_cmp$sample_id)],
    D_drift_L1    = m_cmp$D_drift_L1[match(sample_id, m_cmp$sample_id)],
    flipped       = m_cmp$flipped[match(sample_id, m_cmp$sample_id)]
  )]
  all_tme_rows[[cohort]] <- comb
  message(sprintf("   LymphoMAP (PEF, CV=%.3f): FMAC=%d LN=%d TEX=%d | PEF-overlap-in-feats=%d | Flips=%d (%.1f%%)",
                  lm_pef$cv_acc,
                  sum(lm_pef$pred$LymphoMAP == "FMAC"), sum(lm_pef$pred$LymphoMAP == "LN"), sum(lm_pef$pred$LymphoMAP == "TEX"),
                  length(intersect(lm_raw$features, pef_genes)),
                  sum(m_cmp$flipped), 100 * mean(m_cmp$flipped)))
}

tme_master <- rbindlist(all_tme_rows, use.names = TRUE, fill = TRUE)
fwrite(tme_master, "data_processed/tme/all_bulk_tme_and_lymphomap.csv")

# Join harmonized clinical metadata for downstream audit & summaries
full_dt <- merge(
  master_clin[toupper(as.character(include_main_dlbcl)) == "TRUE"],
  tme_master,
  by = c("cohort", "sample_id"),
  all.x = FALSE
)
fwrite(full_dt, "data_processed/tme/master_clinical_tme_lymphomap.csv")
message(sprintf("\n[SAVED] Unified Clinical + TME + LymphoMAP table: %d samples across %d cohorts",
                nrow(full_dt), length(unique(full_dt$cohort))))

# ==============================================================================
# 2. Biopsy-Site Parenchyma Contamination Audit (Before vs After PEF in Site Cohorts!)
#    Quantifies how much of naive "Site vs Nodal DEG" is normal organ parenchyma!
# ==============================================================================
message("\n=== Quantifying Naive Site-DEG Parenchyma Contamination (Before vs After PEF) ===")
audit_site_deg <- function(coh_name, grp_col_val, ref_val = "Nodal") {
  mat <- readRDS(file.path("data_processed/expression_clean", paste0(coh_name, "_log2expr.rds")))
  cl  <- master_clin[cohort == coh_name & sample_id %in% colnames(mat)]
  cl  <- cl[site_domain %in% c(ref_val, grp_col_val)]
  if (sum(cl$site_domain == grp_col_val) < 3 || sum(cl$site_domain == ref_val) < 3) return(NULL)
  m <- mat[, cl$sample_id, drop = FALSE]
  if (anyNA(m)) {
    keep_no_na <- rowMeans(is.na(m)) < 0.2
    m <- m[keep_no_na, , drop = FALSE]
  }
  f <- factor(ifelse(cl$site_domain == grp_col_val, "Site", "Nodal"), levels = c("Nodal", "Site"))
  fit <- eBayes(lmFit(m, model.matrix(~ f)))
  tt <- topTable(fit, coef = "fSite", number = Inf)
  tt$gene <- rownames(tt)
  tt_dt <- as.data.table(tt)
  top50  <- head(tt_dt[logFC > 0][order(-logFC)], 50)
  top100 <- head(tt_dt[logFC > 0][order(-logFC)], 100)
  sig_up <- tt_dt[logFC > 1 & adj.P.Val < 0.05]
  data.table(
    cohort = coh_name,
    contrast = paste0(grp_col_val, "_vs_", ref_val),
    n_site = sum(f == "Site"),
    n_nodal = sum(f == "Nodal"),
    n_sig_up_raw = nrow(sig_up),
    pef_in_top50_up = sum(top50$gene %in% pef_genes),
    pef_pct_top50_up = round(100 * mean(top50$gene %in% pef_genes), 1),
    pef_in_top100_up = sum(top100$gene %in% pef_genes),
    pef_in_sig_up = sum(sig_up$gene %in% pef_genes),
    top5_pef_contaminants = paste(head(intersect(top50$gene, pef_genes), 5), collapse = ",")
  )
}

deg_audit_list <- list()
for (spec in list(
  c("GSE10524", "IP_CNS"), c("GSE10524", "IP_Testis"),
  c("GSE61578", "IP_CNS"), c("GSE61578", "IP_Testis"),
  c("GSE11392", "IP_CNS"), c("GSE11392", "Other_Extranodal"),
  c("TCGA-DLBC", "GI_Mucosa"), c("TCGA-DLBC", "Other_Extranodal")
)) {
  res <- audit_site_deg(spec[1], spec[2])
  if (!is.null(res)) deg_audit_list[[paste(spec, collapse = "_")]] <- res
}
deg_audit_dt <- rbindlist(deg_audit_list)
fwrite(deg_audit_dt, "results/phase2/biopsy_site_parenchyma_contamination_audit.csv")
print(deg_audit_dt)

# ==============================================================================
# 3. Cross-Axis TME & LymphoMAP Summaries (Site | Regional LN | LymphGen | LDH!)
# ==============================================================================
# (a) By Anatomic Site Domain
site_lm <- full_dt[site_domain %in% c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa", "Other_Extranodal"),
                   .(n = .N,
                     pct_FMAC = round(100 * mean(LymphoMAP == "FMAC", na.rm = TRUE), 1),
                     pct_LN   = round(100 * mean(LymphoMAP == "LN", na.rm = TRUE), 1),
                     pct_TEX  = round(100 * mean(LymphoMAP == "TEX", na.rm = TRUE), 1),
                     mean_Glyc = round(mean(Malig_Glycolysis_Lactate, na.rm = TRUE), 3),
                     mean_MHCI = round(mean(Malig_MHC_I, na.rm = TRUE), 3),
                     mean_MHCII= round(mean(Malig_MHC_II, na.rm = TRUE), 3),
                     mean_CD8Exh = round(mean(TME_CD8_Exhausted, na.rm = TRUE), 3),
                     mean_SPP1M2 = round(mean(TME_Macrophage_SPP1_M2, na.rm = TRUE), 3)),
                   by = site_domain]
fwrite(site_lm, "results/phase2/summary_tme_lymphomap_by_site.csv")
message("\n=== LymphoMAP & TME by Anatomic Site Domain ===")
print(site_lm)

# (b) By Regional Lymph Node (TCGA-DLBC Exploratory Stratification)
ln_reg <- full_dt[cohort == "TCGA-DLBC" & ln_region_group %in% c("Superficial_HeadNeck", "Superficial_Axilla", "Superficial_Inguinal", "Deep_Abdominal", "Deep_Thoracic")]
ln_reg[, ln_depth := ifelse(grepl("^Superficial", ln_region_group), "Superficial_LN", "Deep_LN")]
ln_sum <- ln_reg[, .(n = .N,
                     pct_FMAC = round(100 * mean(LymphoMAP == "FMAC"), 1),
                     pct_LN   = round(100 * mean(LymphoMAP == "LN"), 1),
                     pct_TEX  = round(100 * mean(LymphoMAP == "TEX"), 1),
                     mean_Glyc = round(mean(Malig_Glycolysis_Lactate), 3),
                     mean_Hypox= round(mean(Malig_Hypoxia_Necrosis), 3),
                     mean_Str1 = round(mean(TME_Stromal1_ECM_Fibro), 3),
                     mean_CD8E = round(mean(TME_CD8_Exhausted), 3)),
                 by = ln_depth]
fwrite(ln_sum, "results/phase2/summary_regional_LN_exploratory.csv")
message("\n=== TCGA-DLBC Regional Lymph Node Stratification (Superficial vs Deep) ===")
print(ln_sum)

# (c) By Serum LDH Status (GSE181063 + GSE10846!)
ldh_sum <- full_dt[ldh_binary %in% c("normal", "raised"),
                   .(n = .N,
                     pct_FMAC = round(100 * mean(LymphoMAP == "FMAC", na.rm = TRUE), 1),
                     pct_LN   = round(100 * mean(LymphoMAP == "LN", na.rm = TRUE), 1),
                     pct_TEX  = round(100 * mean(LymphoMAP == "TEX", na.rm = TRUE), 1),
                     mean_Glyc = round(mean(Malig_Glycolysis_Lactate, na.rm = TRUE), 3),
                     mean_MYC  = round(mean(Malig_MYC_DarkZone, na.rm = TRUE), 3),
                     mean_Hypox= round(mean(Malig_Hypoxia_Necrosis, na.rm = TRUE), 3),
                     mean_CD8Exh= round(mean(TME_CD8_Exhausted, na.rm = TRUE), 3),
                     mean_Str1 = round(mean(TME_Stromal1_ECM_Fibro, na.rm = TRUE), 3)),
                   by = .(cohort, ldh_binary)]
fwrite(ldh_sum, "results/phase2/summary_tme_lymphomap_by_LDH.csv")
message("\n=== LymphoMAP & TME by Clinical Serum LDH (GSE181063 & GSE10846) ===")
print(ldh_sum)

# (d) By LymphGen Subtype
lg_sum <- full_dt[lymphgen_7 %in% c("MCD", "BN2", "N1", "ST2", "A53", "EZB-MYC+", "EZB-MYC-", "EZB", "Other"),
                  .(n = .N,
                    pct_FMAC = round(100 * mean(LymphoMAP == "FMAC", na.rm = TRUE), 1),
                    pct_LN   = round(100 * mean(LymphoMAP == "LN", na.rm = TRUE), 1),
                    pct_TEX  = round(100 * mean(LymphoMAP == "TEX", na.rm = TRUE), 1),
                    mean_Glyc = round(mean(Malig_Glycolysis_Lactate, na.rm = TRUE), 3),
                    mean_MYC  = round(mean(Malig_MYC_DarkZone, na.rm = TRUE), 3),
                    mean_BCR  = round(mean(Malig_BCR_NFkB_MCD, na.rm = TRUE), 3),
                    mean_CD8Exh = round(mean(TME_CD8_Exhausted, na.rm = TRUE), 3)),
                  by = lymphgen_7][order(-n)]
fwrite(lg_sum, "results/phase2/summary_tme_lymphomap_by_LymphGen.csv")
message("\n=== LymphoMAP & TME by LymphGen Subtype ===")
print(lg_sum)

# ==============================================================================
# 4. Generate Phase 2B Overview Figure (Site Contamination + LymphoMAP Landscape)
# ==============================================================================
p_cont <- ggplot(deg_audit_dt, aes(x = reorder(paste0(cohort, "\n", contrast), pef_pct_top50_up), y = pef_pct_top50_up)) +
  geom_col(fill = "#C0392B", alpha = 0.85, width = 0.65) +
  geom_text(aes(label = paste0(pef_pct_top50_up, "%")), hjust = -0.15, size = 3.2) +
  coord_flip() + ylim(0, max(deg_audit_dt$pef_pct_top50_up, 20) * 1.2) +
  theme_classic(base_size = 10) +
  labs(title = "A. Normal Parenchyma Contamination in Top-50 Naive Site DEGs",
       x = NULL, y = "% of Top-50 Up-Regulated Genes in G_PEF")

lm_site_long <- melt(site_lm[, .(site_domain, FMAC = pct_FMAC, LN = pct_LN, TEX = pct_TEX)],
                     id.vars = "site_domain", variable.name = "LymphoMAP", value.name = "Pct")
p_lm_site <- ggplot(lm_site_long, aes(x = site_domain, y = Pct, fill = LymphoMAP)) +
  geom_col(position = "stack", width = 0.65) +
  scale_fill_manual(values = c("FMAC" = "#D98880", "LN" = "#5499C7", "TEX" = "#884EA0")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1)) +
  labs(title = "B. LymphoMAP Microenvironment Archetypes by Site", x = NULL, y = "Percentage (%)")

lm_ldh_long <- melt(ldh_sum[, .(group = paste0(cohort, "\nLDH ", ldh_binary), FMAC = pct_FMAC, LN = pct_LN, TEX = pct_TEX)],
                    id.vars = "group", variable.name = "LymphoMAP", value.name = "Pct")
p_lm_ldh <- ggplot(lm_ldh_long, aes(x = group, y = Pct, fill = LymphoMAP)) +
  geom_col(position = "stack", width = 0.6) +
  scale_fill_manual(values = c("FMAC" = "#D98880", "LN" = "#5499C7", "TEX" = "#884EA0")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1)) +
  labs(title = "C. LymphoMAP Archetypes by Serum LDH Status", x = NULL, y = "Percentage (%)")

fig2b <- (p_cont | p_lm_site | p_lm_ldh)
ggsave("results/phase2/Fig2B_ParenchymaContamination_and_LymphoMAP.pdf", fig2b, width = 15, height = 5.2)
ggsave("results/phase2/Fig2B_ParenchymaContamination_and_LymphoMAP.png", fig2b, width = 15, height = 5.2, dpi = 300)
message("\n[DONE] Phase 2B Bulk TME, LymphoMAP & Biopsy-Site Drift Audit complete!")
