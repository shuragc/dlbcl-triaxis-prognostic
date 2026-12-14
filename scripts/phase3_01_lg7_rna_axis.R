#!/usr/bin/env Rscript
# ==============================================================================
# Phase 3A (Axis 1): LG7-RNA 7-Dimensional Continuous Genetic Transcriptomic Space
#   - Cross-platform Within-Sample Rank-INT on 15-cohort PEF-cleaned gene universe
#   - 4 Core Classes (MCD, BN2, EZB, ST2): stratified 10-fold CV Elastic-Net on
#     NCICCR-DLBCL (RNA-seq) + GSE181063 (Illumina DASL), plus Cross-Platform
#     Transfer & Held-Out External Validation (CTSP-DLBCL1, TCGA-DLBC, GSE98588)
#   - 294-gene LGsig (2026) discrete 4-class baseline proxy for Phase 4 benchmarking
#   - 3 Orthogonal Axes:
#       (1) g_MYC_DZ (EZB-MYC+ / Dark-Zone / MHG) -> validated on GSE117556 MHG (N=928)
#       (2) g_N1     (NOTCH1 / Memory-B / KLF2)   -> validated on GSE98588 + CTSP + TCGA
#       (3) g_A53    (Aneuploidy / CIN / TP53)    -> validated on GSE98588 (A53 & C2),
#                    CTSP-DLBCL1, AND TCGA-DLBC open 47 MAFs + 174 ASCAT CNVs (FGA/TP53!)
#   - DNA-Other biological reclassification audit (COO, LymphoMAP, OS survival)
#   - Full projection across all 15 cohorts (N=4,083 pure DLBCL) + Figure 2
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(glmnet)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

set.seed(2026)
dir.create("data_processed/triaxis", recursive = TRUE, showWarnings = FALSE)
dir.create("results/phase3", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Helper Functions (Exact Base-R AUROC, Rank-INT, Stratified Folds)
# ------------------------------------------------------------------------------
calc_auroc <- function(scores, binary_y) {
  ok <- !is.na(scores) & !is.na(binary_y)
  s <- as.numeric(scores[ok])
  y <- as.integer(binary_y[ok])
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (n1 < 2 || n0 < 2) return(NA_real_)
  r <- rank(s, ties.method = "average")
  (sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * as.numeric(n0))
}

calc_auroc_ci <- function(scores, binary_y, n_boot = 500) {
  ok <- !is.na(scores) & !is.na(binary_y)
  s <- as.numeric(scores[ok]); y <- as.integer(binary_y[ok])
  auc0 <- calc_auroc(s, y)
  if (is.na(auc0)) return(c(auc = NA_real_, lo = NA_real_, hi = NA_real_))
  set.seed(2026)
  idx1 <- which(y == 1L); idx0 <- which(y == 0L)
  bvals <- replicate(n_boot, {
    i1 <- sample(idx1, length(idx1), replace = TRUE)
    i0 <- sample(idx0, length(idx0), replace = TRUE)
    calc_auroc(c(s[i1], s[i0]), c(rep(1L, length(i1)), rep(0L, length(i0))))
  })
  qs <- quantile(bvals, c(0.025, 0.975), na.rm = TRUE)
  c(auc = round(auc0, 4), lo = round(qs[1], 4), hi = round(qs[2], 4))
}

rank_int_matrix <- function(mat) {
  # Impute occasional NAs by row median before within-sample Rank-INT
  if (anyNA(mat)) {
    na_rows <- which(rowSums(is.na(mat)) > 0)
    for (i in na_rows) {
      med <- median(mat[i, ], na.rm = TRUE)
      mat[i, is.na(mat[i, ])] <- if (is.na(med)) 0 else med
    }
  }
  p <- nrow(mat)
  res <- apply(mat, 2, function(col) {
    qnorm((rank(col, ties.method = "average") - 0.5) / p)
  })
  rownames(res) <- rownames(mat)
  colnames(res) <- colnames(mat)
  res
}

make_stratified_folds <- function(strata, K = 10, seed = 2026) {
  set.seed(seed)
  folds <- integer(length(strata))
  for (st in unique(strata)) {
    idx <- which(strata == st)
    folds[idx] <- sample(rep(1:K, length.out = length(idx)))
  }
  folds
}

# ==============================================================================
# 1. Load Master Clinical + All 15 Expression Matrices & Build PEF-Cleaned
#    Common Cross-Platform Rank-INT Universe
# ==============================================================================
message("=== [1/6] Loading 15 Standardized Cohorts & Computing PEF-Cleaned Within-Sample Rank-INT ===")
master <- fread("data_processed/tme/master_clinical_tme_lymphomap.csv", data.table = TRUE)
pef_genes <- unique(fread("data_processed/singlecell/PEF_exclusion_genes.csv")$gene)

rds_files <- sort(list.files("data_processed/expression_clean", pattern = "_log2expr\\.rds$", full.names = TRUE))
cohorts <- sub("_log2expr\\.rds$", "", basename(rds_files))

raw_mats <- list()
for (i in seq_along(rds_files)) {
  raw_mats[[cohorts[i]]] <- readRDS(rds_files[i])
}

common_genes <- setdiff(Reduce(intersect, lapply(raw_mats, rownames)), pef_genes)
message(sprintf("  15-cohort PEF-cleaned common HGNC gene universe: %d genes (excluded %d G_PEF)",
                length(common_genes), length(pef_genes)))

# Compute Within-Sample Rank-INT independently per sample across all 15 cohorts
rint_mats <- list()
for (coh in cohorts) {
  m <- raw_mats[[coh]][common_genes, , drop = FALSE]
  rint_mats[[coh]] <- rank_int_matrix(m)
}
rm(raw_mats); gc()

# Helper to pull matrix for a subset of master rows (samples as rows, genes as cols)
get_X <- function(dt_sub, gene_subset = common_genes) {
  # Build in exact row order of dt_sub
  n <- nrow(dt_sub)
  X <- matrix(NA_real_, nrow = n, ncol = length(gene_subset),
              dimnames = list(paste0(dt_sub$cohort, "::", dt_sub$sample_id), gene_subset))
  for (coh in unique(dt_sub$cohort)) {
    idx <- which(dt_sub$cohort == coh)
    sids <- dt_sub$sample_id[idx]
    X[idx, ] <- t(rint_mats[[coh]][gene_subset, sids, drop = FALSE])
  }
  X
}

# Pre-compute cross-platform gene standardization helper:
# Standardize each gene using pooled training mean/sd (pure single-sample inference at test time!)
scale_with_ref <- function(X_tr, X_te = NULL) {
  mu <- colMeans(X_tr, na.rm = TRUE)
  sdv <- apply(X_tr, 2, sd, na.rm = TRUE)
  sdv[is.na(sdv) | sdv < 1e-6] <- 1
  X_tr_s <- sweep(sweep(X_tr, 2, mu, "-"), 2, sdv, "/")
  if (is.null(X_te)) return(list(tr = X_tr_s, mu = mu, sd = sdv))
  X_te_s <- sweep(sweep(X_te, 2, mu, "-"), 2, sdv, "/")
  list(tr = X_tr_s, te = X_te_s, mu = mu, sd = sdv)
}

# ==============================================================================
# 2. Extract TCGA-DLBC Open Genomics (47 Masked MAFs + 174 ASCAT Gene-Level CNVs)
#    for Direct Biological Validation of A53 (FGA + TP53) & Core Subtypes
# ==============================================================================
message("\n=== [2/6] Parsing TCGA-DLBC Open 47 Masked MAFs & 174 ASCAT Gene-Level CNVs ===")
parse_json_manifest <- function(jpath) {
  # Parse simple GDC JSON list of flat dicts using base R regex (zero extra package needed!)
  txt <- paste(readLines(jpath, warn = FALSE), collapse = "\n")
  blocks <- strsplit(txt, "\\{")[[1]][-1]
  rows <- lapply(blocks, function(b) {
    get_f <- function(key) {
      m <- regmatches(b, regexpr(paste0('"', key, '"\\s*:\\s*"[^"]*"'), b))
      if (length(m) == 0 || m == "") return(NA_character_)
      sub(paste0('"', key, '"\\s*:\\s*"([^"]*)"'), "\\1", m)
    }
    data.table(
      file_id = get_f("file_id"),
      file_name = get_f("file_name"),
      case_submitter_id = get_f("case_submitter_id"),
      sample_submitter_id = get_f("sample_submitter_id"),
      sample_type = get_f("sample_type"),
      workflow_type = get_f("workflow_type")
    )
  })
  rbindlist(rows)
}

maf_man <- parse_json_manifest("data_raw/gdc/TCGA-DLBC_genomics/TCGA-DLBC_open_maf_manifest.json")
cnv_man <- parse_json_manifest("data_raw/gdc/TCGA-DLBC_genomics/TCGA-DLBC_open_cnv_gene_manifest.json")

# 2A. Parse TCGA MAFs for canonical DLBCL driver mutations
driver_genes <- c("TP53", "MYD88", "CD79B", "EZH2", "BCL2", "NOTCH1", "NOTCH2",
                  "SGK1", "SOCS1", "KMT2D", "CREBBP", "BCL6", "B2M", "CD58", "TNFAIP3", "PIM1")
maf_mut_list <- list()
for (i in seq_len(nrow(maf_man))) {
  cid <- maf_man$case_submitter_id[i]
  fpath <- file.path("data_raw/gdc/TCGA-DLBC_genomics/open_maf", maf_man$file_name[i])
  if (!file.exists(fpath)) next
  mdt <- tryCatch(
    fread(fpath, skip = "Hugo_Symbol", select = c("Hugo_Symbol", "Variant_Classification"), showProgress = FALSE),
    error = function(e) NULL
  )
  if (is.null(mdt) || nrow(mdt) == 0) next
  nonsyn <- mdt[!(Variant_Classification %in% c("Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "IGR", "RNA"))]
  hit_g <- unique(intersect(nonsyn$Hugo_Symbol, driver_genes))
  row_dt <- data.table(sample_id = cid, n_nonsyn_total = nrow(nonsyn))
  for (g in driver_genes) row_dt[[paste0("mut_", g)]] <- as.integer(g %in% hit_g)
  maf_mut_list[[cid]] <- row_dt
}
tcga_maf_dt <- rbindlist(maf_mut_list, use.names = TRUE, fill = TRUE)
message(sprintf("  Parsed TCGA-DLBC MAFs: %d cases | TP53 mut=%d | MYD88=%d | EZH2=%d | NOTCH1=%d | SGK1=%d",
                nrow(tcga_maf_dt), sum(tcga_maf_dt$mut_TP53), sum(tcga_maf_dt$mut_MYD88),
                sum(tcga_maf_dt$mut_EZH2), sum(tcga_maf_dt$mut_NOTCH1), sum(tcga_maf_dt$mut_SGK1)))

# 2B. Parse TCGA ASCAT Gene-Level CNVs (prefer ASCAT3 > ASCAT2 > ASCAT per case)
cnv_man[, wf_rank := fcase(workflow_type == "ASCAT3", 1L, workflow_type == "ASCAT2", 2L, default = 3L)]
cnv_best <- cnv_man[order(case_submitter_id, wf_rank)][!duplicated(case_submitter_id)]
cnv_rows <- list()
for (i in seq_len(nrow(cnv_best))) {
  cid <- cnv_best$case_submitter_id[i]
  fpath <- file.path("data_raw/gdc/TCGA-DLBC_genomics/open_cnv_gene", cnv_best$file_name[i])
  if (!file.exists(fpath)) next
  cdt <- tryCatch(
    fread(fpath, select = c("gene_name", "chromosome", "copy_number", "min_copy_number"), showProgress = FALSE),
    error = function(e) NULL
  )
  if (is.null(cdt) || nrow(cdt) == 0) next
  auto <- cdt[chromosome %in% paste0("chr", 1:22) & !is.na(copy_number)]
  if (nrow(auto) < 1000) next
  ploidy <- median(auto$copy_number, na.rm = TRUE)
  fga <- mean(abs(auto$copy_number - ploidy) >= 1, na.rm = TRUE)
  fga_highamp <- mean(auto$copy_number >= ploidy + 2 | auto$copy_number == 0, na.rm = TRUE)
  tp53_r <- auto[gene_name == "TP53"]
  tp53_del <- if (nrow(tp53_r) > 0) as.integer(any(tp53_r$copy_number < ploidy | tp53_r$min_copy_number == 0, na.rm = TRUE)) else NA_integer_
  cdkn2a_r <- auto[gene_name == "CDKN2A"]
  cdkn2a_del <- if (nrow(cdkn2a_r) > 0) as.integer(any(cdkn2a_r$copy_number < ploidy | cdkn2a_r$min_copy_number == 0, na.rm = TRUE)) else NA_integer_
  cnv_rows[[cid]] <- data.table(
    sample_id = cid,
    ascat_wf = cnv_best$workflow_type[i],
    ploidy = ploidy,
    FGA = round(fga, 4),
    FGA_extreme = round(fga_highamp, 4),
    del_TP53 = tp53_del,
    del_CDKN2A = cdkn2a_del
  )
}
tcga_cnv_dt <- rbindlist(cnv_rows, use.names = TRUE, fill = TRUE)
tcga_genom <- merge(tcga_maf_dt, tcga_cnv_dt, by = "sample_id", all = TRUE)
tcga_genom[, TP53_biallelic_or_alt := as.integer(
  (!is.na(mut_TP53) & mut_TP53 == 1L) | (!is.na(del_TP53) & del_TP53 == 1L)
)]
message(sprintf("  Parsed TCGA-DLBC ASCAT CNVs: %d cases | Median FGA=%.3f (IQR %.3f-%.3f) | TP53 alt(mut/del)=%d",
                nrow(tcga_cnv_dt), median(tcga_cnv_dt$FGA, na.rm = TRUE),
                quantile(tcga_cnv_dt$FGA, 0.25, na.rm = TRUE), quantile(tcga_cnv_dt$FGA, 0.75, na.rm = TRUE),
                sum(tcga_genom$TP53_biallelic_or_alt == 1L, na.rm = TRUE)))

# ==============================================================================
# 3. Axis 1A: 4-Core LymphGen Multinomial Elastic-Net (MCD, BN2, EZB, ST2)
#    Training Anchors: NCICCR-DLBCL (RNA-seq) + GSE181063 (Illumina DASL)
#    Strict Held-Out External Validation: CTSP-DLBCL1, TCGA-DLBC, GSE98588
# ==============================================================================
message("\n=== [3/6] Training 4-Core LymphGen Elastic-Net (MCD, BN2, EZB, ST2) ===")
core_classes <- c("MCD", "BN2", "EZB", "ST2")
master[, lg_core := fcase(
  lymphgen_7 == "MCD", "MCD",
  lymphgen_7 == "BN2", "BN2",
  lymphgen_7 %in% c("EZB", "EZB-MYC-", "EZB-MYC+"), "EZB",
  lymphgen_7 == "ST2", "ST2",
  default = NA_character_
)]

tr_core_dt <- master[cohort %in% c("NCICCR-DLBCL", "GSE181063") & lg_core %in% core_classes]
ext_core_dt <- master[cohort %in% c("CTSP-DLBCL1", "TCGA-DLBC", "GSE98588") & lg_core %in% core_classes]
message("  Training 4-core breakdown:")
print(table(tr_core_dt$cohort, tr_core_dt$lg_core))
message("  Held-out External 4-core breakdown:")
print(table(ext_core_dt$cohort, ext_core_dt$lg_core))

X_tr_raw <- get_X(tr_core_dt)
y_tr     <- factor(tr_core_dt$lg_core, levels = core_classes)
sc_core  <- scale_with_ref(X_tr_raw)
X_tr     <- sc_core$tr

# Cohort x Class inverse-frequency balancing weights (equal weight per class AND per platform!)
strata_cc <- paste0(tr_core_dt$cohort, "_", tr_core_dt$lg_core)
tab_cc <- table(strata_cc)
w_tr <- as.numeric(nrow(tr_core_dt) / (length(tab_cc) * tab_cc[strata_cc]))
w_tr <- w_tr / mean(w_tr)

# 10-fold Stratified CV across alpha grid {0.2, 0.5, 0.8}
folds_core <- make_stratified_folds(strata_cc, K = 10, seed = 2026)
alpha_grid <- c(0.2, 0.5, 0.8)
cv_fits <- list()
best_alpha <- NA_real_
best_cvm   <- Inf

for (a in alpha_grid) {
  set.seed(2026)
  fit_a <- cv.glmnet(
    x = X_tr, y = y_tr,
    family = "multinomial",
    type.multinomial = "ungrouped",
    alpha = a,
    weights = w_tr,
    foldid = folds_core,
    keep = TRUE,
    standardize = FALSE
  )
  cvm_min <- min(fit_a$cvm)
  # Extract OOF probabilities at lambda.min
  idx_lam <- which.min(fit_a$cvm)
  oof_lp <- fit_a$fit.preval[, , idx_lam]
  # Softmax on OOF linear predictors
  oof_exp <- exp(oof_lp - apply(oof_lp, 1, max))
  oof_prob <- oof_exp / rowSums(oof_exp)
  colnames(oof_prob) <- core_classes
  aucs <- sapply(core_classes, function(cl) calc_auroc(oof_prob[, cl], as.integer(y_tr == cl)))
  message(sprintf("  alpha=%.1f | min CV-deviance=%.4f | OOF Macro-AUROC=%.4f (%s)",
                  a, cvm_min, mean(aucs),
                  paste(sprintf("%s=%.3f", core_classes, aucs), collapse = " ")))
  cv_fits[[as.character(a)]] <- list(fit = fit_a, cvm = cvm_min, oof_prob = oof_prob, aucs = aucs)
  if (cvm_min < best_cvm) {
    best_cvm <- cvm_min
    best_alpha <- a
  }
}

best_core <- cv_fits[[as.character(best_alpha)]]
fit_core  <- best_core$fit
oof_prob  <- best_core$oof_prob
message(sprintf("  [SELECTED] Best 4-Core Elastic-Net: alpha=%.1f, lambda.min=%.5f, OOF Macro-AUROC=%.4f",
                best_alpha, fit_core$lambda.min, mean(best_core$aucs)))

# Count nonzero features selected in final 4-core model
coefs_core <- coef(fit_core, s = "lambda.min")
nz_core_genes <- unique(unlist(lapply(coefs_core, function(cm) {
  v <- as.numeric(cm)[-1]; rownames(cm)[-1][abs(v) > 1e-8]
})))
message(sprintf("  Non-zero genes in 4-Core LG7-RNA model: %d genes", length(nz_core_genes)))

# Benchmark Cross-Platform Transfer:
# (1) Train ONLY on NCICCR (RNA-seq) -> Test on GSE181063 (Illumina DASL)
# (2) Train ONLY on GSE181063 (DASL) -> Test on NCICCR (RNA-seq)
run_transfer_test <- function(train_coh, test_coh) {
  d_tr <- tr_core_dt[cohort == train_coh]
  d_te <- tr_core_dt[cohort == test_coh]
  X1 <- get_X(d_tr); X2 <- get_X(d_te)
  sc12 <- scale_with_ref(X1, X2)
  y1 <- factor(d_tr$lg_core, levels = core_classes)
  y2 <- factor(d_te$lg_core, levels = core_classes)
  tab1 <- table(y1); w1 <- as.numeric(nrow(d_tr) / (4 * tab1[y1]))
  set.seed(2026)
  f12 <- cv.glmnet(sc12$tr, y1, family = "multinomial", alpha = best_alpha, weights = w1, nfolds = 5, standardize = FALSE)
  pr2 <- predict(f12, newx = sc12$te, s = "lambda.min", type = "response")[, , 1]
  aucs <- sapply(core_classes, function(cl) calc_auroc(pr2[, cl], as.integer(y2 == cl)))
  data.table(
    eval_set = paste0("Transfer_", train_coh, "_to_", test_coh),
    n = nrow(d_te),
    AUC_MCD = round(aucs["MCD"], 4), AUC_BN2 = round(aucs["BN2"], 4),
    AUC_EZB = round(aucs["EZB"], 4), AUC_ST2 = round(aucs["ST2"], 4),
    Macro_AUC = round(mean(aucs), 4)
  )
}
trf_nci_to_hmrn <- run_transfer_test("NCICCR-DLBCL", "GSE181063")
trf_hmrn_to_nci <- run_transfer_test("GSE181063", "NCICCR-DLBCL")

# Evaluate Held-Out External Cohorts (CTSP-DLBCL1, TCGA-DLBC, GSE98588)
eval_rows <- list(
  data.table(
    eval_set = "Train_10fold_OOF_Pooled",
    n = nrow(tr_core_dt),
    AUC_MCD = round(best_core$aucs["MCD"], 4), AUC_BN2 = round(best_core$aucs["BN2"], 4),
    AUC_EZB = round(best_core$aucs["EZB"], 4), AUC_ST2 = round(best_core$aucs["ST2"], 4),
    Macro_AUC = round(mean(best_core$aucs), 4)
  ),
  trf_nci_to_hmrn,
  trf_hmrn_to_nci
)

# Predict on held-out external cohorts
X_ext_s <- scale_with_ref(X_tr_raw, get_X(ext_core_dt))$te
pr_ext  <- predict(fit_core, newx = X_ext_s, s = "lambda.min", type = "response")[, , 1]
# Pooled external + per-cohort external
aucs_ext_all <- sapply(core_classes, function(cl) calc_auroc(pr_ext[, cl], as.integer(ext_core_dt$lg_core == cl)))
eval_rows[["ext_all"]] <- data.table(
  eval_set = "HeldOut_External_Pooled_(CTSP+TCGA+GSE98588)",
  n = nrow(ext_core_dt),
  AUC_MCD = round(aucs_ext_all["MCD"], 4), AUC_BN2 = round(aucs_ext_all["BN2"], 4),
  AUC_EZB = round(aucs_ext_all["EZB"], 4), AUC_ST2 = round(aucs_ext_all["ST2"], 4),
  Macro_AUC = round(mean(aucs_ext_all, na.rm = TRUE), 4)
)
for (ec in c("CTSP-DLBCL1", "TCGA-DLBC", "GSE98588")) {
  ii <- which(ext_core_dt$cohort == ec)
  aucs_c <- sapply(core_classes, function(cl) calc_auroc(pr_ext[ii, cl], as.integer(ext_core_dt$lg_core[ii] == cl)))
  eval_rows[[ec]] <- data.table(
    eval_set = paste0("HeldOut_", ec),
    n = length(ii),
    AUC_MCD = round(aucs_c["MCD"], 4), AUC_BN2 = round(aucs_c["BN2"], 4),
    AUC_EZB = round(aucs_c["EZB"], 4), AUC_ST2 = round(aucs_c["ST2"], 4),
    Macro_AUC = round(mean(aucs_c, na.rm = TRUE), 4)
  )
}
core_eval_dt <- rbindlist(eval_rows)
message("\n  === 4-Core LG7-RNA Performance Summary ===")
print(core_eval_dt)

# Build 294-gene LGsig (2026) discrete 4-class baseline proxy (top 294 genes by L2 coef magnitude)
coef_mat_4 <- do.call(cbind, lapply(coefs_core, function(cm) as.numeric(cm)[-1]))
rownames(coef_mat_4) <- rownames(coefs_core[[1]])[-1]
gene_imp <- apply(abs(coef_mat_4), 1, max)
# If fewer than 294 nonzero genes, fill up to 294 using ANOVA F-stat on training set
if (sum(gene_imp > 0) >= 294) {
  lgsig_294_genes <- names(sort(gene_imp, decreasing = TRUE))[1:294]
} else {
  nz_g <- names(gene_imp)[gene_imp > 0]
  rem_g <- setdiff(common_genes, nz_g)
  f_rem <- apply(X_tr[, rem_g, drop = FALSE], 2, function(v) {
    mns <- tapply(v, y_tr, mean); var(mns)
  })
  lgsig_294_genes <- c(nz_g, names(sort(f_rem, decreasing = TRUE))[1:(294 - length(nz_g))])
}
set.seed(2026)
fit_lgsig294 <- cv.glmnet(
  x = X_tr[, lgsig_294_genes, drop = FALSE], y = y_tr,
  family = "multinomial", alpha = 0.05, weights = w_tr,
  foldid = folds_core, standardize = FALSE
)

# ==============================================================================
# 4. Axis 1B: 3 Orthogonal Axes (g_MYC_DZ, g_N1, g_A53) Completing All 7 Subtypes
# ==============================================================================
message("\n=== [4/6] Training 3 Orthogonal Axes: g_MYC_DZ, g_N1, g_A53 ===")
orth_eval_rows <- list()

# --- (4.1) g_MYC_DZ (EZB-MYC+ / Dark-Zone / MHG Axis) ---
# Train on NCICCR (EZB-MYC+ & Dbl.Hit POS vs EZB-MYC- & GCB Dbl.Hit NEG) +
#          GSE181063 (EZB-MYC+ & MHG vs EZB-MYC- & GCB non-MHG)
tr_myc_dt <- master[
  (cohort == "NCICCR-DLBCL" & (lymphgen_7 == "EZB-MYC+" | dbl_hit_call == "POS" | lymphgen_7 == "EZB-MYC-" | (coo == "GCB" & dbl_hit_call == "NEG"))) |
  (cohort == "GSE181063" & (lymphgen_7 == "EZB-MYC+" | coo == "MHG" | lymphgen_7 == "EZB-MYC-" | coo == "GCB"))
]
tr_myc_dt[, y_myc := as.integer(lymphgen_7 == "EZB-MYC+" | dbl_hit_call == "POS" | coo == "MHG")]
message(sprintf("  g_MYC_DZ training: %d POS vs %d NEG (across NCICCR + GSE181063)",
                sum(tr_myc_dt$y_myc == 1L), sum(tr_myc_dt$y_myc == 0L)))

X_myc_raw <- get_X(tr_myc_dt)
sc_myc    <- scale_with_ref(X_myc_raw)
w_myc     <- ifelse(tr_myc_dt$y_myc == 1L, nrow(tr_myc_dt) / (2 * sum(tr_myc_dt$y_myc == 1L)),
                                           nrow(tr_myc_dt) / (2 * sum(tr_myc_dt$y_myc == 0L)))
folds_myc <- make_stratified_folds(paste0(tr_myc_dt$cohort, "_", tr_myc_dt$y_myc), K = 10, seed = 2026)
set.seed(2026)
fit_myc <- cv.glmnet(sc_myc$tr, tr_myc_dt$y_myc, family = "binomial", alpha = 0.3,
                     weights = w_myc, foldid = folds_myc, keep = TRUE, standardize = FALSE)
oof_myc <- fit_myc$fit.preval[, which.min(fit_myc$cvm)]
ci_myc_oof <- calc_auroc_ci(oof_myc, tr_myc_dt$y_myc)

# External validation 1: GSE117556 MHG (N=928 completely unseen!)
g117_dt <- master[cohort == "GSE117556" & coo %in% c("MHG", "GCB", "ABC", "UNC")]
X_g117_s <- scale_with_ref(X_myc_raw, get_X(g117_dt))$te
pred_g117_myc <- as.numeric(predict(fit_myc, newx = X_g117_s, s = "lambda.min", type = "link"))
ci_myc_g117_all <- calc_auroc_ci(pred_g117_myc, as.integer(g117_dt$coo == "MHG"))
idx_gcb_mhg <- which(g117_dt$coo %in% c("MHG", "GCB"))
ci_myc_g117_gcb <- calc_auroc_ci(pred_g117_myc[idx_gcb_mhg], as.integer(g117_dt$coo[idx_gcb_mhg] == "MHG"))

# External validation 2: TCGA + CTSP Dbl.Hit POS / EZB-MYC+
ext_dh_dt <- master[cohort %in% c("TCGA-DLBC", "CTSP-DLBCL1") & (dbl_hit_call %in% c("POS", "NEG") | lymphgen_7 %in% c("EZB-MYC+", "EZB-MYC-"))]
X_dh_s <- scale_with_ref(X_myc_raw, get_X(ext_dh_dt))$te
pred_dh <- as.numeric(predict(fit_myc, newx = X_dh_s, s = "lambda.min", type = "link"))
ci_myc_dh <- calc_auroc_ci(pred_dh, as.integer(ext_dh_dt$dbl_hit_call == "POS" | ext_dh_dt$lymphgen_7 == "EZB-MYC+"))

orth_eval_rows[["MYC_oof"]]  <- data.table(axis = "g_MYC_DZ", eval_set = "Train_10fold_OOF_(NCICCR+GSE181063)", n_pos = sum(tr_myc_dt$y_myc == 1L), n_neg = sum(tr_myc_dt$y_myc == 0L), AUROC = ci_myc_oof["auc"], CI_lo = ci_myc_oof["lo"], CI_hi = ci_myc_oof["hi"])
orth_eval_rows[["MYC_117a"]] <- data.table(axis = "g_MYC_DZ", eval_set = "External_GSE117556_MHG_vs_All", n_pos = sum(g117_dt$coo == "MHG"), n_neg = sum(g117_dt$coo != "MHG"), AUROC = ci_myc_g117_all["auc"], CI_lo = ci_myc_g117_all["lo"], CI_hi = ci_myc_g117_all["hi"])
orth_eval_rows[["MYC_117g"]] <- data.table(axis = "g_MYC_DZ", eval_set = "External_GSE117556_MHG_vs_GCB", n_pos = sum(g117_dt$coo == "MHG"), n_neg = sum(g117_dt$coo == "GCB"), AUROC = ci_myc_g117_gcb["auc"], CI_lo = ci_myc_g117_gcb["lo"], CI_hi = ci_myc_g117_gcb["hi"])
orth_eval_rows[["MYC_dh"]]   <- data.table(axis = "g_MYC_DZ", eval_set = "External_TCGA+CTSP_DblHit", n_pos = sum(ext_dh_dt$dbl_hit_call == "POS" | ext_dh_dt$lymphgen_7 == "EZB-MYC+", na.rm = TRUE), n_neg = sum(!(ext_dh_dt$dbl_hit_call == "POS" | ext_dh_dt$lymphgen_7 == "EZB-MYC+"), na.rm = TRUE), AUROC = ci_myc_dh["auc"], CI_lo = ci_myc_dh["lo"], CI_hi = ci_myc_dh["hi"])

# --- (4.2) g_N1 (NOTCH1 / Memory-B / KLF2 Quiescent Axis) ---
tr_n1_dt <- master[cohort %in% c("NCICCR-DLBCL", "GSE181063") & !is.na(lymphgen_7) & lymphgen_7 != "" & lymphgen_7 != "Other"]
tr_n1_dt[, y_n1 := as.integer(lymphgen_7 == "N1" | grepl("N1", lymphgen_raw))]
message(sprintf("  g_N1 training: %d N1 vs %d non-N1 classified (across NCICCR + GSE181063)",
                sum(tr_n1_dt$y_n1 == 1L), sum(tr_n1_dt$y_n1 == 0L)))

X_n1_raw <- get_X(tr_n1_dt)
sc_n1    <- scale_with_ref(X_n1_raw)
# Prior biology guided penalty factor (Wang & Staudt Cancer Cell 2026: NOTCH1 + Memory B + KLF2 module = 0.4x penalty)
n1_prior <- c("NOTCH1", "KLF2", "DTX1", "HES1", "HES4", "HEY1", "CR2", "CD27", "TNFRSF13B",
              "CCR7", "SELL", "S1PR1", "BANK1", "FCRL1", "FCRL2", "CD44", "BCL2", "IL2RA", "SH3BP5", "MYC")
pf_n1 <- ifelse(colnames(sc_n1$tr) %in% n1_prior, 0.4, 1.0)
w_n1  <- ifelse(tr_n1_dt$y_n1 == 1L, nrow(tr_n1_dt) / (2 * sum(tr_n1_dt$y_n1 == 1L)),
                                     nrow(tr_n1_dt) / (2 * sum(tr_n1_dt$y_n1 == 0L)))
folds_n1 <- make_stratified_folds(paste0(tr_n1_dt$cohort, "_", tr_n1_dt$y_n1), K = 10, seed = 2026)
set.seed(2026)
fit_n1 <- cv.glmnet(sc_n1$tr, tr_n1_dt$y_n1, family = "binomial", alpha = 0.15,
                    penalty.factor = pf_n1, weights = w_n1, foldid = folds_n1, keep = TRUE, standardize = FALSE)
oof_n1 <- fit_n1$fit.preval[, which.min(fit_n1$cvm)]
ci_n1_oof <- calc_auroc_ci(oof_n1, tr_n1_dt$y_n1)

# External validation of g_N1 on GSE98588 + TCGA + CTSP
ext_n1_dt <- master[cohort %in% c("GSE98588", "TCGA-DLBC", "CTSP-DLBCL1") & !is.na(lymphgen_7) & lymphgen_7 != "" & lymphgen_7 != "Other"]
ext_n1_dt[, y_n1 := as.integer(lymphgen_7 == "N1" | grepl("N1", lymphgen_raw))]
X_n1_ext <- scale_with_ref(X_n1_raw, get_X(ext_n1_dt))$te
pred_n1_ext <- as.numeric(predict(fit_n1, newx = X_n1_ext, s = "lambda.min", type = "link"))
ci_n1_ext <- calc_auroc_ci(pred_n1_ext, ext_n1_dt$y_n1)

orth_eval_rows[["N1_oof"]] <- data.table(axis = "g_N1", eval_set = "Train_10fold_OOF_(NCICCR+GSE181063)", n_pos = sum(tr_n1_dt$y_n1 == 1L), n_neg = sum(tr_n1_dt$y_n1 == 0L), AUROC = ci_n1_oof["auc"], CI_lo = ci_n1_oof["lo"], CI_hi = ci_n1_oof["hi"])
orth_eval_rows[["N1_ext"]] <- data.table(axis = "g_N1", eval_set = "External_Pooled_(GSE98588+TCGA+CTSP)", n_pos = sum(ext_n1_dt$y_n1 == 1L), n_neg = sum(ext_n1_dt$y_n1 == 0L), AUROC = ci_n1_ext["auc"], CI_lo = ci_n1_ext["lo"], CI_hi = ci_n1_ext["hi"])

# --- (4.3) g_A53 (Aneuploidy / CIN / TP53-Loss Axis) ---
# Train on NCICCR-DLBCL (Wright 2020 full 7-class A53 incl. A53-composites = 51 POS vs non-A53 classified!)
tr_a53_dt <- master[cohort == "NCICCR-DLBCL" & !is.na(lymphgen_7) & lymphgen_7 != "" & lymphgen_7 != "Other"]
tr_a53_dt[, y_a53 := as.integer(lymphgen_7 == "A53" | grepl("A53", lymphgen_raw))]
message(sprintf("  g_A53 training (NCICCR-DLBCL): %d A53-bearing vs %d non-A53 classified",
                sum(tr_a53_dt$y_a53 == 1L), sum(tr_a53_dt$y_a53 == 0L)))

X_a53_raw <- get_X(tr_a53_dt)
sc_a53    <- scale_with_ref(X_a53_raw)
# Prior TP53-response & CIN genes get 0.5x penalty to stabilize cross-platform generalization!
a53_prior <- c("TP53", "CDKN1A", "MDM2", "BAX", "BBC3", "DDB2", "RPS27L", "EDA2R", "FDXR", "GADD45A",
               "B2M", "CDKN2A", "RB1", "TOP2A", "MELK", "TTK", "BUB1", "MAD2L1", "CCNB2", "TPX2", "KIF2C", "AURKB")
pf_a53 <- ifelse(colnames(sc_a53$tr) %in% a53_prior, 0.5, 1.0)
w_a53  <- ifelse(tr_a53_dt$y_a53 == 1L, nrow(tr_a53_dt) / (2 * sum(tr_a53_dt$y_a53 == 1L)),
                                        nrow(tr_a53_dt) / (2 * sum(tr_a53_dt$y_a53 == 0L)))
folds_a53 <- make_stratified_folds(tr_a53_dt$y_a53, K = 10, seed = 2026)
set.seed(2026)
fit_a53 <- cv.glmnet(sc_a53$tr, tr_a53_dt$y_a53, family = "binomial", alpha = 0.2,
                     penalty.factor = pf_a53, weights = w_a53, foldid = folds_a53, keep = TRUE, standardize = FALSE)
oof_a53 <- fit_a53$fit.preval[, which.min(fit_a53$cvm)]
ci_a53_oof <- calc_auroc_ci(oof_a53, tr_a53_dt$y_a53)

# External Validation 1: GSE98588 Wright A53 AND Chapuy C2 (TP53/aneuploid cluster!)
g98_dt <- master[cohort == "GSE98588"]
X_g98_a53 <- scale_with_ref(X_a53_raw, get_X(g98_dt))$te
pred_g98_a53 <- as.numeric(predict(fit_a53, newx = X_g98_a53, s = "lambda.min", type = "link"))
g98_w <- which(!is.na(g98_dt$lymphgen_7) & g98_dt$lymphgen_7 != "" & g98_dt$lymphgen_7 != "Other")
ci_a53_g98_w <- calc_auroc_ci(pred_g98_a53[g98_w], as.integer(grepl("A53", g98_dt$lymphgen_raw[g98_w])))
g98_c2 <- which(!is.na(g98_dt$chapuy_cluster) & g98_dt$chapuy_cluster %in% c("C1", "C2", "C3", "C4", "C5"))
ci_a53_g98_c2 <- calc_auroc_ci(pred_g98_a53[g98_c2], as.integer(g98_dt$chapuy_cluster[g98_c2] == "C2"))

# External Validation 2: CTSP-DLBCL1 + TCGA-DLBC Wright A53
ext_a53_dt <- master[cohort %in% c("CTSP-DLBCL1", "TCGA-DLBC") & !is.na(lymphgen_7) & lymphgen_7 != "" & lymphgen_7 != "Other"]
X_ext_a53  <- scale_with_ref(X_a53_raw, get_X(ext_a53_dt))$te
pred_ext_a53 <- as.numeric(predict(fit_a53, newx = X_ext_a53, s = "lambda.min", type = "link"))
ci_a53_ext <- calc_auroc_ci(pred_ext_a53, as.integer(grepl("A53", ext_a53_dt$lymphgen_raw)))

# External Validation 3: TCGA-DLBC DIRECT Open Genomics (FGA + TP53 mut/del!)
tcga_dt <- master[cohort == "TCGA-DLBC"]
X_tcga_a53 <- scale_with_ref(X_a53_raw, get_X(tcga_dt))$te
tcga_dt[, pred_a53_link := as.numeric(predict(fit_a53, newx = X_tcga_a53, s = "lambda.min", type = "link"))]
tcga_val <- merge(tcga_dt[, .(sample_id, lymphgen_7, lymphgen_raw, site_domain, ln_region_group, pred_a53_link)],
                  tcga_genom, by = "sample_id", all.x = TRUE)
cor_fga <- cor.test(tcga_val$pred_a53_link, tcga_val$FGA, method = "spearman", exact = FALSE)
ci_tcga_tp53 <- calc_auroc_ci(tcga_val$pred_a53_link, tcga_val$TP53_biallelic_or_alt)
wt_tcga_tp53 <- wilcox.test(pred_a53_link ~ TP53_biallelic_or_alt, data = tcga_val[!is.na(TP53_biallelic_or_alt)])
message(sprintf("  TCGA-DLBC Direct Genomic Validation of g_A53: Spearman rho(FGA)=%.3f (p=%.4g) | AUROC(TP53 mut/del)=%.3f (Wilcox p=%.4g)",
                cor_fga$estimate, cor_fga$p.value, ci_tcga_tp53["auc"], wt_tcga_tp53$p.value))

orth_eval_rows[["A53_oof"]]  <- data.table(axis = "g_A53", eval_set = "Train_10fold_OOF_(NCICCR)", n_pos = sum(tr_a53_dt$y_a53 == 1L), n_neg = sum(tr_a53_dt$y_a53 == 0L), AUROC = ci_a53_oof["auc"], CI_lo = ci_a53_oof["lo"], CI_hi = ci_a53_oof["hi"])
orth_eval_rows[["A53_g98w"]] <- data.table(axis = "g_A53", eval_set = "External_GSE98588_Wright_A53", n_pos = sum(grepl("A53", g98_dt$lymphgen_raw[g98_w])), n_neg = sum(!grepl("A53", g98_dt$lymphgen_raw[g98_w])), AUROC = ci_a53_g98_w["auc"], CI_lo = ci_a53_g98_w["lo"], CI_hi = ci_a53_g98_w["hi"])
orth_eval_rows[["A53_g98c"]] <- data.table(axis = "g_A53", eval_set = "External_GSE98588_Chapuy_C2", n_pos = sum(g98_dt$chapuy_cluster[g98_c2] == "C2"), n_neg = sum(g98_dt$chapuy_cluster[g98_c2] != "C2"), AUROC = ci_a53_g98_c2["auc"], CI_lo = ci_a53_g98_c2["lo"], CI_hi = ci_a53_g98_c2["hi"])
orth_eval_rows[["A53_ext"]]  <- data.table(axis = "g_A53", eval_set = "External_CTSP+TCGA_Wright_A53", n_pos = sum(grepl("A53", ext_a53_dt$lymphgen_raw)), n_neg = sum(!grepl("A53", ext_a53_dt$lymphgen_raw)), AUROC = ci_a53_ext["auc"], CI_lo = ci_a53_ext["lo"], CI_hi = ci_a53_ext["hi"])
orth_eval_rows[["A53_tp53"]] <- data.table(axis = "g_A53", eval_set = "External_TCGA_OpenGenomics_TP53_MutOrDel", n_pos = sum(tcga_val$TP53_biallelic_or_alt == 1L, na.rm = TRUE), n_neg = sum(tcga_val$TP53_biallelic_or_alt == 0L, na.rm = TRUE), AUROC = ci_tcga_tp53["auc"], CI_lo = ci_tcga_tp53["lo"], CI_hi = ci_tcga_tp53["hi"])

orth_eval_dt <- rbindlist(orth_eval_rows)
message("\n  === 3 Orthogonal Axes (MYC/DZ, N1, A53) Validation Summary ===")
print(orth_eval_dt)

fwrite(core_eval_dt, "results/phase3/axis1_lg7_4core_validation.csv")
fwrite(orth_eval_dt, "results/phase3/axis1_lg7_3orthogonal_validation.csv")

# ==============================================================================
# 5. Project Complete 7D LG7-RNA Vector G_i Across ALL 15 Cohorts (N=4,083)
#    + Save Models & Run DNA-Other Reclassification Biological Audit
# ==============================================================================
message("\n=== [5/6] Projecting 7D LG7-RNA Space Across All 15 Cohorts (N=4,083) ===")
X_all_raw <- get_X(master)

# 4-Core predictions (using OOF for training samples? Save BOTH pure model scores & OOF-clean flag!)
X_all_core <- scale_with_ref(X_tr_raw, X_all_raw)$te
p4_all <- predict(fit_core, newx = X_all_core, s = "lambda.min", type = "response")[, , 1]
colnames(p4_all) <- core_classes
clip_p <- function(p) pmin(pmax(p, 1e-3), 1 - 1e-3)
logit_p <- function(p) log(clip_p(p) / (1 - clip_p(p)))

# 294-gene LGsig baseline prediction
p4_lgsig <- predict(fit_lgsig294, newx = X_all_core[, lgsig_294_genes, drop = FALSE], s = "lambda.min", type = "response")[, , 1]
lgsig_call <- core_classes[max.col(p4_lgsig, ties.method = "first")]

# 3 Orthogonal continuous axes (standardized to z-scores using training mean/sd!)
raw_myc <- as.numeric(predict(fit_myc, newx = scale_with_ref(X_myc_raw, X_all_raw)$te, s = "lambda.min", type = "link"))
raw_n1  <- as.numeric(predict(fit_n1,  newx = scale_with_ref(X_n1_raw,  X_all_raw)$te, s = "lambda.min", type = "link"))
raw_a53 <- as.numeric(predict(fit_a53, newx = scale_with_ref(X_a53_raw, X_all_raw)$te, s = "lambda.min", type = "link"))

# Anchor z-score scaling strictly on the pooled NCICCR+GSE181063 training distribution (prevents cohort leakage!)
idx_anchor_z <- which(master$cohort %in% c("NCICCR-DLBCL", "GSE181063"))
z_anchor <- function(v) {
  (v - mean(v[idx_anchor_z], na.rm = TRUE)) / sd(v[idx_anchor_z], na.rm = TRUE)
}

g_MCD_z <- z_anchor(logit_p(p4_all[, "MCD"]))
g_BN2_z <- z_anchor(logit_p(p4_all[, "BN2"]))
g_EZB_z <- z_anchor(logit_p(p4_all[, "EZB"]))
g_ST2_z <- z_anchor(logit_p(p4_all[, "ST2"]))
g_MYC_z <- z_anchor(raw_myc)
g_N1_z  <- z_anchor(raw_n1)
g_A53_z <- z_anchor(raw_a53)

# Construct unified discrete LG7-RNA call for visualization & DNA-Other audit:
# Highest core probability; split EZB -> EZB-MYC+ if g_MYC_DZ > 1.0; flag high-confidence N1 (z > 1.8) & A53 (z > 1.5) when core prob < 0.65
core_dom <- core_classes[max.col(p4_all, ties.method = "first")]
core_maxp <- apply(p4_all, 1, max)
lg7_rna_call <- fcase(
  core_dom == "EZB" & g_MYC_z > 1.0, "EZB-MYC+",
  core_dom == "EZB", "EZB-MYC-",
  core_maxp < 0.60 & g_A53_z > 1.4 & g_A53_z >= g_N1_z, "A53",
  core_maxp < 0.60 & g_N1_z > 1.6, "N1",
  default = core_dom
)

axis1_dt <- data.table(
  cohort = master$cohort,
  sample_id = master$sample_id,
  prob_MCD = round(p4_all[, "MCD"], 4),
  prob_BN2 = round(p4_all[, "BN2"], 4),
  prob_EZB = round(p4_all[, "EZB"], 4),
  prob_ST2 = round(p4_all[, "ST2"], 4),
  g_MCD    = round(g_MCD_z, 4),
  g_BN2    = round(g_BN2_z, 4),
  g_EZB    = round(g_EZB_z, 4),
  g_ST2    = round(g_ST2_z, 4),
  g_MYC_DZ = round(g_MYC_z, 4),
  g_N1     = round(g_N1_z, 4),
  g_A53    = round(g_A53_z, 4),
  LG7_RNA_core = core_dom,
  LG7_RNA_maxp = round(core_maxp, 4),
  LG7_RNA_call = lg7_rna_call,
  LGsig_294_call = lgsig_call
)
fwrite(axis1_dt, "data_processed/triaxis/axis1_lg7_rna_scores.csv")

# Update TCGA genomic validation file with full 7D scores
tcga_val_full <- merge(tcga_val, axis1_dt[cohort == "TCGA-DLBC"], by = "sample_id", all.x = TRUE)
fwrite(tcga_val_full, "data_processed/triaxis/tcga_genomic_validation.csv")

# Save fitted Axis 1 model objects & feature lists for reproducibility
saveRDS(list(
  common_genes = common_genes,
  fit_core = fit_core, sc_core = list(mu = sc_core$mu, sd = sc_core$sd), best_alpha = best_alpha,
  fit_lgsig294 = fit_lgsig294, lgsig_294_genes = lgsig_294_genes,
  fit_myc = fit_myc, sc_myc = list(mu = sc_myc$mu, sd = sc_myc$sd),
  fit_n1  = fit_n1,  sc_n1  = list(mu = sc_n1$mu,  sd = sc_n1$sd),
  fit_a53 = fit_a53, sc_a53 = list(mu = sc_a53$mu, sd = sc_a53$sd)
), "data_processed/triaxis/axis1_lg7_models.rds")

# --- DNA-Other Biological Reclassification Audit (N=490 DNA-Other patients!) ---
m_full <- merge(master, axis1_dt, by = c("cohort", "sample_id"), sort = FALSE)
other_dt <- m_full[lymphgen_7 == "Other"]
other_sum <- other_dt[, .(
  n = .N,
  pct_ABC = round(100 * mean(coo == "ABC", na.rm = TRUE), 1),
  pct_GCB = round(100 * mean(coo == "GCB", na.rm = TRUE), 1),
  pct_FMAC = round(100 * mean(LymphoMAP == "FMAC", na.rm = TRUE), 1),
  pct_LN   = round(100 * mean(LymphoMAP == "LN", na.rm = TRUE), 1),
  pct_TEX  = round(100 * mean(LymphoMAP == "TEX", na.rm = TRUE), 1),
  mean_Glyc = round(mean(Malig_Glycolysis_Lactate, na.rm = TRUE), 3),
  mean_MYC  = round(mean(Malig_MYC_DarkZone, na.rm = TRUE), 3)
), by = LG7_RNA_call][order(-n)]
fwrite(other_sum, "results/phase3/axis1_dna_other_reclassification_audit.csv")
message("\n  === DNA-Other (N=490) Biological Reclassification by LG7-RNA ===")
print(other_sum)

# Survival stratification inside DNA-Other R-CHOP patients!
other_surv <- other_dt[toupper(as.character(is_rchop_like)) == "TRUE" & !is.na(os_time_years) & os_time_years > 0 & !is.na(os_event)]
other_surv[, risk_grp := fcase(
  LG7_RNA_call %in% c("MCD", "EZB-MYC+", "A53", "N1"), "High-Risk LG7-RNA (MCD/MYC+/A53/N1)",
  LG7_RNA_call %in% c("BN2", "EZB-MYC-", "ST2"), "Favorable/Int LG7-RNA (EZB-/ST2/BN2)"
)]
sd_oth <- survdiff(Surv(os_time_years, os_event) ~ risk_grp, data = other_surv)
p_oth_surv <- 1 - pchisq(sd_oth$chisq, df = 1)
cox_oth <- summary(coxph(Surv(os_time_years, os_event) ~ I(risk_grp == "High-Risk LG7-RNA (MCD/MYC+/A53/N1)") + strata(cohort), data = other_surv))
message(sprintf("  DNA-Other R-CHOP Survival (n=%d): High-Risk vs Favorable/Int LG7-RNA HR=%.2f (95%% CI %.2f-%.2f), log-rank p=%.4g",
                nrow(other_surv), cox_oth$conf.int[1, 1], cox_oth$conf.int[1, 3], cox_oth$conf.int[1, 4], p_oth_surv))

# Also audit LG7-RNA enrichment across Anatomic Sites (sanity check: PCNSL & PTL MUST be MCD-dominant!)
site_lg7 <- m_full[site_domain %in% c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa", "Other_Extranodal"), .(
  n = .N,
  pct_MCD = round(100 * mean(LG7_RNA_core == "MCD"), 1),
  pct_BN2 = round(100 * mean(LG7_RNA_core == "BN2"), 1),
  pct_EZB = round(100 * mean(LG7_RNA_core == "EZB"), 1),
  pct_ST2 = round(100 * mean(LG7_RNA_core == "ST2"), 1),
  mean_g_MCD = round(mean(g_MCD), 3),
  mean_g_EZB = round(mean(g_EZB), 3),
  mean_g_A53 = round(mean(g_A53), 3),
  mean_g_MYC = round(mean(g_MYC_DZ), 3)
), by = site_domain]
fwrite(site_lg7, "results/phase3/axis1_lg7_rna_by_site_sanity.csv")
message("\n  === Biological Sanity Check: Single-Sample LG7-RNA Across Anatomic Sites ===")
print(site_lg7)

# ==============================================================================
# 6. Publication-Grade Figure 2: Axis 1 LG7-RNA Validation & Genomic Grounding
# ==============================================================================
message("\n=== [6/6] Rendering Figure 2 (results/phase3/Fig2_Axis1_LG7_RNA_Validation) ===")

# Panel A: 4-Core AUROC across CV, Cross-Platform Transfer, and Held-Out External
pA_dt <- melt(core_eval_dt[eval_set %in% c(
  "Train_10fold_OOF_Pooled", "Transfer_NCICCR-DLBCL_to_GSE181063",
  "Transfer_GSE181063_to_NCICCR-DLBCL", "HeldOut_External_Pooled_(CTSP+TCGA+GSE98588)"
)], id.vars = c("eval_set", "n"), measure.vars = c("AUC_MCD", "AUC_BN2", "AUC_EZB", "AUC_ST2", "Macro_AUC"),
   variable.name = "Metric", value.name = "AUROC")
pA_dt[, Metric := gsub("^AUC_", "", Metric)]
pA_dt[, eval_lbl := fcase(
  eval_set == "Train_10fold_OOF_Pooled", "10-Fold OOF\n(NCICCR+HMRN, n=495)",
  eval_set == "Transfer_NCICCR-DLBCL_to_GSE181063", "Cross-Platform\nRNA-seq -> DASL",
  eval_set == "Transfer_GSE181063_to_NCICCR-DLBCL", "Cross-Platform\nDASL -> RNA-seq",
  default = "Held-Out External\n(CTSP+TCGA+GSE98588)"
)]
pA <- ggplot(pA_dt, aes(x = Metric, y = AUROC, fill = eval_lbl)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  geom_text(aes(label = sprintf("%.2f", AUROC)), position = position_dodge(width = 0.78),
            vjust = -0.35, size = 2.6, fontface = "bold") +
  scale_fill_manual(values = c("#1F4E79", "#2E86AB", "#48A9A6", "#D95F02")) +
  coord_cartesian(ylim = c(0.5, 1.06)) +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.5)) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "A. 4-Core LG7-RNA AUROC: OOF, Cross-Platform & Held-Out External", x = NULL, y = "AUROC")

# Panel B: 3 Orthogonal Axes Validation (MYC/DZ -> GSE117556 MHG, N1, A53 -> Chapuy C2 & TCGA TP53)
pB_dt <- copy(orth_eval_dt)
pB_dt[, lbl := paste0(axis, ": ", gsub("_", " ", eval_set))]
pB_dt[, lbl := gsub("Train 10fold OOF ", "OOF ", lbl)]
pB_dt[, lbl := gsub("External ", "Ext ", lbl)]
pB <- ggplot(pB_dt, aes(x = reorder(lbl, AUROC), y = AUROC, color = axis)) +
  geom_point(size = 3.2) +
  geom_errorbar(aes(ymin = CI_lo, ymax = CI_hi), width = 0.25, linewidth = 0.7) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey60") +
  geom_text(aes(label = sprintf("%.2f", AUROC)), hjust = -0.35, size = 2.9, fontface = "bold", show.legend = FALSE) +
  coord_flip(ylim = c(0.45, 1.08)) +
  scale_color_manual(values = c("g_MYC_DZ" = "#C0392B", "g_N1" = "#8E44AD", "g_A53" = "#2980B9")) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.5)) +
  labs(title = "B. 3 Orthogonal Axes (MYC/DZ, N1, A53) Validation (95% CI)", x = NULL, y = "AUROC")

# Panel C: TCGA-DLBC Direct Genomic Validation (g_A53 vs ASCAT FGA & TP53 status)
tcga_p <- tcga_val_full[!is.na(FGA) & !is.na(g_A53)]
tcga_p[, tp53_lbl := ifelse(!is.na(TP53_biallelic_or_alt) & TP53_biallelic_or_alt == 1L, "TP53 Mut/Del", "TP53 WT")]
pC <- ggplot(tcga_p, aes(x = g_A53, y = FGA, color = tp53_lbl)) +
  geom_point(size = 2.8, alpha = 0.85) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, color = "#2C3E50", linetype = "dashed", linewidth = 0.8) +
  scale_color_manual(values = c("TP53 Mut/Del" = "#C0392B", "TP53 WT" = "#3498DB")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.5)) +
  labs(title = sprintf("C. TCGA-DLBC Genomic Grounding (FGA rho=%.2f, p=%.3g)",
                       cor_fga$estimate, cor_fga$p.value),
       x = "g_A53 Transcriptomic Score (Trained on NCICCR)",
       y = "ASCAT Fraction of Genome Altered (FGA)")

# Panel D: Biological Sanity — LG7-RNA Core Distribution Across Anatomic Sites (PCNSL & PTL = MCD!)
s_long <- melt(site_lg7[, .(site = paste0(site_domain, "\n(n=", n, ")"), MCD = pct_MCD, BN2 = pct_BN2, EZB = pct_EZB, ST2 = pct_ST2)],
               id.vars = "site", variable.name = "Core", value.name = "Pct")
pD <- ggplot(s_long, aes(x = site, y = Pct, fill = Core)) +
  geom_col(position = "stack", width = 0.65) +
  geom_text(aes(label = ifelse(Pct >= 10, paste0(round(Pct, 0), "%"), "")),
            position = position_stack(vjust = 0.5), color = "white", size = 3, fontface = "bold") +
  scale_fill_manual(values = c("MCD" = "#C0392B", "BN2" = "#E67E22", "EZB" = "#2980B9", "ST2" = "#27AE60")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 18, hjust = 1),
        legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.5)) +
  labs(title = "D. Single-Sample LG7-RNA Across Sites (PCNSL/PTL -> MCD!)", x = NULL, y = "Percentage (%)")

fig2 <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1.05, 1.0))
ggsave("results/phase3/Fig2_Axis1_LG7_RNA_Validation.pdf", fig2, width = 15, height = 10.5)
ggsave("results/phase3/Fig2_Axis1_LG7_RNA_Validation.png", fig2, width = 15, height = 10.5, dpi = 300)
message("\n[DONE] Phase 3A Axis 1 (LG7-RNA) complete! Outputs saved to data_processed/triaxis/ and results/phase3/.")
