#!/usr/bin/env Rscript
# ==============================================================================
# Phase 5D (Upgraded Pre-Submission Final — ZERO Training Leakage & Symmetric CV):
#   Comprehensive Head-to-Head & Combined Prognostic Comparison Against All
#   Mainstream DLBCL Clinical & Molecular Models:
#     - Clinical IPI Family: IPI (0-5), R-IPI (Sehn 2007), NCCN-IPI (0-8/0-7),
#       aaIPI (Age-Adjusted IPI, Age<=60), smIPI (Stage-Modified IPI, Stage I/II)
#     - Molecular Classifiers: COO, DNA Gold-Standard LymphGen 7-Class
#       (BOTH Ridge-Regularized 7-Class AND Canonical 2-Tier Clinical Risk!),
#       LG7-RNA (Discrete & 7D Continuous), 4-Class LGsig-like Proxy,
#       LymphoMAP (2025 3-Class TME)
#     - Our Models: TriAxisScore (Frozen Zero-Refit on External / Nested-CV on Train-Containing Arenas!)
#       & Clinical + TriAxis (Decoupled DualAxis + M_LDH)
#
# Strict Fairness Protocol (Resolves P0-6 Completely):
#   1. STRICTLY EXTERNAL ZERO-OVERLAP ARENAS (Primary Headlines!):
#        - Arena E1: Strictly External 4 R-CHOP Cohorts (N=971, GSE125966+GSE10846+GSE87371+GSE98588)
#        - Arena E2: Strictly External Full IPI-Family (N=230, GSE10846+GSE98588, Fixed 5.26y OS!)
#        - Arena E3: Strictly External Young Patients (Age<=60) aaIPI (N=200, GSE10846+GSE87371+GSE98588)
#        => ALL TriAxis & Combined Clinical+Molecular models use FROZEN coefficients or symmetric 10-fold CV!
#   2. FAIR NESTED-CV DNA LYMPHGEN 7-CLASS ARENA (Arena B, N=555):
#        - Because 87.9% of DNA-LymphGen-7 R-CHOP cases lie in Training (GSE181063+NCICCR),
#          TriAxisScore is RE-TRAINED FROM SCRATCH inside every 10-fold CV split (strict Nested CV!),
#          AND DNA LymphGen 7-Class is evaluated with BOTH Ridge-regularized Cox (eliminating 9-df
#          unpenalized rare-class overfitting!) AND Canonical Clinical Risk Tiers!
#        - Also reports Pooled Young aaIPI (N=481) and Limited-Stage smIPI (N=396) transparently!
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(survival)
  library(glmnet)
  library(timeROC)
  library(ggplot2)
  library(patchwork)
})

set.seed(2026)
dir.create("results/phase4", recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1. Enrich Master Table with Complete IPI, R-IPI, NCCN-IPI, aaIPI & smIPI
# ==============================================================================
message("=== [1/5] Reconstructing IPI, R-IPI, NCCN-IPI, aaIPI & smIPI Across All R-CHOP Cohorts ===")
df <- fread("data_processed/prognostic/master_triaxis_prognostic_4083.csv", data.table = TRUE)
df[, rchop := toupper(as.character(is_rchop_like)) == "TRUE"]
df[, surv_ok := !is.na(os_time_years) & os_time_years > 0 & !is.na(os_event)]

# Pull IPI ECOG from Wright 2020 Table S1 for NCICCR-DLBCL & GSE98588 (Harvard)
wx <- as.data.table(read_excel("data_raw/labels/NIHMS1733130-supplement-Supple_table_S1.xlsx", sheet = 1, skip = 1))
setnames(wx, gsub("\\s+", " ", trimws(gsub("[\r\n]+", " ", colnames(wx)))))
norm_nopref <- function(x) gsub("^DLBCL", "", toupper(gsub("[^A-Z0-9]", "", as.character(x))))
wx[, `:=`(
  donor_id  = trimws(as.character(`Donor name`)),
  key_np    = norm_nopref(`Donor name`),
  w_ecog_hi = suppressWarnings(as.integer(`IPI ECOG`))
)]

w_nci <- unique(wx[Cohort == "NCI"], by = "donor_id")
idx_n <- match(df$sample_id, w_nci$donor_id)
hit_n <- which(df$cohort == "NCICCR-DLBCL" & !is.na(idx_n))
df[, ecog_high := fifelse(!is.na(ecog_raw), as.integer(ecog_raw >= 2), NA_integer_)]
df[hit_n, ecog_high := fifelse(is.na(ecog_high), w_nci$w_ecog_hi[idx_n[hit_n]], ecog_high)]

g98_raw <- fread("data_audit/geo_GSE98588_metadata.csv")
g98_raw[, key_np := norm_nopref(title)]
w_harv <- unique(wx[Cohort == "Harvard"], by = "key_np")
m98 <- unique(merge(g98_raw[, .(sample_id = geo_accession, key_np)], w_harv, by = "key_np", all = FALSE), by = "sample_id")
idx_98 <- match(df$sample_id, m98$sample_id)
hit_98 <- which(df$cohort == "GSE98588" & !is.na(idx_98))
df[hit_98, ecog_high := fifelse(is.na(ecog_high), m98$w_ecog_hi[idx_98[hit_98]], ecog_high)]

g87_raw <- fread("data_audit/geo_GSE87371_metadata.csv")
g87_aai <- data.table(cohort = "GSE87371", sample_id = g87_raw$geo_accession,
                      aai_g87 = suppressWarnings(as.numeric(g87_raw$age_adjusted_ipi)))
if ("aai_g87" %in% names(df)) df[, aai_g87 := NULL]
df <- merge(df, g87_aai, by = c("cohort", "sample_id"), all.x = TRUE, sort = FALSE)

df[, `:=`(
  age_gt60 = fifelse(!is.na(age), as.integer(age > 60), NA_integer_),
  st_34    = fifelse(!is.na(stage_num_clean), as.integer(stage_num_clean >= 3), as.integer(ipi_stage_high)),
  ldh_hi   = fifelse(ldh_binary == "raised", 1L, fifelse(ldh_binary == "normal", 0L, NA_integer_)),
  eni_ge1  = fifelse(!is.na(num_extranodal), as.integer(num_extranodal >= 1),
             fifelse(eni_group %in% c("1", ">=2"), 1L, fifelse(eni_group == "0", 0L, as.integer(ipi_eni_high))))
)]
df[, R_IPI := fcase(
  is.na(ipi_clean), NA_real_,
  cohort == "GSE125966", fcase(ipi_clean == 1, 0, ipi_clean == 2, 1, ipi_clean >= 3, 2, default = NA_real_),
  ipi_clean == 0, 0,
  ipi_clean %in% c(1, 2), 1,
  ipi_clean >= 3, 2,
  default = NA_real_
)]
df[, aaIPI := fifelse(
  !is.na(aai_g87), aai_g87,
  fifelse(!is.na(st_34) & !is.na(ldh_hi) & !is.na(ecog_high), as.numeric(st_34 + ldh_hi + ecog_high), NA_real_)
)]
df[, NCCN_IPI := fifelse(
  !is.na(nccn_ipi), nccn_ipi,
  fifelse(!is.na(age) & !is.na(st_34) & !is.na(ldh_hi) & !is.na(ecog_high) & !is.na(eni_ge1),
          fcase(age > 75, 3, age > 60, 2, age > 40, 1, default = 0) +
          as.numeric(ldh_hi) + as.numeric(st_34) + as.numeric(ecog_high) + as.numeric(eni_ge1),
          NA_real_)
)]
df[, smIPI := fifelse(
  stage_num_clean %in% c(1, 2) & !is.na(age_gt60) & !is.na(ldh_hi) & !is.na(ecog_high),
  as.numeric(age_gt60 + as.integer(stage_num_clean == 2) + ldh_hi + ecog_high),
  NA_real_
)]

# Canonical clinical risk tier for DNA LymphGen 7-Class (Wright Cancer Cell 2020: High = MCD/N1/A53/EZB-MYC+)
df[, `:=`(
  DNA_LG7_clean   = fifelse(!is.na(lymphgen_7) & lymphgen_7 != "", as.character(lymphgen_7), NA_character_),
  DNA_LG7_HighRisk = fifelse(lymphgen_7 %in% c("MCD", "N1", "A53", "EZB-MYC+"), 1L,
                     fifelse(!is.na(lymphgen_7) & lymphgen_7 != "", 0L, NA_integer_)),
  RNA_LG7_clean   = as.character(LG7_RNA_call),
  LGsig_clean     = as.character(LGsig_294_call),
  LymphoMAP_clean = as.character(LymphoMAP)
)]

# Reconstruct exact 23 Platform-Anchored Tri-Axis design features for strict Nested-CV refitting in Arena B!
mods <- readRDS("data_processed/prognostic/triaxis_cox_models.rds")
main_feats  <- mods$main_feats
inter_specs <- mods$inter_specs
inter_names <- mods$inter_names
all_feats   <- c(main_feats, inter_names)
pf_vec      <- c(rep(1.0, length(main_feats)), rep(1.5, length(inter_names)))

Z_plat <- matrix(0, nrow = nrow(df), ncol = length(all_feats), dimnames = list(NULL, all_feats))
for (ft in main_feats) {
  anc <- mods$platform_anchors[[ft]]
  v <- as.numeric(df[[ft]])
  va <- fcase(
    df$modality == "Illumina_DASL", (v - anc["mu_dasl"]) / anc["sd_dasl"],
    df$modality == "Bulk_RNAseq",   (v - anc["mu_rnaseq"]) / anc["sd_rnaseq"],
    default = (v - anc["mu_affy"]) / anc["sd_affy"]
  )
  Z_plat[, ft] <- pmin(pmax(va, -4), 4)
}
for (k in seq_along(inter_specs)) {
  p <- inter_specs[[k]]
  Z_plat[, inter_names[k]] <- Z_plat[, p[1]] * Z_plat[, p[2]]
}
df[, row_idx_global := seq_len(.N)]

rchop_os <- df[rchop & surv_ok & cohort %in% c("GSE181063", "NCICCR-DLBCL", "GSE125966", "GSE10846", "GSE87371", "GSE98588", "GSE23501")]

# ==============================================================================
# 2. Symmetric Evaluation Engine (Supports Frozen, Ridge-CV, & Strict Nested-CV!)
# ==============================================================================
make_strat_folds <- function(strata, K = 10, seed = 2026) {
  set.seed(seed); f <- integer(length(strata))
  for (s in unique(strata)) { ii <- which(strata == s); f[ii] <- sample(rep(1:K, length.out = length(ii))) }
  f
}

collapse_rare_levels <- function(vec, min_n = 8, other_lbl = "Other") {
  v <- as.character(vec); tb <- table(v); rare <- names(tb)[tb < min_n]
  if (length(rare) > 0) v[v %in% rare] <- other_lbl
  factor(v)
}

calc_ipcw_brier <- function(time, event, risk_pred, t0 = 3.0) {
  is_case <- (time <= t0 & event == 1); is_ctrl <- (time > t0)
  if (sum(is_case) < 3 || sum(is_ctrl) < 3) return(NA_real_)
  km_c <- survfit(Surv(time, 1 - event) ~ 1)
  get_G <- function(tt) {
    if (length(tt) == 0) return(numeric(0))
    vapply(tt, function(x) { i <- which(km_c$time <= x); if (length(i) == 0) 1.0 else max(km_c$surv[max(i)], 0.05) }, numeric(1))
  }
  w <- numeric(length(time)); w[is_case] <- 1 / get_G(time[is_case]); w[is_ctrl] <- 1 / get_G(rep(t0, sum(is_ctrl)))
  k <- (is_case | is_ctrl) & !is.na(risk_pred)
  sum(w[k] * (as.integer(is_case)[k] - risk_pred[k])^2) / sum(w[k])
}

# Fit a Ridge-regularized stratified Cox model cleanly inside CV (prevents multi-df rare-class explosion!)
fit_predict_ridge_cox_oof <- function(d, X_mat, folds, pf = NULL, stratified = TRUE) {
  n <- nrow(d); lp_oof <- numeric(n)
  if (is.null(pf)) pf <- rep(1.0, ncol(X_mat))
  use_st <- stratified && length(unique(d$cohort)) > 1
  for (k in sort(unique(folds))) {
    tr <- which(folds != k); te <- which(folds == k)
    X_tr <- X_mat[tr, , drop = FALSE]; X_te <- X_mat[te, , drop = FALSE]
    mu <- colMeans(X_tr); sdv <- apply(X_tr, 2, sd); sdv[is.na(sdv) | sdv < 1e-6] <- 1
    X_trs <- sweep(sweep(X_tr, 2, mu, "-"), 2, sdv, "/")
    X_tes <- sweep(sweep(X_te, 2, mu, "-"), 2, sdv, "/")
    S_tr <- Surv(d$os_time_years[tr], d$os_event[tr])
    y_tr <- if (use_st) glmnet::stratifySurv(S_tr, factor(d$cohort[tr])) else S_tr
    cv_k <- suppressWarnings(cv.glmnet(X_trs, y_tr, family = "cox", alpha = 0.0, penalty.factor = pf,
                                       nfolds = 5, type.measure = "C", standardize = FALSE))
    fk <- suppressWarnings(glmnet(X_trs, y_tr, family = "cox", alpha = 0.0, penalty.factor = pf,
                                  lambda = cv_k$lambda[which.max(cv_k$cvm)], standardize = FALSE))
    lp_oof[te] <- as.numeric(predict(fk, newx = X_tes, type = "link"))
  }
  lp_oof
}

eval_model_symmetric <- function(d_in, sp, folds, stratified = TRUE, use_nested_triaxis = FALSE) {
  d <- copy(d_in)
  use_st <- stratified && length(unique(d$cohort)) > 1
  st_part <- if (use_st) " + strata(cohort)" else ""
  S <- Surv(d$os_time_years, d$os_event)

  # Compute fair out-of-fold / frozen linear predictor
  if (isTRUE(sp$nested_tri) && use_nested_triaxis) {
    # STRICT NESTED CV: Refit TriAxisScore (23 features Ridge Cox) FROM SCRATCH inside every fold!
    X_tri <- Z_plat[d$row_idx_global, all_feats, drop = FALSE]
    lp_tri_nest <- fit_predict_ridge_cox_oof(d, X_tri, folds, pf = pf_vec, stratified = stratified)
    if (is.null(sp$clin_col)) {
      lp_oof <- lp_tri_nest
      f_full <- coxph(as.formula(paste0("Surv(os_time_years, os_event) ~ TriAxisScore", st_part)), data = d)
      df_m <- 1L
    } else {
      # Combine clinical score + nested TriAxis inside each fold!
      lp_oof <- numeric(nrow(d))
      d[, tri_nest_tmp := lp_tri_nest]
      f_comb <- as.formula(paste0("Surv(os_time_years, os_event) ~ ", sp$clin_col, " + tri_nest_tmp", st_part))
      for (k in sort(unique(folds))) {
        tr <- which(folds != k); te <- which(folds == k)
        fk <- suppressWarnings(coxph(f_comb, data = d[tr]))
        lp_oof[te] <- as.numeric(predict(fk, newdata = d[te], type = "lp"))
      }
      f_full <- suppressWarnings(coxph(as.formula(paste0("Surv(os_time_years, os_event) ~ ", sp$clin_col, " + TriAxisScore", st_part)), data = d))
      df_m <- 2L
    }
    lp_cal <- lp_oof
  } else if (isTRUE(sp$ridge_cat)) {
    # FAIR REGULARIZED MULTI-CLASS COX (e.g., DNA LymphGen 7-Class / LG7-RNA 7-Class!)
    mm <- model.matrix(as.formula(paste0("~ ", sp$rhs)), data = d)[, -1, drop = FALSE]
    lp_oof <- fit_predict_ridge_cox_oof(d, mm, folds, stratified = stratified)
    f_full <- suppressWarnings(coxph(as.formula(paste0("Surv(os_time_years, os_event) ~ ", sp$rhs, st_part)), data = d))
    df_m <- ncol(mm)
    lp_cal <- lp_oof
  } else if (isTRUE(sp$single) && !is.null(sp$col)) {
    # Single frozen continuous/ordinal score (IPI, NCCN-IPI, aaIPI, smIPI, Frozen TriAxisScore on External!)
    lp_oof <- as.numeric(d[[sp$col]])
    f_full <- suppressWarnings(coxph(as.formula(paste0("Surv(os_time_years, os_event) ~ ", sp$rhs, st_part)), data = d))
    df_m <- 1L
    lp_cal <- numeric(nrow(d))
    for (k in sort(unique(folds))) {
      tr <- which(folds != k); te <- which(folds == k)
      fk <- suppressWarnings(coxph(as.formula(paste0("Surv(os_time_years, os_event) ~ ", sp$rhs, st_part)), data = d[tr]))
      lp_cal[te] <- as.numeric(predict(fk, newdata = d[te], type = "lp"))
    }
  } else {
    f_full <- suppressWarnings(coxph(as.formula(paste0("Surv(os_time_years, os_event) ~ ", sp$rhs, st_part)), data = d))
    df_m <- length(coef(f_full))
    lp_oof <- numeric(nrow(d))
    for (k in sort(unique(folds))) {
      tr <- which(folds != k); te <- which(folds == k)
      fk <- suppressWarnings(coxph(as.formula(paste0("Surv(os_time_years, os_event) ~ ", sp$rhs, st_part)), data = d[tr]))
      lp_oof[te] <- as.numeric(predict(fk, newdata = d[te], type = "lp"))
    }
    lp_cal <- lp_oof
  }

  cc <- if (use_st) concordance(S ~ lp_oof + strata(d$cohort), reverse = TRUE) else concordance(S ~ lp_oof, reverse = TRUE)
  max_t <- max(d$os_time_years, na.rm = TRUE)
  get_auc <- function(t_yr) {
    if (max_t < t_yr * 0.9 || sum(d$os_time_years <= t_yr & d$os_event == 1) < 3 || sum(d$os_time_years > t_yr) < 3) return(NA_real_)
    tr <- tryCatch(timeROC(d$os_time_years, d$os_event, lp_oof, cause = 1, times = t_yr, iid = FALSE), error = function(e) NULL)
    if (is.null(tr)) NA_real_ else round(as.numeric(tr$AUC[2]), 4)
  }

  # Exact Breslow baseline hazard for OOF lp_cal (immune to R basehaz offset-centering quirk!)
  exact_H0 <- function(tt, ee, lp, t0) {
    ev_ts <- sort(unique(tt[ee == 1 & tt <= t0]))
    if (length(ev_ts) == 0) return(0)
    elp <- exp(lp)
    sum(vapply(ev_ts, function(et) sum(tt == et & ee == 1) / sum(elp[tt >= et]), numeric(1)))
  }
  pred_risk_t <- function(t0) {
    if (use_st) {
      H0 <- numeric(nrow(d))
      for (st in unique(d$cohort)) {
        ii <- which(d$cohort == st)
        H0[ii] <- exact_H0(d$os_time_years[ii], d$os_event[ii], lp_cal[ii], t0)
      }
    } else {
      H0 <- rep(exact_H0(d$os_time_years, d$os_event, lp_cal, t0), nrow(d))
    }
    1 - exp(-H0 * exp(lp_cal))
  }
  b3 <- calc_ipcw_brier(d$os_time_years, d$os_event, pred_risk_t(3.0), t0 = 3.0)
  b5 <- calc_ipcw_brier(d$os_time_years, d$os_event, pred_risk_t(5.0), t0 = 5.0)

  p_lrt_add_tri <- NA_real_
  if (!grepl("TriAxis", sp$name)) {
    f_plus <- suppressWarnings(coxph(as.formula(paste0("Surv(os_time_years, os_event) ~ ", sp$rhs, " + TriAxisScore", st_part)), data = d))
    p_lrt_add_tri <- signif(anova(f_full, f_plus)$`Pr(>|Chi|)`[2], 4)
  }

  list(
    row = data.table(
      Model = sp$name, Category = sp$cat,
      N = nrow(d), Events = sum(d$os_event == 1), df_model = df_m,
      C_index_OOF = round(cc$concordance, 4),
      C_se = round(sqrt(cc$var), 4),
      C_lo = round(cc$concordance - 1.96 * sqrt(cc$var), 4),
      C_hi = round(min(1.0, cc$concordance + 1.96 * sqrt(cc$var)), 4),
      AUC_1yr = get_auc(1), AUC_2yr = get_auc(2), AUC_3yr = get_auc(3),
      AUC_4yr = get_auc(4), AUC_5yr = get_auc(5),
      Brier_3yr = round(b3, 4), Brier_5yr = round(b5, 4),
      AIC = round(AIC(f_full), 1),
      LRT_p_Adding_TriAxis = p_lrt_add_tri
    ),
    lp_oof = lp_oof
  )
}

boot_delta_c <- function(d, lp_A, lp_B, stratified = TRUE, B = 300) {
  set.seed(2026)
  n <- nrow(d); st_v <- d$cohort; use_st <- stratified && length(unique(st_v)) > 1
  S <- Surv(d$os_time_years, d$os_event)
  cA0 <- if (use_st) concordance(S ~ lp_A + strata(st_v), reverse = TRUE)$concordance else concordance(S ~ lp_A, reverse = TRUE)$concordance
  cB0 <- if (use_st) concordance(S ~ lp_B + strata(st_v), reverse = TRUE)$concordance else concordance(S ~ lp_B, reverse = TRUE)$concordance
  d0 <- cB0 - cA0
  diffs <- replicate(B, {
    ii <- sample.int(n, n, replace = TRUE)
    Sb <- Surv(d$os_time_years[ii], d$os_event[ii])
    if (use_st) {
      concordance(Sb ~ lp_B[ii] + strata(st_v[ii]), reverse = TRUE)$concordance -
      concordance(Sb ~ lp_A[ii] + strata(st_v[ii]), reverse = TRUE)$concordance
    } else {
      concordance(Sb ~ lp_B[ii], reverse = TRUE)$concordance -
      concordance(Sb ~ lp_A[ii], reverse = TRUE)$concordance
    }
  })
  se_d <- sd(diffs, na.rm = TRUE)
  p_2s <- if (is.na(se_d) || se_d < 1e-8) NA_real_ else 2 * pnorm(-abs(d0 / se_d))
  c(delta_C = round(d0, 4), p_boot = signif(p_2s, 3))
}

run_arena <- function(d_sub, arena_name, model_specs, stratified = TRUE, use_nested_triaxis = FALSE) {
  d <- copy(d_sub)
  d[, `:=`(
    coo_f     = collapse_rare_levels(coo_clean, min_n = 8, other_lbl = "Unclassified"),
    lgsig_f   = collapse_rare_levels(LGsig_clean, min_n = 8, other_lbl = "BN2"),
    lm_f      = collapse_rare_levels(LymphoMAP_clean, min_n = 8, other_lbl = "LN"),
    rna_lg7_f = collapse_rare_levels(RNA_LG7_clean, min_n = 8, other_lbl = "Other")
  )]
  if ("DNA_LG7_clean" %in% names(d) && sum(!is.na(d$DNA_LG7_clean)) == nrow(d)) {
    d[, dna_lg7_f := collapse_rare_levels(DNA_LG7_clean, min_n = 8, other_lbl = "Other")]
  }
  folds <- make_strat_folds(paste0(d$cohort, "_", d$os_event), K = 10, seed = 2026)

  res_rows <- list(); lp_store <- list()
  for (sp in model_specs) {
    out <- eval_model_symmetric(d, sp, folds = folds, stratified = stratified, use_nested_triaxis = use_nested_triaxis)
    out$row[, Arena := arena_name]
    res_rows[[sp$name]] <- out$row
    lp_store[[sp$name]] <- out$lp_oof
  }
  dt_out <- rbindlist(res_rows)
  ref_name <- intersect(c("TriAxisScore (Frozen External)", "TriAxisScore (Strict Nested-CV)"), names(lp_store))[1]
  if (!is.na(ref_name)) {
    lp_tri <- lp_store[[ref_name]]
    dc_vec <- rep(NA_real_, nrow(dt_out)); p_vec <- rep(NA_real_, nrow(dt_out))
    for (i in seq_len(nrow(dt_out))) {
      mn <- dt_out$Model[i]
      if (mn != ref_name) {
        bc <- boot_delta_c(d, lp_store[[mn]], lp_tri, stratified = stratified, B = 300)
        dc_vec[i] <- bc["delta_C"]; p_vec[i] <- bc["p_boot"]
      }
    }
    dt_out[, `:=`(DeltaC_TriAxis_minus_Model = dc_vec, p_boot_vs_TriAxis = p_vec)]
  }
  list(table = dt_out, lps = lp_store, data = d)
}

# ==============================================================================
# 3. Execute ALL Fair Benchmark Arenas (Strictly External First, Nested-CV for DNA-LG7!)
# ==============================================================================

# --- Arena 1 (PRIMARY HEADLINE): Strictly External 4 R-CHOP Cohorts (N=971, ZERO Training Overlap!) ---
message("\n=== [2/5] Arena 1 (STRICTLY EXTERNAL): 4 Independent R-CHOP Cohorts (N=971, Zero Training Overlap) ===")
d_ext4 <- rchop_os[cohort %in% c("GSE125966", "GSE87371", "GSE10846", "GSE98588") & !is.na(ipi_clean) & !is.na(TriAxisScore)]
specs_ext4 <- list(
  list(name = "COO (ABC/GCB/MHG)",              rhs = "coo_f",        cat = "Molecular_Standalone"),
  list(name = "LymphoMAP (2025 3-Class TME)",   rhs = "lm_f",         cat = "Molecular_Standalone"),
  list(name = "LGsig-like Proxy (4-Class)",     rhs = "lgsig_f",      cat = "Molecular_Standalone"),
  list(name = "LG7-RNA (7-Class Ridge)",        rhs = "rna_lg7_f",    cat = "Molecular_Standalone", ridge_cat = TRUE),
  list(name = "TriAxisScore (Frozen External)", rhs = "TriAxisScore", cat = "Our_Model_Standalone", single = TRUE, col = "TriAxisScore"),
  list(name = "R-IPI (Sehn 2007, 3-Tier)",      rhs = "R_IPI",        cat = "Clinical_IPI_Family",  single = TRUE, col = "R_IPI"),
  list(name = "IPI (Classic, 0-5)",             rhs = "ipi_clean",    cat = "Clinical_IPI_Family",  single = TRUE, col = "ipi_clean"),
  list(name = "IPI + COO",                      rhs = "ipi_clean + coo_f",        cat = "Combined_Comparator"),
  list(name = "IPI + LGsig-like Proxy",         rhs = "ipi_clean + lgsig_f",      cat = "Combined_Comparator"),
  list(name = "IPI + LG7-RNA (7-Class Ridge)",  rhs = "ipi_clean + rna_lg7_f",    cat = "Combined_Comparator", ridge_cat = TRUE),
  list(name = "IPI + TriAxisScore",             rhs = "ipi_clean + TriAxisScore", cat = "Our_Model_Combined"),
  list(name = "IPI + TriAxis (Dual+M_LDH)",     rhs = "ipi_clean + DualAxisScore + M_LDH_plat", cat = "Our_Model_Combined")
)
res_E1 <- run_arena(d_ext4, "Arena1_StrictlyExternal_4_RCHOP_N971", specs_ext4, stratified = TRUE)
print(res_E1$table[, .(Model, Category, N, C_index_OOF, AUC_3yr, AUC_5yr, Brier_3yr, LRT_p_Adding_TriAxis, p_boot_vs_TriAxis)])

# --- Arena 2 (PRIMARY HEADLINE): Strictly External Full IPI-Family (GSE10846+GSE98588, N=230, Zero Overlap!) ---
message("\n=== [3/5] Arena 2 (STRICTLY EXTERNAL): Full Clinical IPI-Family (GSE10846+GSE98588, N=230, Fixed 5.26y OS) ===")
d_ext_full <- rchop_os[cohort %in% c("GSE10846", "GSE98588") & !is.na(ipi_clean) & !is.na(NCCN_IPI) & !is.na(aaIPI) & !is.na(TriAxisScore)]
specs_full <- list(
  list(name = "COO (ABC/GCB/MHG)",              rhs = "coo_f",        cat = "Molecular_Standalone"),
  list(name = "LymphoMAP (2025 3-Class TME)",   rhs = "lm_f",         cat = "Molecular_Standalone"),
  list(name = "LGsig-like Proxy (4-Class)",     rhs = "lgsig_f",      cat = "Molecular_Standalone"),
  list(name = "LG7-RNA (7-Class Ridge)",        rhs = "rna_lg7_f",    cat = "Molecular_Standalone", ridge_cat = TRUE),
  list(name = "TriAxisScore (Frozen External)", rhs = "TriAxisScore", cat = "Our_Model_Standalone", single = TRUE, col = "TriAxisScore"),
  list(name = "R-IPI (Sehn 2007, 3-Tier)",      rhs = "R_IPI",        cat = "Clinical_IPI_Family",  single = TRUE, col = "R_IPI"),
  list(name = "aaIPI (Age-Adjusted, 0-3)",      rhs = "aaIPI",        cat = "Clinical_IPI_Family",  single = TRUE, col = "aaIPI"),
  list(name = "IPI (Classic, 0-5)",             rhs = "ipi_clean",    cat = "Clinical_IPI_Family",  single = TRUE, col = "ipi_clean"),
  list(name = "NCCN-IPI (Zhou 2014)",           rhs = "NCCN_IPI",     cat = "Clinical_IPI_Family",  single = TRUE, col = "NCCN_IPI"),
  list(name = "IPI + COO",                      rhs = "ipi_clean + coo_f",        cat = "Combined_Comparator"),
  list(name = "IPI + LGsig-like Proxy",         rhs = "ipi_clean + lgsig_f",      cat = "Combined_Comparator"),
  list(name = "IPI + TriAxisScore",             rhs = "ipi_clean + TriAxisScore", cat = "Our_Model_Combined"),
  list(name = "NCCN-IPI + COO",                 rhs = "NCCN_IPI + coo_f",         cat = "Combined_Comparator"),
  list(name = "NCCN-IPI + LGsig-like Proxy",    rhs = "NCCN_IPI + lgsig_f",       cat = "Combined_Comparator"),
  list(name = "NCCN-IPI + TriAxisScore",        rhs = "NCCN_IPI + TriAxisScore",  cat = "Our_Model_Combined")
)
res_E2 <- run_arena(d_ext_full, "Arena2_StrictlyExternal_FullIPI_GSE10846+GSE98588", specs_full, stratified = TRUE)
print(res_E2$table[, .(Model, Category, N, C_index_OOF, AUC_3yr, AUC_5yr, Brier_5yr, LRT_p_Adding_TriAxis, p_boot_vs_TriAxis)])

# --- Arena 3 (FAIR NESTED-CV): Gold-Standard DNA LymphGen 7-Class Head-to-Head (N=555) ---
message("\n=== [4/5] Arena 3 (STRICT NESTED-CV & REGULARIZED DNA-LG7): Gold-Standard DNA LymphGen 7-Class (N=555) ===")
d_dna <- rchop_os[!is.na(DNA_LG7_clean) & !is.na(ipi_clean) & !is.na(NCCN_IPI) & !is.na(TriAxisScore)]
specs_dna <- list(
  list(name = "COO (ABC/GCB/MHG)",                   rhs = "coo_f",            cat = "Molecular_Standalone"),
  list(name = "LymphoMAP (2025 3-Class TME)",        rhs = "lm_f",             cat = "Molecular_Standalone"),
  list(name = "LGsig-like Proxy (4-Class)",          rhs = "lgsig_f",          cat = "Molecular_Standalone"),
  list(name = "DNA LymphGen 7-Class (2-Tier Risk)",  rhs = "DNA_LG7_HighRisk", cat = "Molecular_Standalone", single = TRUE, col = "DNA_LG7_HighRisk"),
  list(name = "DNA LymphGen 7-Class (Ridge 7-Cls)",  rhs = "dna_lg7_f",        cat = "Molecular_Standalone", ridge_cat = TRUE),
  list(name = "LG7-RNA (7-Class Ridge)",             rhs = "rna_lg7_f",        cat = "Molecular_Standalone", ridge_cat = TRUE),
  list(name = "TriAxisScore (Strict Nested-CV)",     rhs = "TriAxisScore",     cat = "Our_Model_Standalone", nested_tri = TRUE),
  list(name = "IPI (Classic, 0-5)",                  rhs = "ipi_clean",        cat = "Clinical_IPI_Family",  single = TRUE, col = "ipi_clean"),
  list(name = "NCCN-IPI (Zhou 2014)",                rhs = "NCCN_IPI",         cat = "Clinical_IPI_Family",  single = TRUE, col = "NCCN_IPI"),
  list(name = "IPI + DNA LymphGen 7 (Ridge)",        rhs = "ipi_clean + dna_lg7_f", cat = "Combined_Comparator", ridge_cat = TRUE),
  list(name = "IPI + LGsig-like Proxy",              rhs = "ipi_clean + lgsig_f",   cat = "Combined_Comparator"),
  list(name = "IPI + TriAxis (Nested-CV)",           rhs = "ipi_clean + TriAxisScore", cat = "Our_Model_Combined", nested_tri = TRUE, clin_col = "ipi_clean"),
  list(name = "NCCN-IPI + DNA LymphGen 7 (Ridge)",   rhs = "NCCN_IPI + dna_lg7_f",  cat = "Combined_Comparator", ridge_cat = TRUE),
  list(name = "NCCN-IPI + TriAxis (Nested-CV)",      rhs = "NCCN_IPI + TriAxisScore", cat = "Our_Model_Combined", nested_tri = TRUE, clin_col = "NCCN_IPI")
)
res_B <- run_arena(d_dna, "Arena3_NestedCV_DNA_LymphGen7_N555", specs_dna, stratified = TRUE, use_nested_triaxis = TRUE)
print(res_B$table[, .(Model, Category, N, C_index_OOF, AUC_3yr, AUC_5yr, LRT_p_Adding_TriAxis, p_boot_vs_TriAxis)])

# --- Arena 4 (Young Age<=60 aaIPI: Strictly External N=200 + Pooled Nested-CV N=481) & Arena 5 (Limited-Stage smIPI, Nested-CV N=396) ---
d_y_ext <- rchop_os[cohort %in% c("GSE10846", "GSE87371", "GSE98588") & !is.na(aaIPI) & !is.na(age) & age <= 60 & !is.na(TriAxisScore)]
specs_y_ext <- list(
  list(name = "COO (ABC/GCB/MHG)",              rhs = "coo_f",        cat = "Molecular_Standalone"),
  list(name = "LGsig-like Proxy (4-Class)",     rhs = "lgsig_f",      cat = "Molecular_Standalone"),
  list(name = "TriAxisScore (Frozen External)", rhs = "TriAxisScore", cat = "Our_Model_Standalone", single = TRUE, col = "TriAxisScore"),
  list(name = "aaIPI (Age-Adjusted, 0-3)",      rhs = "aaIPI",        cat = "Clinical_IPI_Family",  single = TRUE, col = "aaIPI"),
  list(name = "aaIPI + COO",                    rhs = "aaIPI + coo_f",        cat = "Combined_Comparator"),
  list(name = "aaIPI + LGsig-like Proxy",       rhs = "aaIPI + lgsig_f",      cat = "Combined_Comparator"),
  list(name = "aaIPI + TriAxisScore",           rhs = "aaIPI + TriAxisScore", cat = "Our_Model_Combined")
)
res_Y_ext <- run_arena(d_y_ext, "Arena4a_StrictlyExternal_Young_aaIPI_N200", specs_y_ext, stratified = TRUE)
message("\n  --- Arena 4a: Strictly External Young DLBCL (Age <= 60, ZERO Training Overlap) ---")
print(res_Y_ext$table[, .(Model, N, Events, C_index_OOF, AUC_3yr, AUC_5yr, LRT_p_Adding_TriAxis)])

d_y_all <- rchop_os[!is.na(aaIPI) & !is.na(age) & age <= 60 & !is.na(TriAxisScore)]
specs_y_all <- list(
  list(name = "COO (ABC/GCB/MHG)",               rhs = "coo_f",        cat = "Molecular_Standalone"),
  list(name = "LymphoMAP (2025 3-Class TME)",    rhs = "lm_f",         cat = "Molecular_Standalone"),
  list(name = "LGsig-like Proxy (4-Class)",      rhs = "lgsig_f",      cat = "Molecular_Standalone"),
  list(name = "TriAxisScore (Strict Nested-CV)", rhs = "TriAxisScore", cat = "Our_Model_Standalone", nested_tri = TRUE),
  list(name = "aaIPI (Age-Adjusted, 0-3)",       rhs = "aaIPI",        cat = "Clinical_IPI_Family",  single = TRUE, col = "aaIPI"),
  list(name = "aaIPI + COO",                     rhs = "aaIPI + coo_f",        cat = "Combined_Comparator"),
  list(name = "aaIPI + LGsig-like Proxy",        rhs = "aaIPI + lgsig_f",      cat = "Combined_Comparator"),
  list(name = "aaIPI + TriAxis (Nested-CV)",     rhs = "aaIPI + TriAxisScore", cat = "Our_Model_Combined", nested_tri = TRUE, clin_col = "aaIPI")
)
res_Y_all <- run_arena(d_y_all, "Arena4b_NestedCV_Young_aaIPI_N481", specs_y_all, stratified = TRUE, use_nested_triaxis = TRUE)
message("\n  --- Arena 4b: Pooled 5-Cohort Young DLBCL (Age <= 60, Strict Nested-CV) ---")
print(res_Y_all$table[, .(Model, N, Events, C_index_OOF, AUC_3yr, AUC_5yr, LRT_p_Adding_TriAxis)])

d_sm <- rchop_os[!is.na(smIPI) & !is.na(TriAxisScore)]
specs_sm <- list(
  list(name = "COO (ABC/GCB/MHG)",               rhs = "coo_f",        cat = "Molecular_Standalone"),
  list(name = "LymphoMAP (2025 3-Class TME)",    rhs = "lm_f",         cat = "Molecular_Standalone"),
  list(name = "LGsig-like Proxy (4-Class)",      rhs = "lgsig_f",      cat = "Molecular_Standalone"),
  list(name = "TriAxisScore (Strict Nested-CV)", rhs = "TriAxisScore", cat = "Our_Model_Standalone", nested_tri = TRUE),
  list(name = "smIPI (Stage-Modified, 0-4)",     rhs = "smIPI",        cat = "Clinical_IPI_Family",  single = TRUE, col = "smIPI"),
  list(name = "NCCN-IPI (Stage I/II)",           rhs = "NCCN_IPI",     cat = "Clinical_IPI_Family",  single = TRUE, col = "NCCN_IPI"),
  list(name = "smIPI + COO",                     rhs = "smIPI + coo_f",        cat = "Combined_Comparator"),
  list(name = "smIPI + LGsig-like Proxy",        rhs = "smIPI + lgsig_f",      cat = "Combined_Comparator"),
  list(name = "smIPI + TriAxis (Nested-CV)",     rhs = "smIPI + TriAxisScore", cat = "Our_Model_Combined", nested_tri = TRUE, clin_col = "smIPI"),
  list(name = "NCCN-IPI + TriAxis (Nested-CV)",  rhs = "NCCN_IPI + TriAxisScore", cat = "Our_Model_Combined", nested_tri = TRUE, clin_col = "NCCN_IPI")
)
res_SM <- run_arena(d_sm, "Arena5_NestedCV_LimitedStage_smIPI_N396", specs_sm, stratified = TRUE, use_nested_triaxis = TRUE)
message("\n  --- Arena 5: Limited-Stage DLBCL (Stage I/II, smIPI 0-4, Strict Nested-CV) ---")
print(res_SM$table[, .(Model, N, Events, C_index_OOF, AUC_3yr, AUC_5yr, LRT_p_Adding_TriAxis)])

# Save master fair comparison table & updated prognostic matrix
all_comp_dt <- rbindlist(list(res_E1$table, res_E2$table, res_B$table, res_Y_ext$table, res_Y_all$table, res_SM$table), fill = TRUE)
fwrite(all_comp_dt, "results/phase4/comprehensive_mainstream_model_comparison.csv")
df[, row_idx_global := NULL]
fwrite(df, "data_processed/prognostic/master_triaxis_prognostic_4083.csv")

# ==============================================================================
# 4. Publication-Grade Figure 8: Strictly External & Nested-CV Panoramic Benchmark
# ==============================================================================
message("\n=== [5/5] Rendering Polished Figure 8 (Strictly External + Fair Nested-CV) ===")

cat_cols <- c(
  "Molecular_Standalone" = "#5D6D7E",
  "Our_Model_Standalone" = "#E67E22",
  "Clinical_IPI_Family"  = "#2980B9",
  "Combined_Comparator"  = "#8E44AD",
  "Our_Model_Combined"   = "#C0392B"
)
cat_lbls <- c(
  "Molecular_Standalone" = "Mainstream Molecular Only",
  "Our_Model_Standalone" = "TriAxisScore (Standalone)",
  "Clinical_IPI_Family"  = "Clinical IPI Family Only",
  "Combined_Comparator"  = "Clinical + Mainstream Molecular",
  "Our_Model_Combined"   = "Clinical + TriAxis (Ours)"
)

# Panel A: Strictly External Full IPI-Family Leaderboard (GSE10846 + GSE98588, n=230, ZERO Training Overlap!)
p8A_dt <- copy(res_E2$table)
p8A <- ggplot(p8A_dt, aes(x = reorder(Model, C_index_OOF), y = C_index_OOF, color = Category)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey65") +
  geom_errorbar(aes(ymin = C_lo, ymax = C_hi), width = 0.25, linewidth = 0.7) +
  geom_point(size = 2.9) +
  geom_text(aes(y = C_hi + 0.008, label = sprintf("%.3f", C_index_OOF)),
            hjust = 0, size = 2.55, fontface = "bold", show.legend = FALSE) +
  coord_flip(ylim = c(0.47, 0.87)) +
  scale_color_manual(values = cat_cols, labels = cat_lbls) +
  theme_classic(base_size = 8.9) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 9.8)) +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = sprintf("A. Strictly External Full IPI-Family Arena (GSE10846+GSE98588, n=%d, Zero Overlap)", nrow(d_ext_full)),
       x = NULL, y = "Stratified C-Index (95% CI)")

# Panel B: Fair Nested-CV Gold-Standard DNA LymphGen 7-Class Arena (n=555, Ridge-Regularized DNA-LG7!)
p8B_dt <- copy(res_B$table)
p8B <- ggplot(p8B_dt, aes(x = reorder(Model, C_index_OOF), y = C_index_OOF, color = Category)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey65") +
  geom_errorbar(aes(ymin = C_lo, ymax = C_hi), width = 0.25, linewidth = 0.7) +
  geom_point(size = 2.9) +
  geom_text(aes(y = C_hi + 0.008, label = sprintf("%.3f", C_index_OOF)),
            hjust = 0, size = 2.55, fontface = "bold", show.legend = FALSE) +
  coord_flip(ylim = c(0.47, 0.81)) +
  scale_color_manual(values = cat_cols, labels = cat_lbls) +
  theme_classic(base_size = 8.9) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 9.8)) +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = sprintf("B. Strict Nested-CV DNA LymphGen 7-Class Arena (n=%d, Ridge-Regularized)", nrow(d_dna)),
       x = NULL, y = "Strict Nested 10-Fold OOF C-Index (95% CI)")

# Panel C: Strictly External Sub-Arenas (External 4 R-CHOP n=971, External Young aaIPI n=200, Nested-CV Stage I/II smIPI n=396)
sub_c <- rbindlist(list(
  res_E1$table[Model %in% c("COO (ABC/GCB/MHG)", "LGsig-like Proxy (4-Class)", "TriAxisScore (Frozen External)", "IPI (Classic, 0-5)", "IPI + LGsig-like Proxy", "IPI + TriAxis (Dual+M_LDH)")][, SubArena := sprintf("Strictly External 4 R-CHOP\nIPI Arena (n=%d, Zero Overlap)", nrow(d_ext4))],
  res_Y_ext$table[Model %in% c("COO (ABC/GCB/MHG)", "LGsig-like Proxy (4-Class)", "TriAxisScore (Frozen External)", "aaIPI (Age-Adjusted, 0-3)", "aaIPI + LGsig-like Proxy", "aaIPI + TriAxisScore")][, SubArena := sprintf("Strictly External Young (<=60)\naaIPI Arena (n=%d, Zero Overlap)", nrow(d_y_ext))],
  res_SM$table[Model %in% c("COO (ABC/GCB/MHG)", "LGsig-like Proxy (4-Class)", "TriAxisScore (Strict Nested-CV)", "smIPI (Stage-Modified, 0-4)", "smIPI + LGsig-like Proxy", "smIPI + TriAxis (Nested-CV)")][, SubArena := sprintf("Limited-Stage (Stage I/II)\nsmIPI Arena (n=%d, Nested-CV)", nrow(d_sm))]
))
sub_c[, ShortModel := fcase(
  grepl("^COO", Model), "COO",
  grepl("^LGsig", Model), "LGsig-like\nProxy",
  grepl("^TriAxisScore", Model), "TriAxis\n(Only)",
  grepl("^(smIPI|aaIPI|IPI) \\(", Model), "Clinical\nIPI/aa/sm",
  grepl("\\+ LGsig", Model), "Clin +\nProxy",
  grepl("\\+ TriAxis", Model), "Clin +\nTriAxis"
)]
sub_c[, ShortModel := factor(ShortModel, levels = c("COO", "LGsig-like\nProxy", "TriAxis\n(Only)", "Clinical\nIPI/aa/sm", "Clin +\nProxy", "Clin +\nTriAxis"))]
sub_c[, SubArena := factor(SubArena, levels = unique(SubArena))]
p8C <- ggplot(sub_c, aes(x = ShortModel, y = C_index_OOF, fill = Category)) +
  geom_col(width = 0.68, alpha = 0.90) +
  geom_text(aes(label = sprintf("%.3f", C_index_OOF)), vjust = -0.35, size = 2.5, fontface = "bold") +
  facet_wrap(~ SubArena, ncol = 3) +
  scale_fill_manual(values = cat_cols, labels = cat_lbls) +
  coord_cartesian(ylim = c(0.48, 0.84)) +
  theme_classic(base_size = 8.8) +
  theme(axis.text.x = element_text(angle = 28, hjust = 1), legend.position = "none",
        plot.title = element_text(face = "bold", size = 9.8),
        strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1"),
        strip.text = element_text(face = "bold", size = 8.4)) +
  labs(title = "C. Strictly External 4-Cohort IPI, Strictly External Young aaIPI & Limited-Stage smIPI Arenas",
       x = NULL, y = "Honest OOF / Frozen C-Index")

# Panel D: Dynamic 1-to-5 Year Time-Dependent AUROC in Strictly External Full-IPI Arena (n=230, Zero Overlap!)
t_models <- c("COO (ABC/GCB/MHG)", "LGsig-like Proxy (4-Class)", "TriAxisScore (Frozen External)",
              "IPI (Classic, 0-5)", "NCCN-IPI (Zhou 2014)", "NCCN-IPI + TriAxisScore")
t_dt <- melt(res_E2$table[Model %in% t_models, .(Model, `1` = AUC_1yr, `2` = AUC_2yr, `3` = AUC_3yr, `4` = AUC_4yr, `5` = AUC_5yr)],
             id.vars = "Model", variable.name = "Year", value.name = "AUROC")
t_dt[, Year := as.numeric(as.character(Year))]
t_dt[, Model := factor(Model, levels = rev(t_models))]
p8D <- ggplot(t_dt[!is.na(AUROC)], aes(x = Year, y = AUROC, color = Model, linetype = grepl("TriAxis", Model))) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2.6) +
  scale_linetype_manual(values = c("FALSE" = "dashed", "TRUE" = "solid"), guide = "none") +
  scale_color_manual(values = c(
    "NCCN-IPI + TriAxisScore"         = "#C0392B",
    "NCCN-IPI (Zhou 2014)"            = "#1F4E79",
    "IPI (Classic, 0-5)"              = "#2980B9",
    "TriAxisScore (Frozen External)"  = "#E67E22",
    "LGsig-like Proxy (4-Class)"      = "#8E44AD",
    "COO (ABC/GCB/MHG)"               = "#7F8C8D"
  )) +
  coord_cartesian(ylim = c(0.55, 0.87)) +
  theme_classic(base_size = 9.0) +
  theme(legend.position = "right", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 9.8)) +
  labs(title = sprintf("D. Dynamic 1–5 Yr AUROC (Strictly External GSE10846+GSE98588, n=%d)", nrow(d_ext_full)),
       x = "Follow-Up Horizon (Years)", y = "Time-Dependent AUROC (timeROC)")

# Wrap top & bottom independently to prevent any patchwork y-axis misalignment!
top8 <- wrap_plots(p8A, p8B, ncol = 2, widths = c(1.04, 1.0))
bot8 <- wrap_plots(p8C, p8D, ncol = 2, widths = c(1.12, 1.0))
fig8 <- (top8 / bot8) + plot_layout(heights = c(1.25, 1.0))

ggsave("results/phase4/Fig8_Comprehensive_Model_Comparison_IPI_COO_LymphGen.pdf", fig8, width = 18.5, height = 12.6)
ggsave("results/phase4/Fig8_Comprehensive_Model_Comparison_IPI_COO_LymphGen.png", fig8, width = 18.5, height = 12.6, dpi = 300)
message("\n[DONE] Upgraded Fair & Nested-CV Comprehensive Model Comparison & Figure 8 complete!")
