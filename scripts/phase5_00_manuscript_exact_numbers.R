#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

df <- fread("data_processed/prognostic/master_triaxis_prognostic_4083.csv")
df[, rchop := toupper(as.character(is_rchop_like)) == "TRUE"]
df[, surv_ok := !is.na(os_time_years) & os_time_years > 0 & !is.na(os_event)]

# 1. Exact demographics & median follow-up (reverse KM) across all 15 cohorts
rev_km_med <- function(t, e) {
  ok <- !is.na(t) & t > 0 & !is.na(e)
  if (sum(ok) < 5) return(NA_real_)
  km <- survfit(Surv(t[ok], 1 - e[ok]) ~ 1)
  m <- summary(km)$table["median"]
  if (is.na(m)) round(median(t[ok]), 2) else round(as.numeric(m), 2)
}

coh_tbl <- df[, .(
  N_pure_DLBCL = .N,
  Modality = modality[1],
  Platform = platform[1],
  N_RCHOP = sum(rchop, na.rm = TRUE),
  N_OS = sum(surv_ok, na.rm = TRUE),
  Events_OS = sum(os_event[surv_ok] == 1, na.rm = TRUE),
  Med_FU_yr = rev_km_med(os_time_years[surv_ok], os_event[surv_ok]),
  Med_Age = round(median(age, na.rm = TRUE), 1),
  Pct_Male = round(100 * mean(tolower(sex) %in% c("male", "m"), na.rm = TRUE), 1),
  With_LG7 = sum(!is.na(lymphgen_7) & lymphgen_7 != ""),
  With_Site = sum(site_domain %in% c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa", "Other_Extranodal")),
  With_LDH = sum(ldh_binary %in% c("normal", "raised")),
  With_IPI = sum(!is.na(ipi_clean))
), by = cohort][order(-N_pure_DLBCL)]
print(coh_tbl)
fwrite(coh_tbl, "results/phase4/Table1_cohort_summary_exact.csv")

# 2. Exact baseline hazards H0(t) for Training-Frozen M4 (IPI + TriAxisScore) for interactive calculator!
tr_r  <- df[cohort %in% c("GSE181063", "NCICCR-DLBCL") & rchop & surv_ok & !is.na(ipi_clean)]
ext_r <- df[cohort %in% c("GSE125966", "GSE10846", "GSE87371", "GSE98588") & rchop & surv_ok & !is.na(ipi_clean)]
m_calc_tr  <- coxph(Surv(os_time_years, os_event) ~ ipi_clean + TriAxisScore, data = tr_r)
b_tr <- coef(m_calc_tr)
lp_ext <- b_tr["ipi_clean"] * ext_r$ipi_clean + b_tr["TriAxisScore"] * ext_r$TriAxisScore
exact_H0 <- function(tt, ee, lp, t0) {
  ev_ts <- sort(unique(tt[ee == 1 & tt <= t0]))
  if (length(ev_ts) == 0) return(0)
  elp <- exp(lp)
  sum(vapply(ev_ts, function(et) sum(tt == et & ee == 1) / sum(elp[tt >= et]), numeric(1)))
}
cat("\n=== Calculator Calibration Parameters (Frozen Train M4 Slopes + External CITL Baseline, N=971) ===\n")
print(summary(m_calc_tr)$coefficients)
for (tt in c(1, 2, 3, 5)) {
  cat(sprintf("  H0_CITL(%.0f yr, frozen train slopes) = %.5f\n", tt, exact_H0(ext_r$os_time_years, ext_r$os_event, lp_ext, tt)))
}

# 3. Exact Locked Hierarchical Ridge Cox Model Parameters + tertile cutoffs
mods <- readRDS("data_processed/prognostic/triaxis_cox_models.rds")
cat("\n=== Locked Formula Exact Constants ===\n")
cat(sprintf("mu_score = %.6f | sd_score = %.6f | cuts = (%.4f, %.4f)\n",
            mods$mu_score, mods$sd_score, mods$cuts_tr[1], mods$cuts_tr[2]))
print(round(mods$beta_full[order(-abs(mods$beta_full))], 5))

# 4. Exact single-cell totals
cat("\n=== Exact Counts Check ===\n")
cat(sprintf("Total pure DLBCL aligned: %d | R-CHOP Train: %d | Ext 5 R-CHOP: %d | Ext PCNSL: %d\n",
            nrow(df),
            sum(df$cohort %in% c("GSE181063", "NCICCR-DLBCL") & df$rchop & df$surv_ok),
            sum(df$cohort %in% c("GSE125966", "GSE10846", "GSE87371", "GSE98588", "GSE23501") & df$rchop & df$surv_ok),
            sum(df$cohort == "GSE34771" & df$surv_ok)))
cat("Site domain exact counts (all 4,083):\n")
print(df[site_domain %in% c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa", "Other_Extranodal"), .N, by = site_domain])
