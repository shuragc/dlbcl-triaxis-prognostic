#!/usr/bin/env Rscript
# ==============================================================================
# Phase 4A-Polish: Fix GSE34771 PCNSL exact interval survival times (years,
#   not divided by 12!) & re-render crisp Figure 6 (exact p-value formatting
#   + within-PCNSL median split on exact 0-3.5 yr axis)
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

# Parse exact GSE34771 survival intervals from raw GEO metadata
g34_raw <- fread("data_audit/geo_GSE34771_metadata.csv")
g34_raw[, exact_os_years := fcase(
  grepl("less than 1", tolower(`survival time`)), 0.5,
  grepl("1-2", tolower(`survival time`)), 1.5,
  grepl("2-3", tolower(`survival time`)), 2.5,
  grepl("more than 3", tolower(`survival time`)), 3.5,
  default = NA_real_
)]
g34_raw[, exact_os_event := fifelse(tolower(outcome) == "dead", 1L,
                            fifelse(tolower(outcome) == "alive", 0L, NA_integer_))]
cat("GSE34771 exact survival time distribution (years):\n")
print(g34_raw[, .N, by = .(`survival time`, exact_os_years, exact_os_event)][order(exact_os_years)])

# Update GSE34771_clinical.csv, master_bulk_clinical.csv, master_triaxis_prognostic_4083.csv
fix_tbl <- function(path) {
  dt <- fread(path, data.table = TRUE)
  idx <- match(dt$sample_id, g34_raw$geo_accession)
  hit <- which(!is.na(idx) & dt$cohort == "GSE34771")
  if (length(hit) > 0) {
    dt[hit, `:=`(
      os_time_years = g34_raw$exact_os_years[idx[hit]],
      os_event      = g34_raw$exact_os_event[idx[hit]]
    )]
    fwrite(dt, path)
  }
  dt
}
fix_tbl("data_processed/clinical/GSE34771_clinical.csv")
fix_tbl("data_processed/clinical/master_bulk_clinical.csv")
fix_tbl("data_processed/tme/master_clinical_tme_lymphomap.csv")
fix_tbl("data_processed/triaxis/master_triaxis_4083_dlbcl.csv")
df <- fix_tbl("data_processed/prognostic/master_triaxis_prognostic_4083.csv")

# Recompute exact PCNSL validation row on corrected interval years!
pcnsl <- df[cohort == "GSE34771" & !is.na(os_time_years) & os_time_years > 0 & !is.na(os_event)]
pcnsl[, pcnsl_med_grp := factor(ifelse(TriAxisScore >= median(TriAxisScore), "Above PCNSL Median", "Below PCNSL Median"),
                                levels = c("Below PCNSL Median", "Above PCNSL Median"))]
cf_p <- summary(coxph(Surv(os_time_years, os_event) ~ TriAxisScore, data = pcnsl))
cc_p <- concordance(Surv(os_time_years, os_event) ~ TriAxisScore, data = pcnsl, reverse = TRUE)
sd_p <- survdiff(Surv(os_time_years, os_event) ~ pcnsl_med_grp, data = pcnsl)
p_lr_p <- pchisq(sd_p$chisq, df = 1, lower.tail = FALSE)
cat(sprintf("\nCorrected GSE34771 PCNSL (n=%d, events=%d, %d/%d above Nodal High-Risk cutoff):\n  HR/SD=%.3f (95%% CI %.2f-%.2f, p=%.3g) | C-index=%.4f | Median-split log-rank p=%.3g\n",
            nrow(pcnsl), sum(pcnsl$os_event == 1), sum(pcnsl$TriAxis_RiskGroup == "High Risk"), nrow(pcnsl),
            cf_p$conf.int[1,1], cf_p$conf.int[1,3], cf_p$conf.int[1,4], cf_p$coefficients[1,5],
            cc_p$concordance, p_lr_p))

# Update triaxis_6cohort_validation_metrics.csv PCNSL row
val_dt <- fread("results/phase4/triaxis_6cohort_validation_metrics.csv")
val_dt[Cohort == "Ext_PCNSL_Separate: GSE34771 (HD-MTX)", `:=`(
  HR_per_SD = round(cf_p$conf.int[1,1], 3),
  HR_lo     = round(cf_p$conf.int[1,3], 3),
  HR_hi     = round(cf_p$conf.int[1,4], 3),
  Cox_p     = signif(cf_p$coefficients[1,5], 3),
  C_index   = round(cc_p$concordance, 4),
  C_se      = round(sqrt(cc_p$var), 4),
  LogRank_3grp_p = signif(p_lr_p, 3)
)]
fwrite(val_dt, "results/phase4/triaxis_6cohort_validation_metrics.csv")

# Re-render polished Figure 6!
locked_coef_dt <- fread("results/phase4/triaxis_cox_locked_coefficients.csv")
df[, rchop_flag := toupper(as.character(is_rchop_like)) == "TRUE"]
df[, surv_ok := !is.na(os_time_years) & os_time_years > 0 & !is.na(os_event)]
idx_train <- which(df$cohort %in% c("GSE181063", "NCICCR-DLBCL") & df$rchop_flag & df$surv_ok)
idx_ext_r <- which(df$cohort %in% c("GSE125966", "GSE10846", "GSE87371", "GSE98588", "GSE23501") & df$rchop_flag & df$surv_ok)

f_dt <- copy(locked_coef_dt)
f_dt[, feat_lbl := gsub("_x_", " × ", paste0(feature, " (", boot_sel_pct, "% boot)"))]
p6A <- ggplot(f_dt, aes(x = reorder(feat_lbl, HR), y = HR, color = block)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = HR_lo, ymax = HR_hi), width = 0.25, linewidth = 0.8) +
  geom_point(size = 3.2) +
  geom_text(aes(y = HR_hi * 1.03, label = sprintf("HR=%.2f (p=%.2g)", HR, p_value)),
            hjust = 0, size = 2.7, fontface = "bold", show.legend = FALSE) +
  coord_flip(ylim = c(min(f_dt$HR_lo) * 0.9, max(f_dt$HR_hi) * 1.38)) +
  scale_color_manual(values = c("Axis1_LG7"="#2980B9","Axis2_SiteTME"="#27AE60","Axis3_LDH"="#C0392B","Interaction_2ndOrder"="#8E44AD")) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.3)) +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = "A. Tri-Axis Stratified Cox Effects (Training N=975, 1,000 Bootstraps)",
       x = NULL, y = "Hazard Ratio per 1 SD (95% CI)")

make_km_panel <- function(dt_sub, title_txt, tmax = 8, strat = FALSE) {
  d <- dt_sub[!is.na(os_time_years) & os_time_years > 0 & !is.na(os_event) & !is.na(TriAxis_RiskGroup)]
  S <- Surv(d$os_time_years, d$os_event)
  km <- survfit(S ~ TriAxis_RiskGroup, data = d)
  sd_t <- if (strat) survdiff(S ~ TriAxis_RiskGroup + strata(cohort), data = d) else survdiff(S ~ TriAxis_RiskGroup, data = d)
  p_lr <- pchisq(sd_t$chisq, df = max(1, length(unique(d$TriAxis_RiskGroup)) - 1), lower.tail = FALSE)
  p_str <- if (p_lr < 1e-16) "p < 1e-16" else sprintf("p = %.2g", p_lr)
  cc <- if (strat) concordance(S ~ TriAxisScore + strata(cohort), data = d, reverse = TRUE)$concordance else concordance(S ~ TriAxisScore, data = d, reverse = TRUE)$concordance
  kdf <- data.table(time = km$time, surv = km$surv, strata = rep(names(km$strata), km$strata))
  kdf[, grp := sub("^TriAxis_RiskGroup=", "", strata)]
  t0 <- data.table(time = 0, surv = 1, strata = names(km$strata), grp = sub("^TriAxis_RiskGroup=", "", names(km$strata)))
  kdf <- rbind(t0, kdf)[time <= tmax]
  cnts <- d[, .N, by = TriAxis_RiskGroup]
  lmap <- setNames(paste0(cnts$TriAxis_RiskGroup, " (n=", cnts$N, ")"), as.character(cnts$TriAxis_RiskGroup))
  kdf[, grp_lbl := factor(lmap[grp], levels = lmap[c("Low Risk", "Intermediate Risk", "High Risk")])]
  ggplot(kdf, aes(x = time, y = surv * 100, color = grp_lbl)) +
    geom_step(linewidth = 1.0) +
    scale_color_manual(values = c("#2980B9", "#F39C12", "#C0392B")) +
    coord_cartesian(xlim = c(0, tmax), ylim = c(20, 100)) +
    theme_classic(base_size = 9.2) +
    theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.0)) +
    guides(color = guide_legend(ncol = 1)) +
    annotate("text", x = tmax * 0.03, y = 24, hjust = 0, size = 2.9, fontface = "bold",
             label = sprintf("Log-rank %s | C-index = %.3f", p_str, cc)) +
    labs(title = title_txt, x = "Years", y = "Overall Survival (%)")
}

p6B <- make_km_panel(df[idx_train], "B. Training OOF R-CHOP (GSE181063+NCICCR, n=975)", tmax = 8, strat = TRUE)
p6C <- make_km_panel(df[idx_ext_r], "C. Pooled 5 External R-CHOP Cohorts (n=1,105, Zero-Refit)", tmax = 8, strat = TRUE)
p6D <- make_km_panel(df[cohort == "GSE125966" & rchop_flag], "D. External RNA-seq RCT: GOYA OS (GSE125966, n=553)", tmax = 5)
p6E <- make_km_panel(df[cohort == "GSE10846" & rchop_flag & surv_ok], "E. External R-CHOP: GSE10846 (n=232)", tmax = 8)

# Panel F: Corrected GSE34771 PCNSL (exact 0-3.5 yr intervals, split by within-PCNSL median; 28/30=93% > Nodal High-Risk!)
km_p <- survfit(Surv(os_time_years, os_event) ~ pcnsl_med_grp, data = pcnsl)
kdf_p <- data.table(time = km_p$time, surv = km_p$surv, strata = rep(names(km_p$strata), km_p$strata))
kdf_p[, grp := sub("^pcnsl_med_grp=", "", strata)]
t0_p <- data.table(time = 0, surv = 1, strata = names(km_p$strata), grp = sub("^pcnsl_med_grp=", "", names(km_p$strata)))
kdf_p <- rbind(t0_p, kdf_p)
kdf_p[, grp_lbl := factor(ifelse(grp == "Above PCNSL Median", "Above PCNSL Median (n=15)", "Below PCNSL Median (n=15)"),
                          levels = c("Below PCNSL Median (n=15)", "Above PCNSL Median (n=15)"))]
p6F <- ggplot(kdf_p, aes(x = time, y = surv * 100, color = grp_lbl)) +
  geom_step(linewidth = 1.05) +
  scale_color_manual(values = c("#E67E22", "#8E1600")) +
  coord_cartesian(xlim = c(0, 3.8), ylim = c(0, 100)) +
  theme_classic(base_size = 9.2) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.0)) +
  guides(color = guide_legend(ncol = 1)) +
  annotate("text", x = 0.1, y = 10, hjust = 0, size = 2.8, fontface = "bold",
           label = sprintf("28/30 (93%%) score Nodal High-Risk\nHR/SD = %.2f (p=%.2f) | C = %.3f",
                           cf_p$conf.int[1,1], cf_p$coefficients[1,5], cc_p$concordance)) +
  labs(title = "F. Independent PCNSL (GSE34771, HD-MTX, n=30, Separate)", x = "Years (Interval Midpoints)", y = "Overall Survival (%)")

ext_for <- val_dt[Cohort %in% c(
  "Train_Pooled_OOF (GSE181063+NCICCR)", "External_Pooled_5_RCHOP (Zero-Refit)",
  "Ext_RCHOP: GSE125966", "Ext_RCHOP: GSE10846", "Ext_RCHOP: GSE87371",
  "Ext_RCHOP: GSE98588", "Ext_RCHOP: GSE23501", "External_Pooled_RCHOP_PFS",
  "Ext_PCNSL_Separate: GSE34771 (HD-MTX)"
)]
ext_for[, lbl := paste0(Cohort, " [", Endpoint, ", n=", N, "]")]
p6G <- ggplot(ext_for, aes(x = reorder(lbl, C_index), y = C_index, color = grepl("^Train", Cohort))) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey60") +
  geom_errorbar(aes(ymin = C_index - 1.96 * C_se, ymax = pmin(1.0, C_index + 1.96 * C_se)), width = 0.25, linewidth = 0.75) +
  geom_point(size = 3.0) +
  geom_text(aes(y = pmin(1.0, C_index + 1.96 * C_se) + 0.015,
                label = sprintf("C=%.3f | HR=%.2f", C_index, HR_per_SD)),
            hjust = 0, size = 2.6, fontface = "bold", show.legend = FALSE) +
  coord_flip(ylim = c(0.48, 1.08)) +
  scale_color_manual(values = c("TRUE"="#2C3E50","FALSE"="#C0392B"),
                     labels = c("Zero-Refit External Validation", "Training Honest OOF")) +
  theme_classic(base_size = 9.0) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.2)) +
  labs(title = "G. Multi-Cohort External Discrimination (Harrell's C-index & HR/SD)",
       x = NULL, y = "Harrell's C-index (95% CI)")

fig6 <- ((p6A | p6G) / (p6B | p6C | p6D) / (p6E | p6F)) + plot_layout(heights = c(1.15, 1.05, 0.95))
ggsave("results/phase4/Fig6_TriAxis_Cox_Model_and_6Cohort_Validation.pdf", fig6, width = 17, height = 14.5)
ggsave("results/phase4/Fig6_TriAxis_Cox_Model_and_6Cohort_Validation.png", fig6, width = 17, height = 14.5, dpi = 300)
message("[DONE] Fixed GSE34771 PCNSL survival units & polished Figure 6!")
