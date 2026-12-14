#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

calc_auroc <- function(scores, binary_y) {
  ok <- !is.na(scores) & !is.na(binary_y)
  s <- as.numeric(scores[ok]); y <- as.integer(binary_y[ok])
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (n1 < 2 || n0 < 2) return(NA_real_)
  r <- rank(s, ties.method = "average")
  (sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * as.numeric(n0))
}

calc_auroc_ci <- function(scores, binary_y, n_boot = 800) {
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
  qs <- unname(quantile(bvals, c(0.025, 0.975), na.rm = TRUE))
  c(auc = round(auc0, 4), lo = round(qs[1], 4), hi = round(qs[2], 4))
}

master <- fread("data_processed/tme/master_clinical_tme_lymphomap.csv")
a1     <- fread("data_processed/triaxis/axis1_lg7_rna_scores.csv")
m_full <- merge(master, a1, by = c("cohort", "sample_id"), sort = FALSE)
models <- readRDS("data_processed/triaxis/axis1_lg7_models.rds")
core_eval_dt <- fread("results/phase3/axis1_lg7_4core_validation.csv")
site_lg7     <- fread("results/phase3/axis1_lg7_rna_by_site_sanity.csv")
tcga_val_full <- fread("data_processed/triaxis/tcga_genomic_validation.csv")

# Recompute exact 95% CIs for all 3 orthogonal axes + GSE117556 MHG (lymphgen_raw == "MHG"!)
rows <- list()

# 1. g_MYC_DZ
tr_myc <- m_full[
  (cohort == "NCICCR-DLBCL" & (lymphgen_7 == "EZB-MYC+" | dbl_hit_call == "POS" | lymphgen_7 == "EZB-MYC-" | (coo == "GCB" & dbl_hit_call == "NEG"))) |
  (cohort == "GSE181063" & (lymphgen_7 == "EZB-MYC+" | coo == "MHG" | lymphgen_7 == "EZB-MYC-" | coo == "GCB"))
]
y_myc_tr <- as.integer(tr_myc$lymphgen_7 == "EZB-MYC+" | tr_myc$dbl_hit_call == "POS" | tr_myc$coo == "MHG")
oof_myc  <- models$fit_myc$fit.preval[, which.min(models$fit_myc$cvm)]
ci <- calc_auroc_ci(oof_myc, y_myc_tr)
rows[[1]] <- data.table(axis="g_MYC_DZ", eval_set="OOF (NCICCR+GSE181063)", n_pos=sum(y_myc_tr==1), n_neg=sum(y_myc_tr==0), AUROC=ci["auc"], CI_lo=ci["lo"], CI_hi=ci["hi"])

# External GSE117556 MHG (REMoDL-B N=928 completely unseen!)
g117 <- m_full[cohort == "GSE117556"]
y117_mhg <- as.integer(g117$lymphgen_raw == "MHG")
ci <- calc_auroc_ci(g117$g_MYC_DZ, y117_mhg)
rows[[2]] <- data.table(axis="g_MYC_DZ", eval_set="Ext GSE117556 MHG vs All", n_pos=sum(y117_mhg==1), n_neg=sum(y117_mhg==0), AUROC=ci["auc"], CI_lo=ci["lo"], CI_hi=ci["hi"])

g117_gcb <- g117[coo == "GCB" | lymphgen_raw == "MHG"]
y117_gcb <- as.integer(g117_gcb$lymphgen_raw == "MHG")
ci <- calc_auroc_ci(g117_gcb$g_MYC_DZ, y117_gcb)
rows[[3]] <- data.table(axis="g_MYC_DZ", eval_set="Ext GSE117556 MHG vs GCB", n_pos=sum(y117_gcb==1), n_neg=sum(y117_gcb==0), AUROC=ci["auc"], CI_lo=ci["lo"], CI_hi=ci["hi"])

ext_dh <- m_full[cohort %in% c("TCGA-DLBC", "CTSP-DLBCL1") & (dbl_hit_call %in% c("POS", "NEG") | lymphgen_7 %in% c("EZB-MYC+", "EZB-MYC-"))]
y_dh <- as.integer(ext_dh$dbl_hit_call == "POS" | ext_dh$lymphgen_7 == "EZB-MYC+")
ci <- calc_auroc_ci(ext_dh$g_MYC_DZ, y_dh)
rows[[4]] <- data.table(axis="g_MYC_DZ", eval_set="Ext TCGA+CTSP DblHit", n_pos=sum(y_dh==1, na.rm=TRUE), n_neg=sum(y_dh==0, na.rm=TRUE), AUROC=ci["auc"], CI_lo=ci["lo"], CI_hi=ci["hi"])

# 2. g_N1
tr_n1 <- m_full[cohort %in% c("NCICCR-DLBCL", "GSE181063") & !is.na(lymphgen_7) & lymphgen_7 != "" & lymphgen_7 != "Other"]
y_n1_tr <- as.integer(tr_n1$lymphgen_7 == "N1" | grepl("N1", tr_n1$lymphgen_raw))
oof_n1 <- models$fit_n1$fit.preval[, which.min(models$fit_n1$cvm)]
ci <- calc_auroc_ci(oof_n1, y_n1_tr)
rows[[5]] <- data.table(axis="g_N1", eval_set="OOF (NCICCR+GSE181063)", n_pos=sum(y_n1_tr==1), n_neg=sum(y_n1_tr==0), AUROC=ci["auc"], CI_lo=ci["lo"], CI_hi=ci["hi"])

ext_n1 <- m_full[cohort %in% c("GSE98588", "TCGA-DLBC", "CTSP-DLBCL1") & !is.na(lymphgen_7) & lymphgen_7 != "" & lymphgen_7 != "Other"]
y_n1_ex <- as.integer(ext_n1$lymphgen_7 == "N1" | grepl("N1", ext_n1$lymphgen_raw))
ci <- calc_auroc_ci(ext_n1$g_N1, y_n1_ex)
rows[[6]] <- data.table(axis="g_N1", eval_set="Ext Pooled (GSE98588+TCGA+CTSP)", n_pos=sum(y_n1_ex==1), n_neg=sum(y_n1_ex==0), AUROC=ci["auc"], CI_lo=ci["lo"], CI_hi=ci["hi"])

# 3. g_A53
tr_a53 <- m_full[cohort == "NCICCR-DLBCL" & !is.na(lymphgen_7) & lymphgen_7 != "" & lymphgen_7 != "Other"]
y_a53_tr <- as.integer(tr_a53$lymphgen_7 == "A53" | grepl("A53", tr_a53$lymphgen_raw))
oof_a53 <- models$fit_a53$fit.preval[, which.min(models$fit_a53$cvm)]
ci <- calc_auroc_ci(oof_a53, y_a53_tr)
rows[[7]] <- data.table(axis="g_A53", eval_set="OOF (NCICCR)", n_pos=sum(y_a53_tr==1), n_neg=sum(y_a53_tr==0), AUROC=ci["auc"], CI_lo=ci["lo"], CI_hi=ci["hi"])

g98 <- m_full[cohort == "GSE98588"]
g98_w <- g98[!is.na(lymphgen_7) & lymphgen_7 != "" & lymphgen_7 != "Other"]
ci <- calc_auroc_ci(g98_w$g_A53, as.integer(grepl("A53", g98_w$lymphgen_raw)))
rows[[8]] <- data.table(axis="g_A53", eval_set="Ext GSE98588 Wright A53", n_pos=sum(grepl("A53", g98_w$lymphgen_raw)), n_neg=sum(!grepl("A53", g98_w$lymphgen_raw)), AUROC=ci["auc"], CI_lo=ci["lo"], CI_hi=ci["hi"])

g98_c2 <- g98[chapuy_cluster %in% c("C1","C2","C3","C4","C5")]
ci <- calc_auroc_ci(g98_c2$g_A53, as.integer(g98_c2$chapuy_cluster == "C2"))
rows[[9]] <- data.table(axis="g_A53", eval_set="Ext GSE98588 Chapuy C2", n_pos=sum(g98_c2$chapuy_cluster=="C2"), n_neg=sum(g98_c2$chapuy_cluster!="C2"), AUROC=ci["auc"], CI_lo=ci["lo"], CI_hi=ci["hi"])

ext_a53 <- m_full[cohort %in% c("CTSP-DLBCL1", "TCGA-DLBC") & !is.na(lymphgen_7) & lymphgen_7 != "" & lymphgen_7 != "Other"]
ci <- calc_auroc_ci(ext_a53$g_A53, as.integer(grepl("A53", ext_a53$lymphgen_raw)))
rows[[10]] <- data.table(axis="g_A53", eval_set="Ext CTSP+TCGA Wright A53", n_pos=sum(grepl("A53", ext_a53$lymphgen_raw)), n_neg=sum(!grepl("A53", ext_a53$lymphgen_raw)), AUROC=ci["auc"], CI_lo=ci["lo"], CI_hi=ci["hi"])

ci <- calc_auroc_ci(tcga_val_full$g_A53, tcga_val_full$TP53_biallelic_or_alt)
rows[[11]] <- data.table(axis="g_A53", eval_set="Ext TCGA TP53 Mut/Del (Open MAF+CNV)", n_pos=sum(tcga_val_full$TP53_biallelic_or_alt==1, na.rm=TRUE), n_neg=sum(tcga_val_full$TP53_biallelic_or_alt==0, na.rm=TRUE), AUROC=ci["auc"], CI_lo=ci["lo"], CI_hi=ci["hi"])

orth_dt <- rbindlist(rows)
fwrite(orth_dt, "results/phase3/axis1_lg7_3orthogonal_validation.csv")
print(orth_dt)

# Re-render polished Figure 2!
pA_dt <- melt(core_eval_dt[eval_set %in% c(
  "Train_10fold_OOF_Pooled", "Transfer_NCICCR-DLBCL_to_GSE181063",
  "Transfer_GSE181063_to_NCICCR-DLBCL", "HeldOut_External_Pooled_(CTSP+TCGA+GSE98588)"
)], id.vars = c("eval_set", "n"), measure.vars = c("AUC_MCD", "AUC_BN2", "AUC_EZB", "AUC_ST2", "Macro_AUC"),
   variable.name = "Metric", value.name = "AUROC")
pA_dt[, Metric := factor(gsub("^AUC_", "", Metric), levels = c("MCD", "BN2", "EZB", "ST2", "Macro_AUC"))]
pA_dt[, eval_lbl := factor(fcase(
  eval_set == "Train_10fold_OOF_Pooled", "10-Fold OOF (n=495)",
  eval_set == "Transfer_GSE181063_to_NCICCR-DLBCL", "Transfer: DASL -> RNA-seq",
  eval_set == "Transfer_NCICCR-DLBCL_to_GSE181063", "Transfer: RNA-seq -> DASL",
  default = "Held-Out External (CTSP+TCGA+GSE98588)"
), levels = c("10-Fold OOF (n=495)", "Transfer: DASL -> RNA-seq", "Transfer: RNA-seq -> DASL", "Held-Out External (CTSP+TCGA+GSE98588)"))]

pA <- ggplot(pA_dt, aes(x = Metric, y = AUROC, fill = eval_lbl)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  geom_text(aes(label = sprintf("%.2f", AUROC)), position = position_dodge(width = 0.78),
            vjust = -0.35, size = 2.6, fontface = "bold") +
  scale_fill_manual(values = c("#1F4E79", "#2E86AB", "#48A9A6", "#D95F02")) +
  coord_cartesian(ylim = c(0.5, 1.07)) +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.5)) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "A. 4-Core LG7-RNA AUROC: OOF, Cross-Platform & Held-Out External", x = NULL, y = "AUROC")

orth_dt[, lbl := paste0(axis, ": ", eval_set, " (", n_pos, "/", n_pos + n_neg, ")")]
pB <- ggplot(orth_dt, aes(x = reorder(lbl, AUROC), y = AUROC, color = axis)) +
  geom_vline(xintercept = 0, color = NA) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey60") +
  geom_errorbar(aes(ymin = CI_lo, ymax = CI_hi), width = 0.25, linewidth = 0.75) +
  geom_point(size = 3.2) +
  geom_text(aes(y = pmin(CI_hi + 0.02, 1.02), label = sprintf("%.2f", AUROC)), hjust = 0, size = 2.8, fontface = "bold", show.legend = FALSE) +
  coord_flip(ylim = c(0.45, 1.12)) +
  scale_color_manual(values = c("g_MYC_DZ" = "#C0392B", "g_N1" = "#8E44AD", "g_A53" = "#2980B9")) +
  theme_classic(base_size = 9.2) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.5)) +
  labs(title = "B. 3 Orthogonal Axes (MYC/DZ, N1, A53) Validation (95% Bootstrap CI)", x = NULL, y = "AUROC")

tcga_p <- tcga_val_full[!is.na(FGA) & !is.na(g_A53)]
tcga_p[, tp53_lbl := ifelse(!is.na(TP53_biallelic_or_alt) & TP53_biallelic_or_alt == 1L, "TP53 Mut/Del", "TP53 WT")]
cor_fga <- cor.test(tcga_p$g_A53, tcga_p$FGA, method = "spearman", exact = FALSE)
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

site_order <- c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa", "Other_Extranodal")
site_lg7[, site_domain := factor(site_domain, levels = site_order)]
site_lg7[, site_lbl := paste0(site_domain, "\n(n=", n, ")")]
lvl_s <- site_lg7[order(site_domain)]$site_lbl
s_long <- melt(site_lg7[, .(site = site_lbl, MCD = pct_MCD, BN2 = pct_BN2, EZB = pct_EZB, ST2 = pct_ST2)],
               id.vars = "site", variable.name = "Core", value.name = "Pct")
s_long[, site := factor(site, levels = lvl_s)]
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
ggsave("results/phase3/Fig2_Axis1_LG7_RNA_Validation.pdf", fig2, width = 15.5, height = 10.5)
ggsave("results/phase3/Fig2_Axis1_LG7_RNA_Validation.png", fig2, width = 15.5, height = 10.5, dpi = 300)
message("[DONE] Polished Figure 2 & GSE117556 MHG validation!")
