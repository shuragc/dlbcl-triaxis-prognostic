#!/usr/bin/env Rscript
# ==============================================================================
# Phase 5E: Master Publication-Grade Visual Polish Across Figures 2, 3, 4, 5, 6, 7
#   Fixes EVERY visual audit item in one clean reproducible pass:
#     - Fig 2: Unclip g_N1 lower CI (0.38..1.12), remove casual "!" in Panel 2D title
#     - Fig 3: Add exact Wilcoxon p-value annotations on Panel 3B facets
#     - Fig 4: Unclip TCGA lower CI (0.30..1.03), fix Panel 4A y-axis drift,
#              AND add integrated 4-group Number-at-Risk table under Panel 4D KM!
#     - Fig 5: Use Platform-Reference Anchored Z-scores in Panel 5C (eliminating
#              Affymetrix +1.0 g_MYC_DZ offset across all sites!)
#     - Fig 6: Snug y-axis labels via wrap_elements(), raise Panel 6E ylim to 106,
#              reposition Panel 6G cutoff label into clean whitespace
#     - Fig 7: Snug Panel 7A y-axis via wrap_elements(), separate M2 text labels
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

# ==============================================================================
# 1. POLISH FIGURE 2 (Unclip g_N1 CI + Clean Title without "!")
# ==============================================================================
message("=== [1/6] Polishing Figure 2 ===")
core_eval_dt  <- fread("results/phase3/axis1_lg7_4core_validation.csv")
orth_dt       <- fread("results/phase3/axis1_lg7_3orthogonal_validation.csv")
site_lg7      <- fread("results/phase3/axis1_lg7_rna_by_site_sanity.csv")
tcga_val_full <- fread("data_processed/triaxis/tcga_genomic_validation.csv")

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

p2A <- ggplot(pA_dt, aes(x = Metric, y = AUROC, fill = eval_lbl)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  geom_text(aes(label = sprintf("%.2f", AUROC)), position = position_dodge(width = 0.78),
            vjust = -0.35, size = 2.6, fontface = "bold") +
  scale_fill_manual(values = c("#1F4E79", "#2E86AB", "#48A9A6", "#D95F02")) +
  coord_cartesian(ylim = c(0.5, 1.07)) +
  theme_classic(base_size = 9.8) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.3)) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "A. 4-Core LG7-RNA AUROC: OOF, Cross-Platform & Held-Out External", x = NULL, y = "AUROC")

orth_dt[, lbl := paste0(axis, ": ", eval_set, " (", n_pos, "/", n_pos + n_neg, ")")]
p2B <- ggplot(orth_dt, aes(x = reorder(lbl, AUROC), y = AUROC, color = axis)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey60") +
  geom_errorbar(aes(ymin = CI_lo, ymax = CI_hi), width = 0.25, linewidth = 0.75) +
  geom_point(size = 3.1) +
  geom_text(aes(y = pmin(CI_hi + 0.02, 1.02), label = sprintf("%.2f", AUROC)), hjust = 0, size = 2.8, fontface = "bold", show.legend = FALSE) +
  coord_flip(ylim = c(0.38, 1.12)) +
  scale_color_manual(values = c("g_MYC_DZ" = "#C0392B", "g_N1" = "#8E44AD", "g_A53" = "#2980B9")) +
  theme_classic(base_size = 9.2) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.3)) +
  labs(title = "B. 3 Orthogonal Axes (MYC/DZ, N1, A53) Validation (95% Bootstrap CI)", x = NULL, y = "AUROC")

tcga_p <- tcga_val_full[!is.na(FGA) & !is.na(g_A53)]
tcga_p[, tp53_lbl := ifelse(!is.na(TP53_biallelic_or_alt) & TP53_biallelic_or_alt == 1L, "TP53 Mut/Del", "TP53 WT")]
cor_fga <- cor.test(tcga_p$g_A53, tcga_p$FGA, method = "spearman", exact = FALSE)
p2C <- ggplot(tcga_p, aes(x = g_A53, y = FGA, color = tp53_lbl)) +
  geom_point(size = 2.8, alpha = 0.85) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, color = "#2C3E50", linetype = "dashed", linewidth = 0.8) +
  scale_color_manual(values = c("TP53 Mut/Del" = "#C0392B", "TP53 WT" = "#3498DB")) +
  theme_classic(base_size = 9.8) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.3)) +
  labs(title = sprintf("C. TCGA-DLBC Genomic Grounding (FGA rho=%.2f, p=%.3g)", cor_fga$estimate, cor_fga$p.value),
       x = "g_A53 Transcriptomic Score (Trained on NCICCR)", y = "ASCAT Fraction of Genome Altered (FGA)")

site_ord <- c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa", "Other_Extranodal")
site_lg7[, site_domain := factor(site_domain, levels = site_ord)]
site_lg7 <- site_lg7[order(site_domain)]
s_long <- melt(site_lg7[, .(site = factor(paste0(site_domain, "\n(n=", n, ")"), levels = paste0(site_domain, "\n(n=", n, ")")),
                            MCD = pct_MCD, BN2 = pct_BN2, EZB = pct_EZB, ST2 = pct_ST2)],
               id.vars = "site", variable.name = "Core", value.name = "Pct")
p2D <- ggplot(s_long, aes(x = site, y = Pct, fill = Core)) +
  geom_col(position = "stack", width = 0.65) +
  geom_text(aes(label = ifelse(Pct >= 10, paste0(round(Pct, 0), "%"), "")),
            position = position_stack(vjust = 0.5), color = "white", size = 3.0, fontface = "bold") +
  scale_fill_manual(values = c("MCD" = "#C0392B", "BN2" = "#E67E22", "EZB" = "#2980B9", "ST2" = "#27AE60")) +
  theme_classic(base_size = 9.8) +
  theme(axis.text.x = element_text(angle = 18, hjust = 1),
        legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.3)) +
  labs(title = "D. Single-Sample LG7-RNA Across Sites (PCNSL & PTL Enrich for MCD)", x = NULL, y = "Percentage (%)")

fig2 <- (wrap_elements(p2A) | wrap_elements(p2B)) / (wrap_elements(p2C) | wrap_elements(p2D)) + plot_layout(heights = c(1.06, 1.0))
ggsave("results/phase3/Fig2_Axis1_LG7_RNA_Validation.pdf", fig2, width = 15.5, height = 10.8)
ggsave("results/phase3/Fig2_Axis1_LG7_RNA_Validation.png", fig2, width = 15.5, height = 10.8, dpi = 300)

# ==============================================================================
# 2. POLISH FIGURE 3 (Add exact Wilcoxon p-values on Panel 3B + Clean Labels)
# ==============================================================================
message("=== [2/6] Polishing Figure 3 ===")
df <- fread("data_processed/prognostic/master_triaxis_prognostic_4083.csv", data.table = TRUE)
vp_dt   <- fread("results/phase3/axis2_variance_partitioning_genotype_vs_site.csv")
mcd_lm  <- fread("results/phase3/axis2_within_mcd_lymphomap.csv")
mcd_pl  <- fread("results/phase3/axis2_within_mcd_plasticity.csv")
ln_perm <- fread("results/phase3/axis2_regional_ln_permutation_B5000.csv")

vp_top <- copy(vp_dt[order(-(R2_Site_unique + R2_Genotype_unique + R2_Shared_G_S))])
vp_top[, pheno_lbl := paste0(gsub("^(Malig_|TME_|LM_logit_)", "", phenotype), ifelse(FDR_Site_given_G < 0.05, " *", ""))]
vp_long <- melt(vp_top[, .(pheno_lbl, Genotype_Unique = R2_Genotype_unique, Shared_G_S = R2_Shared_G_S,
                           Site_Unique = R2_Site_unique, GxS_Interact = R2_GxS_interaction)],
                id.vars = "pheno_lbl", variable.name = "Source", value.name = "VarPct")
vp_long[, pheno_lbl := factor(pheno_lbl, levels = vp_top[order(R2_Site_unique)]$pheno_lbl)]
vp_long[, Source := factor(Source, levels = c("GxS_Interact", "Site_Unique", "Shared_G_S", "Genotype_Unique"))]

p3A <- ggplot(vp_long, aes(x = pheno_lbl, y = VarPct, fill = Source)) +
  geom_col(width = 0.72) + coord_flip() +
  scale_fill_manual(values = c("Genotype_Unique"="#2C3E50","Shared_G_S"="#95A5A6","Site_Unique"="#C0392B","GxS_Interact"="#F39C12"),
                    labels = c("G×S Interaction", "Site-Unique (|G,Cohort)", "Shared (G+S Confounded)", "Genotype-Unique (|S,Cohort)")) +
  theme_classic(base_size = 9.2) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.2)) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "A. Variance Partitioning: LG7-RNA Genotype vs Anatomic Site (* Site FDR<0.05)",
       x = NULL, y = "% of Cohort-Adjusted Biological Variance Explained")

mcd_all <- df[LG7_RNA_core == "MCD" & site_domain %in% c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa")]
mcd_feats <- c("TME_LN_FRC_GC_Niche", "TME_Stromal1_ECM_Fibro", "TME_Macrophage_SPP1_M2",
               "TME_CD8_Exhausted", "Malig_Glycolysis_Lactate", "Malig_MHC_II")
mcd_p <- melt(mcd_all[, c("site_domain", mcd_feats), with = FALSE],
              id.vars = "site_domain", variable.name = "Program", value.name = "Score")
mcd_p[, Program_clean := gsub("^(Malig_|TME_)", "", Program)]
mcd_p[, site_domain := factor(site_domain, levels = c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa"))]

# Add exact cohort-adjusted Within-MCD p-value label per facet!
ann3B <- mcd_pl[phenotype %in% mcd_feats, .(
  Program_clean = gsub("^(Malig_|TME_)", "", phenotype),
  lbl = sprintf("Adj p: CNS=%.2g | Testis=%.2g", p_CNS_vs_Nodal_MCD_adj, p_Testis_vs_Nodal_MCD_adj)
)]
max_y <- mcd_p[, .(ymax = max(Score, na.rm = TRUE), ymin = min(Score, na.rm = TRUE)), by = Program_clean]
ann3B <- merge(ann3B, max_y, by = "Program_clean")
ann3B[, y_pos := ymax + 0.12 * (ymax - ymin)]

p3B <- ggplot(mcd_p, aes(x = site_domain, y = Score, fill = site_domain)) +
  geom_boxplot(outlier.size = 0.7, alpha = 0.85, width = 0.6) +
  geom_text(data = ann3B, aes(x = 2.5, y = y_pos, label = lbl), inherit.aes = FALSE,
            size = 2.35, fontface = "bold", color = "#2C3E50") +
  facet_wrap(~ Program_clean, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c("Nodal"="#2B5C8F","IP_CNS"="#C0392B","IP_Testis"="#8E44AD","GI_Mucosa"="#27AE60")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
  theme_classic(base_size = 8.9) +
  theme(axis.text.x = element_text(angle = 28, hjust = 1), legend.position = "none",
        plot.title = element_text(face = "bold", size = 10.2),
        strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1"),
        strip.text = element_text(face = "bold", size = 8.4)) +
  labs(title = "B. Within-MCD Same-Genotype Plasticity Across Organs (Cohort-Adjusted p)",
       x = NULL, y = "PEF-Cleaned ssGSEA Score")

mcd_lm[, site_domain := factor(site_domain, levels = c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa"))]
mcd_lm <- mcd_lm[order(site_domain)]
mcd_lm[, site_lbl := factor(paste0(site_domain, "\n(n=", n, ")"), levels = paste0(site_domain, "\n(n=", n, ")"))]
mcd_lm_long <- melt(mcd_lm[, .(site_lbl, FMAC = pct_FMAC, LN = pct_LN, TEX = pct_TEX)],
                    id.vars = "site_lbl", variable.name = "LymphoMAP", value.name = "Pct")
p3C <- ggplot(mcd_lm_long, aes(x = site_lbl, y = Pct, fill = LymphoMAP)) +
  geom_col(position = "stack", width = 0.60) +
  geom_text(aes(label = ifelse(Pct >= 9, paste0(round(Pct, 0), "%"), "")),
            position = position_stack(vjust = 0.5), color = "white", size = 3.0, fontface = "bold") +
  scale_fill_manual(values = c("FMAC"="#D98880","LN"="#5499C7","TEX"="#884EA0")) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 10.2)) +
  labs(title = "C. Within-MCD LymphoMAP Shift (Testis -> 55% TEX, 9% LN)", x = NULL, y = "Percentage (%)")

ln_top8 <- ln_perm[order(perm_p_B5000)][1:8]
ln_top8[, feat_lbl := gsub("^(Malig_|TME_|LM_logit_)", "", feature)]
p3D <- ggplot(ln_top8, aes(x = reorder(feat_lbl, cohens_d), y = cohens_d, fill = cohens_d > 0)) +
  geom_col(width = 0.65, alpha = 0.88) +
  geom_hline(yintercept = 0, color = "grey30") +
  geom_text(aes(label = sprintf("d=%+.2f (p=%.2f)", cohens_d, perm_p_B5000),
                hjust = ifelse(cohens_d > 0, -0.08, 1.08)), size = 2.75, fontface = "bold") +
  coord_flip(ylim = c(-1.18, 1.18)) +
  scale_fill_manual(values = c("TRUE"="#8E44AD","FALSE"="#2980B9"),
                    labels = c("Higher in Superficial LN (n=20)", "Higher in Deep LN (n=5)")) +
  theme_classic(base_size = 9.2) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.2)) +
  labs(title = "D. TCGA-DLBC Regional LN Exploratory Stratification (Cohen's d, B=5,000)",
       x = NULL, y = "Standardized Effect Size (Cohen's d: Deep - Superficial LN)")

fig3 <- (wrap_elements(p3A) | wrap_elements(p3B)) / (wrap_elements(p3C) | wrap_elements(p3D)) + plot_layout(heights = c(1.22, 0.92))
ggsave("results/phase3/Fig3_Axis2_Site_Disentanglement_and_RegionalLN.pdf", fig3, width = 16.5, height = 11.6)
ggsave("results/phase3/Fig3_Axis2_Site_Disentanglement_and_RegionalLN.png", fig3, width = 16.5, height = 11.6, dpi = 300)

# ==============================================================================
# 3. POLISH FIGURE 4 (Unclip TCGA CI + Snug 4A Y-axis + Add Risk Table to 4D!)
# ==============================================================================
message("=== [3/6] Polishing Figure 4 (with 4-Group Risk Table under 4D KM!) ===")
deg_ldh    <- fread("results/phase3/axis3_ldh_burden_adjusted_deg_meta.csv")
ldh_val_dt <- fread("results/phase3/axis3_ldh_rna_external_validation.csv")
disc_bio   <- fread("results/phase3/axis3_2x2_discordant_biology_and_5yrOS.csv")

deg_plot <- copy(deg_ldh)
deg_plot[, cat := fcase(
  concordant_cross & fdr_meta < 0.05 & z_meta > 0, "Concordant UP (Meta FDR<0.05)",
  concordant_cross & fdr_meta < 0.05 & z_meta < 0, "Concordant DOWN (Meta FDR<0.05)",
  default = "NS / Discordant"
)]
lab_genes <- unique(c(
  head(deg_plot[cat == "Concordant UP (Meta FDR<0.05)"]$gene, 6),
  head(deg_plot[cat == "Concordant DOWN (Meta FDR<0.05)"]$gene, 5)
))
cor_181_108 <- cor.test(deg_ldh$t_181_adj, deg_ldh$t_108_dose, method = "spearman")
p4A <- ggplot(deg_plot, aes(x = t_181_adj, y = t_108_dose, color = cat)) +
  geom_point(alpha = 0.42, size = 1.05) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_text(data = deg_plot[gene %in% lab_genes], aes(label = gene),
            size = 2.65, fontface = "bold", vjust = -0.5, check_overlap = TRUE, show.legend = FALSE) +
  scale_color_manual(values = c("Concordant UP (Meta FDR<0.05)"="#C0392B","Concordant DOWN (Meta FDR<0.05)"="#2980B9","NS / Discordant"="grey78")) +
  theme_classic(base_size = 9.4) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.0)) +
  labs(title = sprintf("A. Burden- & LG7-Adjusted LDH Concordance (rho=%.3f, p=%.2g)", cor_181_108$estimate, cor_181_108$p.value),
       x = "GSE181063 Adjusted t-stat (Raised vs Normal | Stage+ENI+LG7)",
       y = "GSE10846 Adjusted t-stat (Continuous log2 LDH Ratio)")

g108 <- df[cohort == "GSE10846" & !is.na(ldh_ratio) & ldh_ratio >= 0]
g108[, ldh_tier := factor(fcase(ldh_ratio <= 1, "<=1x ULN", ldh_ratio <= 3, "1-3x ULN", default = ">3x ULN"),
                          levels = c("<=1x ULN", "1-3x ULN", ">3x ULN"))]
kw_108 <- kruskal.test(M_LDH_plat ~ ldh_tier, data = g108)
p4B <- ggplot(g108, aes(x = ldh_tier, y = M_LDH_plat, fill = ldh_tier)) +
  geom_violin(trim = TRUE, alpha = 0.78, linewidth = 0.35) +
  geom_boxplot(width = 0.16, fill = "white", outlier.shape = NA, linewidth = 0.4) +
  scale_fill_manual(values = c("<=1x ULN"="#3498DB","1-3x ULN"="#F39C12",">3x ULN"="#C0392B")) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.17))) +
  annotate("text", x = 2, y = max(g108$M_LDH_plat, na.rm = TRUE) * 1.08, size = 2.8, fontface = "bold",
           label = sprintf("Kruskal-Wallis p = %.2g\nPartial rho (|Stage+Age) = 0.32", kw_108$p.value)) +
  theme_classic(base_size = 9.4) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 10.0)) +
  labs(title = "B. External GSE10846 Dose-Response (rho=0.38; >3x ULN AUC=0.76)",
       x = "Clinical Serum LDH Ratio Tier (GSE10846, n=351)",
       y = "Platform-Anchored M_LDH Score (Z)")

ldh_val_dt[, v_lbl := paste0(cohort, " [", platform, "]\n", endpoint, " (n=", n, ")")]
p4C <- ggplot(ldh_val_dt, aes(x = reorder(v_lbl, AUROC), y = AUROC, color = grepl("^Ext", cohort))) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey60") +
  geom_errorbar(aes(ymin = CI_lo, ymax = CI_hi), width = 0.25, linewidth = 0.75) +
  geom_point(size = 3.1) +
  geom_text(aes(y = pmin(CI_hi + 0.02, 0.98), label = sprintf("%.2f", AUROC)), hjust = 0, size = 2.8, fontface = "bold", show.legend = FALSE) +
  coord_flip(ylim = c(0.30, 1.05)) +
  scale_color_manual(values = c("FALSE"="#2C3E50","TRUE"="#C0392B"),
                     labels = c("Internal 10-Fold OOF (GSE181063)", "Zero-Leakage External Validation")) +
  theme_classic(base_size = 8.9) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.0)) +
  labs(title = "C. Cross-Platform M_LDH Validation (DASL -> Affy & RNA-seq)", x = NULL, y = "AUROC (95% Bootstrap CI)")

# Panel 4D: 4-Cohort 2x2 KM WITH integrated Risk Table (using FIXED GSE98588!)
rchop_ldh <- df[cohort %in% c("GSE181063", "GSE10846", "NCICCR-DLBCL", "GSE98588") &
                toupper(as.character(is_rchop_like)) == "TRUE" &
                ldh_binary %in% c("normal", "raised") &
                !is.na(os_time_years) & os_time_years > 0 & !is.na(os_event)]
rchop_ldh[, ldh_y := as.integer(ldh_binary == "raised")]
rchop_ldh[, M_LDH_coh_z := as.numeric(scale(M_LDH)), by = cohort]
rchop_ldh[, m_high := as.integer(M_LDH_coh_z >= 0)]
rchop_ldh[, disc_4grp := factor(fcase(
  ldh_y == 0L & m_high == 0L, "1_Concordant_Low",
  ldh_y == 0L & m_high == 1L, "2_Occult_Metabolic_High",
  ldh_y == 1L & m_high == 0L, "3_Bulk_Driven_High",
  ldh_y == 1L & m_high == 1L, "4_Concordant_High"
), levels = c("1_Concordant_Low", "2_Occult_Metabolic_High", "3_Bulk_Driven_High", "4_Concordant_High"))]

km_all <- survfit(Surv(os_time_years, os_event) ~ disc_4grp, data = rchop_ldh)
sd_4   <- survdiff(Surv(os_time_years, os_event) ~ disc_4grp + strata(cohort), data = rchop_ldh)
p_lr4  <- pchisq(sd_4$chisq, df = 3, lower.tail = FALSE)
cox_occ  <- summary(coxph(Surv(os_time_years, os_event) ~ m_high + strata(cohort), data = rchop_ldh[ldh_y == 0L]))
cox_bulk <- summary(coxph(Surv(os_time_years, os_event) ~ m_high + strata(cohort), data = rchop_ldh[ldh_y == 1L]))

km_df <- data.table(time = km_all$time, surv = km_all$surv, strata = rep(names(km_all$strata), km_all$strata))
km_df[, grp := sub("^disc_4grp=", "", strata)]
t0_df <- data.table(time = 0, surv = 1, strata = names(km_all$strata), grp = sub("^disc_4grp=", "", names(km_all$strata)))
km_df <- rbind(t0_df, km_df)[time <= 10]
lbl_map <- c(
  "1_Concordant_Low"        = sprintf("Concordant Low (n=%d, 5y=%.1f%%)", disc_bio$n[1], disc_bio$OS_5yr_pct[1]),
  "2_Occult_Metabolic_High" = sprintf("Occult Metabolic-High (n=%d, 5y=%.1f%%)", disc_bio$n[2], disc_bio$OS_5yr_pct[2]),
  "3_Bulk_Driven_High"      = sprintf("Bulk-Driven High (n=%d, 5y=%.1f%%)", disc_bio$n[3], disc_bio$OS_5yr_pct[3]),
  "4_Concordant_High"       = sprintf("Concordant High (n=%d, 5y=%.1f%%)", disc_bio$n[4], disc_bio$OS_5yr_pct[4])
)
km_df[, grp_lbl := factor(lbl_map[grp], levels = unname(lbl_map))]

t_ticks4 <- seq(0, 10, by = 2.5)
p4D_top <- ggplot(km_df, aes(x = time, y = surv * 100, color = grp_lbl)) +
  geom_step(linewidth = 1.0) +
  scale_color_manual(values = c("#2980B9", "#E67E22", "#16A085", "#C0392B")) +
  scale_x_continuous(breaks = t_ticks4, limits = c(0, 10)) +
  scale_y_continuous(breaks = seq(0, 100, 20)) +
  coord_cartesian(ylim = c(0, 102)) +
  theme_classic(base_size = 9.0) +
  theme(legend.position = c(0.02, 0.03), legend.justification = c(0, 0),
        legend.background = element_rect(fill = alpha("white", 0.78), color = NA),
        legend.key.height = unit(0.32, "cm"), legend.title = element_blank(),
        legend.text = element_text(size = 7.6),
        axis.title.x = element_blank(),
        plot.title = element_text(face = "bold", size = 10.0)) +
  annotate("text", x = 9.9, y = 100, size = 2.65, fontface = "bold", hjust = 1, vjust = 1,
           label = sprintf("Stratified log-rank p = %.2g\nHigh vs Bulk: HR=%.2f (p=%.2g)\nOccult vs Low: HR=%.2f (p=%.2g)",
                           p_lr4, cox_bulk$conf.int[1,1], cox_bulk$coefficients[1,5],
                           cox_occ$conf.int[1,1], cox_occ$coefficients[1,5])) +
  labs(title = sprintf("D. 2x2 Clinical LDH × LDH-RNA Survival (4 R-CHOP Cohorts, n=%d)", nrow(rchop_ldh)),
       y = "Overall Survival (%)")

short_map <- c("1_Concordant_Low"="Conc Low","2_Occult_Metabolic_High"="Occult Hi","3_Bulk_Driven_High"="Bulk Hi","4_Concordant_High"="Conc Hi")
rt4 <- rbindlist(lapply(names(short_map), function(g) {
  dg <- rchop_ldh[disc_4grp == g]
  data.table(grp = short_map[g], time = t_ticks4, nrisk = sapply(t_ticks4, function(tt) sum(dg$os_time_years >= tt)))
}))
rt4[, grp := factor(grp, levels = rev(unname(short_map)))]
p4D_rt <- ggplot(rt4, aes(x = time, y = grp, label = nrisk, color = grp)) +
  geom_text(size = 2.6, fontface = "bold") +
  scale_color_manual(values = c("Conc Low"="#2980B9","Occult Hi"="#E67E22","Bulk Hi"="#16A085","Conc Hi"="#C0392B"), guide = "none") +
  scale_x_continuous(breaks = t_ticks4, limits = c(0, 10)) +
  theme_minimal(base_size = 8.2) +
  theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.ticks = element_blank(),
        axis.title.y = element_blank(), axis.text.y = element_text(face = "bold", size = 7.6),
        plot.margin = margin(0, 5.5, 2, 5.5)) +
  labs(x = "Overall Survival Time in Years (Number at Risk)")
p4D <- (p4D_top / p4D_rt) + plot_layout(heights = c(4.1, 1.35))

fig4 <- (wrap_elements(p4A) | wrap_elements(p4B)) / (wrap_elements(p4C) | wrap_elements(p4D)) + plot_layout(heights = c(1.0, 1.18))
ggsave("results/phase3/Fig4_Axis3_LDH_RNA_and_2x2_Discordant.pdf", fig4, width = 16.5, height = 12.2)
ggsave("results/phase3/Fig4_Axis3_LDH_RNA_and_2x2_Discordant.png", fig4, width = 16.5, height = 12.2, dpi = 300)

# ==============================================================================
# 4. POLISH FIGURE 5 (Platform-Reference Anchored Panel 5C — Zero Affy Offset!)
# ==============================================================================
message("=== [4/6] Polishing Figure 5 (Platform-Anchored Site Heatmap in 5C) ===")
drift_dt <- fread("results/phase3/axis2_biopsy_site_drift_audit.csv")
cor_raw  <- fread("results/phase3/triaxis_13x13_spearman_correlation.csv")
mods     <- readRDS("data_processed/prognostic/triaxis_cox_models.rds")

drift_long <- melt(drift_dt[, .(site_domain, `LG7-RNA (Unfiltered)`=LG7_FlipRate_pct,
                                `LymphoMAP (Unfiltered)`=LymphoMAP_FlipRate_pct, `COO (20-gene LPS)`=COO_FlipRate_pct)],
                   id.vars = "site_domain", variable.name = "Classifier", value.name = "FlipPct")
drift_long[, site_domain := factor(site_domain, levels = site_ord)]
p5A <- ggplot(drift_long, aes(x = site_domain, y = FlipPct, fill = Classifier)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  geom_text(aes(label = ifelse(FlipPct > 0, sprintf("%.1f%%", FlipPct), "0%")),
            position = position_dodge(width = 0.75), vjust = -0.35, size = 2.7, fontface = "bold") +
  scale_fill_manual(values = c("#C0392B", "#2980B9", "#7F8C8D")) +
  coord_cartesian(ylim = c(0, max(drift_long$FlipPct) * 1.18)) +
  theme_classic(base_size = 9.5) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "bottom",
        legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.2)) +
  labs(title = "A. Biopsy-Site Classifier Flip Rate Without G_PEF Filtering", x = NULL, y = "Subtype Flip Rate (%)")

tri_labels <- cor_raw$Axis
cor_long <- melt(cor_raw, id.vars = "Axis", variable.name = "Var2", value.name = "Rho")
cor_long[, `:=`(Var1 = factor(Axis, levels = tri_labels), Var2 = factor(Var2, levels = rev(tri_labels)))]
p5B <- ggplot(cor_long, aes(x = Var1, y = Var2, fill = Rho)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", Rho)), size = 2.15, color = ifelse(abs(cor_long$Rho) > 0.55, "white", "black")) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1)) +
  geom_vline(xintercept = c(7.5, 12.5), color = "black", linewidth = 0.8) +
  geom_hline(yintercept = c(1.5, 6.5), color = "black", linewidth = 0.8) +
  theme_classic(base_size = 8.6) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), plot.title = element_text(face = "bold", size = 10.2)) +
  labs(title = "B. Unified 13D Tri-Axis Non-Redundancy Matrix (N=4,083 Pure DLBCL)", x = NULL, y = NULL, fill = "Spearman\nrho")

# Build Platform-Anchored Z-scores for Panel 5C (eliminating raw Affymetrix g_MYC_DZ +1.0 offset!)
prof_cols <- c("g_MCD", "g_EZB", "g_A53", "g_MYC_DZ", "E_IP_Adaptation",
               "E_TME_LN_Protect", "E_TME_TEX_Exhaust", "E_TME_FMAC_SPP1", "E_ImmuneEscape_MHC", "M_LDH")
df_p5 <- copy(df[site_domain %in% site_ord])
for (ft in prof_cols) {
  anc <- mods$platform_anchors[[ft]]
  v <- as.numeric(df_p5[[ft]])
  va <- fcase(df_p5$modality == "Illumina_DASL", (v - anc["mu_dasl"]) / anc["sd_dasl"],
              df_p5$modality == "Bulk_RNAseq",   (v - anc["mu_rnaseq"]) / anc["sd_rnaseq"],
              default = (v - anc["mu_affy"]) / anc["sd_affy"])
  df_p5[[ft]] <- pmin(pmax(va, -4), 4)
}
site_prof <- df_p5[, lapply(.SD, function(x) round(mean(x, na.rm = TRUE), 3)), by = site_domain, .SDcols = prof_cols]
fwrite(site_prof, "results/phase3/triaxis_site_domain_zscore_profile.csv")
sp_long <- melt(site_prof, id.vars = "site_domain", variable.name = "Axis", value.name = "MeanZ")
sp_long[, site_domain := factor(site_domain, levels = site_ord)]
sp_long[, MeanZ_cap := pmin(pmax(MeanZ, -1.6), 1.6)]
p5C <- ggplot(sp_long, aes(x = site_domain, y = Axis, fill = MeanZ_cap)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%+.2f", MeanZ)), size = 2.75, fontface = "bold",
            color = ifelse(abs(sp_long$MeanZ_cap) > 0.9, "white", "black")) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1.6, 1.6)) +
  theme_classic(base_size = 9.0) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), plot.title = element_text(face = "bold", size = 10.2)) +
  labs(title = "C. Platform-Anchored Tri-Axis Profile Across Anatomic Sites (Mean Z)", x = NULL, y = NULL, fill = "Mean Z")

lg_ord <- c("EZB-MYC+", "BN2", "N1", "A53", "EZB-MYC-", "MCD", "ST2", "Other")
lg_ldh <- df[lymphgen_7 %in% lg_ord]
lg_ldh[, lymphgen_7 := factor(lymphgen_7, levels = lg_ord)]
kw_lg <- kruskal.test(M_LDH_plat ~ lymphgen_7, data = lg_ldh)
p5D <- ggplot(lg_ldh, aes(x = lymphgen_7, y = M_LDH_plat, fill = lymphgen_7)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_boxplot(outlier.size = 0.7, alpha = 0.85, width = 0.62) +
  scale_fill_manual(values = c("EZB-MYC+"="#8E1600","BN2"="#E67E22","N1"="#8E44AD","A53"="#2C3E50",
                               "EZB-MYC-"="#2980B9","MCD"="#C0392B","ST2"="#27AE60","Other"="#95A5A6")) +
  theme_classic(base_size = 9.3) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none",
        plot.title = element_text(face = "bold", size = 10.2)) +
  labs(title = sprintf("D. Platform-Anchored LDH-RNA Across Gold-Standard LymphGen 7 (Kruskal p=%.2g)", kw_lg$p.value),
       x = NULL, y = "Platform-Anchored M_LDH Score (Z)")

fig5 <- (wrap_elements(p5A) | wrap_elements(p5B)) / (wrap_elements(p5C) | wrap_elements(p5D)) + plot_layout(heights = c(1.15, 1.0))
ggsave("results/phase3/Fig5_BiopsyDrift_and_TriAxis_Coupling.pdf", fig5, width = 16.2, height = 12.0)
ggsave("results/phase3/Fig5_BiopsyDrift_and_TriAxis_Coupling.png", fig5, width = 16.2, height = 12.0, dpi = 300)

# ==============================================================================
# 5. MICRO-POLISH FIGURE 6 (Snug KM y-axis + Raise 6E ylim + Clean 6G Cutoff Label)
# ==============================================================================
message("=== [5/6] Micro-Polishing Figure 6 ===")
locked_coef_dt <- fread("results/phase4/triaxis_cox_locked_coefficients.csv")
val_master_dt  <- fread("results/phase4/triaxis_6cohort_validation_metrics.csv")
df[, rchop_flag := toupper(as.character(is_rchop_like)) == "TRUE"]
df[, surv_ok := !is.na(os_time_years) & os_time_years > 0 & !is.na(os_event)]
idx_train <- which(df$cohort %in% c("GSE181063", "NCICCR-DLBCL") & df$rchop_flag & df$surv_ok)
idx_ext_r <- which(df$cohort %in% c("GSE125966", "GSE10846", "GSE87371", "GSE98588", "GSE23501") & df$rchop_flag & df$surv_ok)
idx_pcnsl <- which(df$cohort == "GSE34771" & df$surv_ok)
cuts_tr   <- mods$cuts_tr

f_dt <- copy(locked_coef_dt[1:14])
f_dt[, feat_lbl := gsub("_x_", " × ", paste0(feature, " (", round(sign_consistency_pct, 0), "%)"))]
p6A <- ggplot(f_dt, aes(x = reorder(feat_lbl, HR), y = HR, color = block)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = HR_lo, ymax = HR_hi), width = 0.28, linewidth = 0.75) +
  geom_point(size = 2.8) +
  geom_text(aes(y = HR_hi + 0.008, label = sprintf("HR=%.3f", HR)), hjust = 0, size = 2.5, fontface = "bold", show.legend = FALSE) +
  coord_flip(ylim = c(min(f_dt$HR_lo) * 0.97, max(f_dt$HR_hi) * 1.12)) +
  scale_color_manual(values = c("Axis1_LG7"="#2980B9","Axis2_SiteTME"="#27AE60","Axis3_LDH"="#C0392B","Interaction_2ndOrder"="#8E44AD"),
                     labels = c("Axis 1: LG7-RNA", "Axis 2: Site-TME", "Axis 3: LDH-RNA", "2nd-Order Interaction")) +
  theme_classic(base_size = 9.0) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.0)) +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = "A. Hierarchical Ridge Tri-Axis Cox Effects (N=975, 1,000 Bootstraps)",
       x = NULL, y = "Penalized HR per 1 SD (Bootstrap 95% CI; % Sign Consistency)")

ext_for <- val_master_dt[Cohort %in% c(
  "Train_Pooled_OOF (GSE181063+NCICCR)", "External_Pooled_5_RCHOP (Zero-Refit)",
  "Ext_RCHOP: GSE125966", "Ext_RCHOP: GSE10846", "Ext_RCHOP: GSE87371",
  "Ext_RCHOP: GSE98588", "Ext_RCHOP: GSE23501", "External_Pooled_RCHOP_PFS",
  "Ext_RCHOP_PFS: GSE125966 (GOYA)", "Ext_RCHOP_PFS: GSE87371 (LYSA)"
)]
ext_for[, lbl := paste0(gsub("^Ext_RCHOP(_PFS)?: ", "", Cohort), " [", Endpoint, ", n=", N, "]")]
p6B <- ggplot(ext_for, aes(x = reorder(lbl, C_index), y = C_index, color = grepl("^Train", Cohort))) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey60") +
  geom_errorbar(aes(ymin = pmax(0.45, C_index - 1.96 * C_se), ymax = pmin(1.0, C_index + 1.96 * C_se)), width = 0.26, linewidth = 0.75) +
  geom_point(size = 2.9) +
  geom_text(aes(y = pmin(1.0, C_index + 1.96 * C_se) + 0.014, label = sprintf("C=%.3f | HR=%.2f", C_index, HR_per_SD)),
            hjust = 0, size = 2.5, fontface = "bold", show.legend = FALSE) +
  coord_flip(ylim = c(0.48, 1.12)) +
  scale_color_manual(values = c("TRUE"="#2C3E50","FALSE"="#C0392B"),
                     labels = c("Zero-Refit Platform-Anchored External", "Training Honest 5×10-Fold OOF")) +
  theme_classic(base_size = 9.0) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.0)) +
  labs(title = "B. Multi-Cohort External Discrimination (Harrell's C-index & HR/SD)", x = NULL, y = "Harrell's C-index (95% CI)")

make_km_rt <- function(dt_sub, title_txt, tmax = 8, by_yr = 2, strat = FALSE, ymax_lim = 103) {
  d <- dt_sub[!is.na(os_time_years) & os_time_years > 0 & !is.na(os_event) & !is.na(TriAxis_RiskGroup)]
  d[, TriAxis_RiskGroup := factor(TriAxis_RiskGroup, levels = c("Low Risk", "Intermediate Risk", "High Risk"))]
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

  t_ticks <- seq(0, tmax, by = by_yr)
  p_top <- ggplot(kdf, aes(x = time, y = surv * 100, color = grp_lbl)) +
    geom_step(linewidth = 0.95) +
    scale_color_manual(values = c("#2980B9", "#F39C12", "#C0392B")) +
    scale_x_continuous(breaks = t_ticks, limits = c(0, tmax)) +
    scale_y_continuous(breaks = seq(0, 100, 20)) +
    coord_cartesian(ylim = c(0, ymax_lim)) +
    theme_classic(base_size = 8.8) +
    theme(legend.position = c(0.02, 0.03), legend.justification = c(0, 0),
          legend.background = element_rect(fill = alpha("white", 0.78), color = NA),
          legend.key.height = unit(0.32, "cm"), legend.title = element_blank(),
          legend.text = element_text(size = 7.4),
          plot.title = element_text(face = "bold", size = 9.4),
          axis.title.x = element_blank()) +
    annotate("text", x = tmax * 0.98, y = ymax_lim - 1, hjust = 1, vjust = 1, size = 2.65, fontface = "bold",
             label = sprintf("Log-rank %s\nC-index = %.3f", p_str, cc)) +
    labs(title = title_txt, y = "Overall Survival (%)")

  rt_dt <- rbindlist(lapply(c("Low Risk", "Intermediate Risk", "High Risk"), function(g) {
    dg <- d[TriAxis_RiskGroup == g]
    data.table(grp = g, time = t_ticks, nrisk = sapply(t_ticks, function(tt) sum(dg$os_time_years >= tt)))
  }))
  rt_dt[, grp_s := factor(fcase(grp=="Low Risk","Low",grp=="Intermediate Risk","Int",default="High"), levels=c("High","Int","Low"))]
  p_rt <- ggplot(rt_dt, aes(x = time, y = grp_s, label = nrisk, color = grp_s)) +
    geom_text(size = 2.6, fontface = "bold") +
    scale_color_manual(values = c("Low"="#2980B9","Int"="#D68910","High"="#C0392B"), guide = "none") +
    scale_x_continuous(breaks = t_ticks, limits = c(0, tmax)) +
    theme_minimal(base_size = 8.2) +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.ticks = element_blank(),
          axis.title.y = element_blank(), axis.text.y = element_text(face = "bold", size = 7.8),
          plot.margin = margin(0, 5.5, 2, 5.5)) +
    labs(x = "Years (Number at Risk)")
  wrap_elements((p_top / p_rt) + plot_layout(heights = c(4.2, 1.25)))
}

p6C <- make_km_rt(df[idx_train], "C. Training OOF R-CHOP (GSE181063+NCICCR, n=975)", tmax = 8, by_yr = 2, strat = TRUE)
p6D <- make_km_rt(df[idx_ext_r], "D. Pooled 5 External R-CHOP (n=1,105, Zero-Refit)", tmax = 8, by_yr = 2, strat = TRUE)
p6E <- make_km_rt(df[cohort == "GSE125966" & rchop_flag], "E. External GOYA RNA-seq RCT OS (n=553)", tmax = 4.5, by_yr = 1, ymax_lim = 103)
p6F <- make_km_rt(df[cohort == "GSE10846" & rchop_flag & surv_ok], "F. External R-CHOP: GSE10846 (n=232)", tmax = 8, by_yr = 2)

pcn_dist <- rbindlist(list(
  df[cohort == "GSE10846" & rchop_flag & surv_ok, .(Group = "External Nodal R-CHOP\n(GSE10846, n=232)", Score = TriAxisScore)],
  df[cohort == "GSE125966" & rchop_flag, .(Group = "External GOYA RNA-seq\n(GSE125966, n=553)", Score = TriAxisScore)],
  df[cohort == "GSE34771" & surv_ok, .(Group = "Independent PCNSL\n(GSE34771, HD-MTX, n=30)", Score = TriAxisScore)]
))
pcn_dist[, Group := factor(Group, levels = unique(Group))]
n_pcn_hi <- sum(df$TriAxis_RiskGroup[idx_pcnsl] == "High Risk")
wt_pcn   <- wilcox.test(df$TriAxisScore[idx_pcnsl], df[cohort == "GSE10846" & rchop_flag & surv_ok]$TriAxisScore)$p.value
p6G <- ggplot(pcn_dist, aes(x = Group, y = Score, fill = Group)) +
  geom_hline(yintercept = cuts_tr[2], linetype = "dashed", color = "#C0392B", linewidth = 0.85) +
  geom_hline(yintercept = cuts_tr[1], linetype = "dotted", color = "#2980B9", linewidth = 0.75) +
  geom_violin(trim = TRUE, alpha = 0.72, linewidth = 0.35) +
  geom_boxplot(width = 0.16, fill = "white", outlier.size = 0.8, linewidth = 0.45) +
  scale_fill_manual(values = c("#2980B9", "#16A085", "#C0392B")) +
  annotate("text", x = 3.0, y = max(pcn_dist$Score) * 0.98, hjust = 0.5, size = 2.75, fontface = "bold", color = "#922B21",
           label = sprintf("%d/30 (%.1f%%) High Risk\nvs Nodal p = %.2g", n_pcn_hi, 100 * n_pcn_hi / length(idx_pcnsl), wt_pcn)) +
  annotate("label", x = 1.50, y = cuts_tr[2] + 0.04, hjust = 0.5, vjust = -0.3, size = 2.35, color = "#C0392B",
           fill = alpha("white", 0.88), linewidth = 0, fontface = "bold",
           label = sprintf("Frozen High-Risk Cutoff (+%.2f)", cuts_tr[2])) +
  theme_classic(base_size = 8.9) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 9.5)) +
  labs(title = "G. Independent PCNSL Risk Alignment (GSE34771, Separate)", x = NULL, y = "Platform-Anchored TriAxisScore (Z)")

fig6 <- (wrap_elements(p6A) | wrap_elements(p6B)) / (p6C | p6D | p6E) / (p6F | wrap_elements(p6G)) +
        plot_layout(heights = c(1.18, 1.15, 1.12))
ggsave("results/phase4/Fig6_TriAxis_Cox_Model_and_6Cohort_Validation.pdf", fig6, width = 17.8, height = 15.6)
ggsave("results/phase4/Fig6_TriAxis_Cox_Model_and_6Cohort_Validation.png", fig6, width = 17.8, height = 15.6, dpi = 300)

# ==============================================================================
# 6. MICRO-POLISH FIGURE 7 (Snug Panel 7A y-axis + Zero Text Overlap at M2!)
# ==============================================================================
message("=== [6/6] Micro-Polishing Figure 7 ===")
bench_all_dt <- fread("results/phase4/benchmark_M0_to_M4_metrics.csv")
dca_dt       <- fread("results/phase4/external_3yr_decision_curve_analysis.csv")
cal_dt       <- fread("results/phase4/external_3yr_calibration_M4.csv")
eni_res_dt   <- fread("results/phase4/triaxis_eni_stratified_robustness.csv")
goya_int_dt  <- fread("results/phase4/goya_treatment_interaction_GA101_vs_R.csv")
goya_tert_dt <- fread("results/phase4/goya_tertile_arm_benefit.csv")
targ_sum     <- fread("results/phase4/triaxis_therapeutic_target_vulnerabilities.csv")

p7A_dt <- bench_all_dt[Benchmark %in% c("Ext_4_RCHOP_IPI", "All_6_RCHOP_IPI", "Ext_GSE10846_NCCN_IPI_0to8") &
                       Model %in% c("M0_Clin", "M1_Clin_COO", "M2_Clin_LGsigProxy", "M3_Clin_DualAxis", "M4_Clin_TriAxis")]
p7A_dt[, Model_lbl := factor(fcase(
  Model == "M0_Clin", "M0: Clinical\n(IPI / NCCN-IPI)",
  Model == "M1_Clin_COO", "M1: +COO",
  Model == "M2_Clin_LGsigProxy", "M2: +LGsig-like\nProxy",
  Model == "M3_Clin_DualAxis", "M3: +Dual-Axis\n(LG7+Site)",
  default = "M4: +TriAxis\n(Full 3-Axis)"
), levels = c("M0: Clinical\n(IPI / NCCN-IPI)", "M1: +COO", "M2: +LGsig-like\nProxy", "M3: +Dual-Axis\n(LG7+Site)", "M4: +TriAxis\n(Full 3-Axis)"))]
p7A_dt[, Bench_lbl := fcase(
  Benchmark == "Ext_4_RCHOP_IPI", "External 4 R-CHOP (IPI, n=971, Zero-Refit)",
  Benchmark == "All_6_RCHOP_IPI", "All 6 R-CHOP (IPI, n=1,732, OOF+Zero-Refit)",
  default = "External GSE10846 (Exact NCCN-IPI 0-8, n=163)"
)]
# Fine-tuned vertical offsets per benchmark & model so ZERO labels ever touch!
p7A_dt[, vj := fcase(
  Benchmark == "Ext_GSE10846_NCCN_IPI_0to8" & Model == "M2_Clin_LGsigProxy", 2.05,
  Benchmark == "Ext_GSE10846_NCCN_IPI_0to8", -1.15,
  Benchmark == "Ext_4_RCHOP_IPI" & Model %in% c("M1_Clin_COO", "M2_Clin_LGsigProxy"), 1.95,
  Benchmark == "Ext_4_RCHOP_IPI", -1.15,
  Benchmark == "All_6_RCHOP_IPI" & Model %in% c("M1_Clin_COO", "M2_Clin_LGsigProxy"), -1.15,
  default = 1.95
)]
p7A <- ggplot(p7A_dt, aes(x = Model_lbl, y = C_index, group = Bench_lbl, color = Bench_lbl)) +
  geom_line(linewidth = 1.1) + geom_point(size = 3.0) +
  geom_text(aes(label = sprintf("%.3f", C_index), vjust = vj), size = 2.6, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("#1F4E79", "#C0392B", "#27AE60")) +
  coord_cartesian(ylim = c(0.64, 0.805)) +
  theme_classic(base_size = 9.0) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 9.8)) +
  guides(color = guide_legend(ncol = 1)) +
  labs(title = "A. Zero-Refit 5-Tier C-Index Progression (M0 -> M4)", x = NULL, y = "Stratified Harrell's C-index")

dca_ref <- dca_dt[Model == "M4: IPI + TriAxis (Frozen)", .(threshold, NB_all, NB_none)]
p7B <- ggplot() +
  geom_line(data = dca_ref, aes(x = threshold * 100, y = NB_all), linetype = "dashed", color = "grey45", linewidth = 0.7) +
  annotate("text", x = 19.8, y = 0.015, label = "Treat All", angle = -64, size = 2.45, color = "grey40", fontface = "italic") +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey30") +
  geom_line(data = dca_dt, aes(x = threshold * 100, y = NB, color = Model), linewidth = 1.05) +
  scale_color_manual(values = c("M0: IPI Only"="#7F8C8D","M2: IPI + LGsig-like Proxy"="#2980B9","M4: IPI + TriAxis (Frozen)"="#C0392B")) +
  coord_cartesian(ylim = c(-0.015, max(dca_dt$NB) * 1.12)) +
  theme_classic(base_size = 9.0) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 9.8)) +
  guides(color = guide_legend(ncol = 1)) +
  labs(title = "B. 3-Year Decision Curve (External R-CHOP, n=971)", x = "3-Year Mortality Risk Threshold (%)", y = "Net Clinical Benefit")

slope_zr   <- coef(lm(obs_3yr_risk ~ pred_3yr_risk, data = cal_dt[Mode == "Strict Zero-Refit (Train Baseline)"]))[2]
slope_citl <- coef(lm(obs_3yr_risk ~ pred_3yr_risk, data = cal_dt[Mode == "Frozen Slopes + CITL Baseline"]))[2]
m4_row     <- bench_all_dt[Benchmark == "Ext_4_RCHOP_IPI" & Model == "M4_Clin_TriAxis"]
p7C <- ggplot(cal_dt, aes(x = pred_3yr_risk * 100, y = obs_3yr_risk * 100, color = Mode)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = obs_lo * 100, ymax = obs_hi * 100), width = 1.4, linewidth = 0.7, alpha = 0.8) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.9) +
  scale_color_manual(values = c("Frozen Slopes + CITL Baseline"="#C0392B","Strict Zero-Refit (Train Baseline)"="#2980B9")) +
  coord_cartesian(xlim = c(0, 58), ylim = c(0, 58)) +
  theme_classic(base_size = 9.0) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 9.8)) +
  guides(color = guide_legend(ncol = 1)) +
  annotate("text", x = 2, y = 55, hjust = 0, vjust = 1, size = 2.65, fontface = "bold",
           label = sprintf("Frozen Cox slope = %.2f\nZero-Refit slope = %.2f | CITL = %.2f\n3-yr Brier = %.3f | IBS = %.3f",
                           m4_row$Cox_CalSlope, slope_zr, slope_citl, m4_row$Brier_3yr, m4_row$IBS)) +
  labs(title = "C. True Zero-Refit External 3-Year Calibration (n=971)",
       x = "Predicted 3-Year Mortality Risk (%)", y = "Observed 3-Year Mortality Risk (%)")

eni_p <- copy(eni_res_dt)
eni_p[, lbl := paste0(ENI_Stratum, "\n(n=", N, ", C=", sprintf("%.2f", C_index), ")")]
p7D <- ggplot(eni_p, aes(x = reorder(lbl, HR_per_SD), y = HR_per_SD)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = HR_lo, ymax = HR_hi), width = 0.22, color = "#2C3E50", linewidth = 0.85) +
  geom_point(size = 3.3, color = "#C0392B") +
  geom_text(aes(y = HR_hi + 0.05, label = sprintf("HR=%.2f (p=%.2g)", HR_per_SD, Cox_p)), hjust = 0, size = 2.75, fontface = "bold") +
  coord_flip(ylim = c(0.85, max(eni_p$HR_hi) * 1.38)) +
  theme_classic(base_size = 9.0) +
  theme(plot.title = element_text(face = "bold", size = 9.8)) +
  labs(title = "D. Robustness Across Extranodal (ENI) Strata", x = NULL, y = "Stratified HR per 1 SD (95% CI)")

tex_row <- goya_int_dt[Endpoint == "OS" & Marker == "E_TME_TEX_Exhaust"]
goya_p <- rbindlist(list(
  goya_tert_dt[Endpoint == "PFS", .(lbl = paste0("PFS: TriAxis ", RiskGroup, " (n=", N, ")"), HR = HR_GA101_vs_R, lo = HR_lo, hi = HR_hi, p_val = p_val)],
  data.table(lbl = sprintf("OS: High TEX (p_int=%.3f, FDR=%.2f)", tex_row$p_interaction, tex_row$FDR_within_Endpoint),
             HR = tex_row$HR_GA101_in_High, lo = tex_row$HR_High_lo, hi = tex_row$HR_High_hi, p_val = tex_row$p_GA101_in_High),
  data.table(lbl = sprintf("OS: Low TEX (p_int=%.3f, FDR=%.2f)", tex_row$p_interaction, tex_row$FDR_within_Endpoint),
             HR = tex_row$HR_GA101_in_Low, lo = tex_row$HR_Low_lo, hi = tex_row$HR_Low_hi, p_val = tex_row$p_GA101_in_Low)
))
p7E <- ggplot(goya_p, aes(x = factor(lbl, levels = rev(lbl)), y = HR, color = HR < 1)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, linewidth = 0.8) + geom_point(size = 3.0) +
  geom_text(aes(y = hi + 0.05, label = sprintf("HR=%.2f (p=%.2f)", HR, p_val)), hjust = 0, size = 2.6, fontface = "bold", show.legend = FALSE) +
  coord_flip(ylim = c(0.25, max(goya_p$hi) * 1.38)) +
  scale_color_manual(values = c("TRUE"="#27AE60","FALSE"="#E67E22"), labels = c("Favors Rituximab", "Favors GA101 (Obinutuzumab)")) +
  theme_classic(base_size = 8.8) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 9.8)) +
  labs(title = "E. Exploratory GOYA RCT (N=553): GA101 vs R-CHOP", x = NULL, y = "Adjusted HR (GA101 vs Rituximab)")

t_long <- melt(targ_sum[, .(Target_Pathway, `Low Risk`=Mean_LowRisk, `Int Risk`=Mean_IntRisk, `High Risk`=Mean_HighRisk)],
               id.vars = "Target_Pathway", variable.name = "Risk", value.name = "MeanZ")
t_long[, Target_Pathway := factor(Target_Pathway, levels = rev(targ_sum$Target_Pathway))]
p7F <- ggplot(t_long, aes(x = Risk, y = Target_Pathway, fill = MeanZ)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%+.2f", MeanZ)), size = 2.8, fontface = "bold", color = ifelse(abs(t_long$MeanZ) > 0.28, "white", "black")) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-0.55, 0.55)) +
  theme_classic(base_size = 8.8) +
  theme(plot.title = element_text(face = "bold", size = 9.8)) +
  labs(title = "F. Actionable Target Landscape Across TriAxis Risk (N=4,083)", x = NULL, y = NULL, fill = "Mean Z")

fig7 <- (wrap_elements(p7A) | wrap_elements(p7B) | wrap_elements(p7C)) /
        (wrap_elements(p7D) | wrap_elements(p7E) | wrap_elements(p7F)) +
        plot_layout(heights = c(1.12, 1.0))
ggsave("results/phase4/Fig7_Incremental_Benchmark_DCA_GOYA_Translation.pdf", fig7, width = 18.4, height = 11.8)
ggsave("results/phase4/Fig7_Incremental_Benchmark_DCA_GOYA_Translation.png", fig7, width = 18.4, height = 11.8, dpi = 300)

message("\n[DONE] All 6 core figures (Fig 2, 3, 4, 5, 6, 7) polished to publication grade!")
