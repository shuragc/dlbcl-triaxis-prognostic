#!/usr/bin/env Rscript
# ==============================================================================
# Phase 3D: Figure 5 (Biopsy-Site Drift Audit & Unified Tri-Axis Coupling Across
#           N=4,083 Pure DLBCL) + Polish Fig3D to Standardized Cohen's d
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

df <- fread("data_processed/triaxis/master_triaxis_4083_dlbcl.csv", data.table = TRUE)
drift_dt <- fread("results/phase3/axis2_biopsy_site_drift_audit.csv", data.table = TRUE)

# ------------------------------------------------------------------------------
# 1. Compute Full 13x13 Tri-Axis Correlation Matrix (N=4,083 Pure DLBCL)
# ------------------------------------------------------------------------------
tri_cols <- c(
  "g_MCD", "g_BN2", "g_EZB", "g_ST2", "g_MYC_DZ", "g_N1", "g_A53",
  "E_ImmuneEscape_MHC", "E_TME_TEX_Exhaust", "E_TME_FMAC_SPP1", "E_TME_LN_Protect", "E_IP_Adaptation",
  "M_LDH_coh_z"
)
tri_labels <- c(
  "G1: MCD", "G2: BN2", "G3: EZB", "G4: ST2", "G5: MYC/DZ", "G6: N1", "G7: A53",
  "E1: MHC Escape", "E2: TEX Exhaust", "E3: FMAC/SPP1", "E4: LN Protect", "E5: IP Adapt",
  "M1: LDH-RNA"
)
M_tri <- as.matrix(df[, ..tri_cols])
colnames(M_tri) <- tri_labels
cor_mat <- cor(M_tri, use = "pairwise.complete.obs", method = "spearman")
cor_dt <- as.data.table(as.table(round(cor_mat, 3)))
setnames(cor_dt, c("Var1", "Var2", "Rho"))
fwrite(as.data.table(cor_mat, keep.rownames = "Axis"), "results/phase3/triaxis_13x13_spearman_correlation.csv")

# Audit maximum cross-axis |rho| (proving non-redundancy across Axis 1, Axis 2, Axis 3!)
a1_l <- tri_labels[1:7]; a2_l <- tri_labels[8:12]; a3_l <- tri_labels[13]
message(sprintf("Max cross-axis |rho|: Axis1-Axis3 = %.3f | Axis2-Axis3 = %.3f | Axis1-Axis2 = %.3f",
                max(abs(cor_mat[a1_l, a3_l])), max(abs(cor_mat[a2_l, a3_l])), max(abs(cor_mat[a1_l, a2_l]))))

# ------------------------------------------------------------------------------
# 2. Figure 5: Biopsy-Site Drift + Unified 13D Tri-Axis Coupling Landscape
# ------------------------------------------------------------------------------
# Panel A: Classifier Flip Rate (%) When G_PEF Is Omitted (Raw vs PEF-Cleaned)
site_ord <- c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa", "Other_Extranodal")
drift_long <- melt(drift_dt[, .(
  site_domain,
  `LG7-RNA (Unfiltered)` = LG7_FlipRate_pct,
  `LymphoMAP (Unfiltered)` = LymphoMAP_FlipRate_pct,
  `COO (20-gene LPS)` = COO_FlipRate_pct
)], id.vars = "site_domain", variable.name = "Classifier", value.name = "FlipPct")
drift_long[, site_domain := factor(site_domain, levels = site_ord)]

p5A <- ggplot(drift_long, aes(x = site_domain, y = FlipPct, fill = Classifier)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  geom_text(aes(label = ifelse(FlipPct > 0, sprintf("%.1f%%", FlipPct), "0%")),
            position = position_dodge(width = 0.75), vjust = -0.35, size = 2.7, fontface = "bold") +
  scale_fill_manual(values = c("#C0392B", "#2980B9", "#7F8C8D")) +
  coord_cartesian(ylim = c(0, max(drift_long$FlipPct) * 1.18)) +
  theme_classic(base_size = 9.8) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1),
        legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10.3)) +
  labs(title = "A. Biopsy-Site Classifier Flip Rate Without G_PEF Filtering",
       x = NULL, y = "Subtype Reclassification / Flip Rate (%)")

# Panel B: 13x13 Tri-Axis Spearman Correlation Matrix Heatmap
cor_dt[, Var1 := factor(Var1, levels = tri_labels)]
cor_dt[, Var2 := factor(Var2, levels = rev(tri_labels))]
p5B <- ggplot(cor_dt, aes(x = Var1, y = Var2, fill = Rho)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", Rho)), size = 2.2,
            color = ifelse(abs(cor_dt$Rho) > 0.55, "white", "black")) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1)) +
  geom_vline(xintercept = c(7.5, 12.5), color = "black", linewidth = 0.8) +
  geom_hline(yintercept = c(1.5, 6.5), color = "black", linewidth = 0.8) +
  theme_classic(base_size = 8.8) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        plot.title = element_text(face = "bold", size = 10.3),
        legend.position = "right") +
  labs(title = "B. Unified 13D Tri-Axis Non-Redundancy Matrix (N=4,083 Pure DLBCL)",
       x = NULL, y = NULL, fill = "Spearman\nrho")

# Panel C: Tri-Axis Mean Z-Score Signature Profile Across Anatomic Sites
site_prof <- df[site_domain %in% site_ord, lapply(.SD, function(x) round(mean(x, na.rm = TRUE), 3)),
                by = site_domain, .SDcols = c("g_MCD", "g_EZB", "g_A53", "g_MYC_DZ",
                                              "E_IP_Adaptation", "E_TME_LN_Protect", "E_TME_TEX_Exhaust",
                                              "E_TME_FMAC_SPP1", "E_ImmuneEscape_MHC", "M_LDH_coh_z")]
fwrite(site_prof, "results/phase3/triaxis_site_domain_zscore_profile.csv")
sp_long <- melt(site_prof, id.vars = "site_domain", variable.name = "Axis", value.name = "MeanZ")
sp_long[, site_domain := factor(site_domain, levels = site_ord)]
sp_long[, MeanZ_cap := pmin(pmax(MeanZ, -1.6), 1.6)]
p5C <- ggplot(sp_long, aes(x = site_domain, y = Axis, fill = MeanZ_cap)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%+.2f", MeanZ)), size = 2.8, fontface = "bold",
            color = ifelse(abs(sp_long$MeanZ_cap) > 0.9, "white", "black")) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1.6, 1.6)) +
  theme_classic(base_size = 9.2) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1),
        plot.title = element_text(face = "bold", size = 10.3)) +
  labs(title = "C. Tri-Axis Landscape Across Anatomic Site Domains (Mean Z)",
       x = NULL, y = NULL, fill = "Mean Z")

# Panel D: M_LDH Metabolic-Lactate Axis Across Gold-Standard LymphGen 7 Subtypes (N=1,180!)
lg_ord <- c("EZB-MYC+", "BN2", "N1", "A53", "EZB-MYC-", "MCD", "ST2", "Other")
lg_ldh <- df[lymphgen_7 %in% lg_ord]
lg_ldh[, lymphgen_7 := factor(lymphgen_7, levels = lg_ord)]
kw_lg <- kruskal.test(M_LDH_coh_z ~ lymphgen_7, data = lg_ldh)
p5D <- ggplot(lg_ldh, aes(x = lymphgen_7, y = M_LDH_coh_z, fill = lymphgen_7)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_boxplot(outlier.size = 0.7, alpha = 0.85, width = 0.62) +
  scale_fill_manual(values = c(
    "EZB-MYC+" = "#8E1600", "BN2" = "#E67E22", "N1" = "#8E44AD", "A53" = "#2C3E50",
    "EZB-MYC-" = "#2980B9", "MCD" = "#C0392B", "ST2" = "#27AE60", "Other" = "#95A5A6"
  )) +
  theme_classic(base_size = 9.5) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none",
        plot.title = element_text(face = "bold", size = 10.3)) +
  labs(title = sprintf("D. LDH-RNA Metabolic Axis Across Gold-Standard LymphGen 7 (Kruskal p=%.2g)", kw_lg$p.value),
       x = NULL, y = "M_LDH Score (Cohort-Standardized Z)")

fig5 <- (p5A | p5B) / (p5C | p5D) + plot_layout(heights = c(1.15, 1.0))
ggsave("results/phase3/Fig5_BiopsyDrift_and_TriAxis_Coupling.pdf", fig5, width = 16, height = 11.8)
ggsave("results/phase3/Fig5_BiopsyDrift_and_TriAxis_Coupling.png", fig5, width = 16, height = 11.8, dpi = 300)

# ------------------------------------------------------------------------------
# 3. Also Polish Fig3D to Standardized Cohen's d so all 8 bars share 1 clean scale
# ------------------------------------------------------------------------------
vp_dt   <- fread("results/phase3/axis2_variance_partitioning_genotype_vs_site.csv")
mcd_lm  <- fread("results/phase3/axis2_within_mcd_lymphomap.csv")
ln_perm <- fread("results/phase3/axis2_regional_ln_permutation_B5000.csv")

# Compute exact Cohen's d on TCGA-DLBC regional LN (Deep n=5 vs Superficial n=20)
ln_dt <- df[cohort == "TCGA-DLBC" & ln_region_group %in% c(
  "Superficial_HeadNeck", "Superficial_Axilla", "Superficial_Inguinal", "Deep_Abdominal", "Deep_Thoracic"
)]
ln_dt[, ln_depth := ifelse(grepl("^Superficial", ln_region_group), "Deep_LN", "Superficial_LN")]
# Wait: fix polarity! Deep_LN is !grepl("^Superficial")
ln_dt[, ln_depth := ifelse(grepl("^Superficial", ln_region_group), "Superficial_LN", "Deep_LN")]
clip_p <- function(p) pmin(pmax(p, 1e-3), 1 - 1e-3)
ln_dt[, `:=`(
  LM_logit_FMAC = log(clip_p(prob_FMAC) / (1 - clip_p(prob_FMAC))),
  LM_logit_LN   = log(clip_p(prob_LN)   / (1 - clip_p(prob_LN))),
  LM_logit_TEX  = log(clip_p(prob_TEX)  / (1 - clip_p(prob_TEX)))
)]
ln_perm[, cohens_d := sapply(feature, function(ft) {
  v <- ln_dt[[ft]]
  vd <- v[ln_dt$ln_depth == "Deep_LN"]; vs <- v[ln_dt$ln_depth == "Superficial_LN"]
  sp <- sqrt(((length(vd)-1)*var(vd) + (length(vs)-1)*var(vs)) / (length(vd)+length(vs)-2))
  round((mean(vd) - mean(vs)) / sp, 3)
})]
fwrite(ln_perm, "results/phase3/axis2_regional_ln_permutation_B5000.csv")

# Re-render Figure 3 with Cohen's d in Panel D
vp_top <- copy(vp_dt[order(-(R2_Site_unique + R2_Genotype_unique + R2_Shared_G_S))])
vp_top[, pheno_lbl := paste0(gsub("^(Malig_|TME_|LM_logit_)", "", phenotype), ifelse(FDR_Site_given_G < 0.05, " *", ""))]
vp_long <- melt(vp_top[, .(pheno_lbl, Genotype_Unique = R2_Genotype_unique,
                           Shared_G_S = R2_Shared_G_S, Site_Unique = R2_Site_unique,
                           GxS_Interact = R2_GxS_interaction)],
                id.vars = "pheno_lbl", variable.name = "Source", value.name = "VarPct")
vp_long[, pheno_lbl := factor(pheno_lbl, levels = vp_top[order(R2_Site_unique)]$pheno_lbl)]
vp_long[, Source := factor(Source, levels = c("GxS_Interact", "Site_Unique", "Shared_G_S", "Genotype_Unique"))]
p3A <- ggplot(vp_long, aes(x = pheno_lbl, y = VarPct, fill = Source)) +
  geom_col(width = 0.72) + coord_flip() +
  scale_fill_manual(values = c("Genotype_Unique"="#2C3E50","Shared_G_S"="#95A5A6","Site_Unique"="#C0392B","GxS_Interact"="#F39C12"),
                    labels = c("G×S Interaction","Site-Unique (|G,Cohort)","Shared (G+S Confounded)","Genotype-Unique (|S,Cohort)")) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.5)) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "A. Variance Partitioning: LG7-RNA Genotype vs Anatomic Site (* Site FDR<0.05)",
       x = NULL, y = "% of Cohort-Adjusted Biological Variance Explained")

mcd_all <- df[LG7_RNA_core == "MCD" & site_domain %in% c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa")]
mcd_plot_feats <- c("TME_LN_FRC_GC_Niche", "TME_Stromal1_ECM_Fibro", "TME_Macrophage_SPP1_M2",
                    "TME_CD8_Exhausted", "Malig_Glycolysis_Lactate", "Malig_MHC_II")
mcd_p <- melt(mcd_all[, c("site_domain", mcd_plot_feats), with = FALSE],
              id.vars = "site_domain", variable.name = "Program", value.name = "Score")
mcd_p[, Program := gsub("^(Malig_|TME_)", "", Program)]
mcd_p[, site_domain := factor(site_domain, levels = c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa"))]
p3B <- ggplot(mcd_p, aes(x = site_domain, y = Score, fill = site_domain)) +
  geom_boxplot(outlier.size = 0.8, alpha = 0.85, width = 0.6) +
  facet_wrap(~ Program, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c("Nodal"="#2B5C8F","IP_CNS"="#C0392B","IP_Testis"="#8E44AD","GI_Mucosa"="#27AE60")) +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 28, hjust = 1), legend.position = "none", plot.title = element_text(face = "bold", size = 10.5)) +
  labs(title = "B. Within-MCD Same-Genotype Plasticity Across Organs (Nodal vs CNS vs Testis vs GI)",
       x = NULL, y = "PEF-Cleaned ssGSEA Score")

mcd_lm[, site_lbl := paste0(site_domain, "\n(n=", n, ")")]
mcd_lm_long <- melt(mcd_lm[, .(site_lbl, FMAC = pct_FMAC, LN = pct_LN, TEX = pct_TEX)],
                    id.vars = "site_lbl", variable.name = "LymphoMAP", value.name = "Pct")
p3C <- ggplot(mcd_lm_long, aes(x = site_lbl, y = Pct, fill = LymphoMAP)) +
  geom_col(position = "stack", width = 0.62) +
  geom_text(aes(label = ifelse(Pct >= 10, paste0(round(Pct, 0), "%"), "")),
            position = position_stack(vjust = 0.5), color = "white", size = 3, fontface = "bold") +
  scale_fill_manual(values = c("FMAC"="#D98880","LN"="#5499C7","TEX"="#884EA0")) +
  theme_classic(base_size = 9.8) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 10.5)) +
  labs(title = "C. Within-MCD LymphoMAP Rewiring by Organ Niche", x = NULL, y = "Percentage (%)")

ln_top8 <- ln_perm[1:8]
ln_top8[, feat_lbl := gsub("^(Malig_|TME_|LM_logit_)", "", feature)]
p3D <- ggplot(ln_top8, aes(x = reorder(feat_lbl, cohens_d), y = cohens_d, fill = cohens_d > 0)) +
  geom_col(width = 0.65, alpha = 0.88) +
  geom_hline(yintercept = 0, color = "grey30") +
  geom_text(aes(label = sprintf("d=%+.2f (p=%.2f)", cohens_d, perm_p_B5000),
                hjust = ifelse(cohens_d > 0, -0.08, 1.08)), size = 2.7, fontface = "bold") +
  coord_flip(ylim = c(-1.1, 1.25)) +
  scale_fill_manual(values = c("TRUE"="#8E44AD","FALSE"="#2980B9"),
                    labels = c("Higher in Superficial LN (n=20)", "Higher in Deep LN (n=5)")) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10.5)) +
  labs(title = "D. TCGA-DLBC Regional LN Exploratory Stratification (Cohen's d, B=5,000)",
       x = NULL, y = "Standardized Effect Size (Cohen's d: Deep - Superficial LN)")

fig3 <- (p3A | p3B) / (p3C | p3D) + plot_layout(heights = c(1.2, 0.9))
ggsave("results/phase3/Fig3_Axis2_Site_Disentanglement_and_RegionalLN.pdf", fig3, width = 16, height = 11.2)
ggsave("results/phase3/Fig3_Axis2_Site_Disentanglement_and_RegionalLN.png", fig3, width = 16, height = 11.2, dpi = 300)
message("[DONE] Figure 5 & polished Figure 3 saved!")
