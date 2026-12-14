suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(ggplot2)
  library(patchwork)
})

master_clin <- fread("data_processed/clinical/master_bulk_clinical.csv")
pef_genes   <- fread("data_processed/singlecell/PEF_exclusion_genes.csv")$gene
site_lm     <- fread("results/phase2/summary_tme_lymphomap_by_site.csv")
ldh_sum     <- fread("results/phase2/summary_tme_lymphomap_by_LDH.csv")

message("=== Checking available Site vs Nodal sample counts per cohort ===")
site_tab <- master_clin[toupper(as.character(include_main_dlbcl)) == "TRUE" &
                        site_domain %in% c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa", "Other_Extranodal"),
                        .N, by = .(cohort, site_domain)][order(cohort, site_domain)]
print(site_tab)

audit_site_deg <- function(coh_name, grp_col_val, ref_val = "Nodal") {
  rds_path <- file.path("data_processed/expression_clean", paste0(coh_name, "_log2expr.rds"))
  if (!file.exists(rds_path)) return(NULL)
  mat <- readRDS(rds_path)
  cl  <- master_clin[cohort == coh_name & toupper(as.character(include_main_dlbcl)) == "TRUE" &
                     sample_id %in% colnames(mat)]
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
    n_genes_tested = nrow(tt_dt),
    n_sig_up_raw = nrow(sig_up),
    pef_in_top50_up = sum(top50$gene %in% pef_genes),
    pef_pct_top50_up = round(100 * mean(top50$gene %in% pef_genes), 1),
    pef_in_top100_up = sum(top100$gene %in% pef_genes),
    pef_pct_top100_up = round(100 * mean(top100$gene %in% pef_genes), 1),
    pef_in_sig_up = sum(sig_up$gene %in% pef_genes),
    pef_pct_sig_up = ifelse(nrow(sig_up) > 0, round(100 * mean(sig_up$gene %in% pef_genes), 1), 0.0),
    top5_pef_contaminants = paste(head(intersect(top50$gene, pef_genes), 5), collapse = ",")
  )
}

deg_audit_list <- list()
for (spec in list(
  c("GSE10524", "IP_CNS"), c("GSE10524", "IP_Testis"),
  c("GSE61578", "IP_CNS"), c("GSE61578", "IP_Testis"),
  c("GSE11392", "IP_CNS"), c("GSE11392", "GI_Mucosa"), c("GSE11392", "Other_Extranodal"),
  c("TCGA-DLBC", "GI_Mucosa"), c("TCGA-DLBC", "Other_Extranodal"),
  c("GSE23501", "GI_Mucosa"), c("GSE23501", "Other_Extranodal")
)) {
  res <- audit_site_deg(spec[1], spec[2])
  if (!is.null(res)) deg_audit_list[[paste(spec, collapse = "_")]] <- res
}
deg_audit_dt <- rbindlist(deg_audit_list)
fwrite(deg_audit_dt, "results/phase2/biopsy_site_parenchyma_contamination_audit.csv")
message("\n=== Parenchyma Contamination Audit (All Eligible Site vs Nodal Contrasts) ===")
print(deg_audit_dt)

# Clean labels for plotting
deg_audit_dt[, label_short := paste0(cohort, ": ", gsub("_vs_Nodal", "", contrast),
                                     " (n=", n_site, " vs ", n_nodal, ")")]

p_cont <- ggplot(deg_audit_dt, aes(x = reorder(label_short, pef_pct_top50_up), y = pef_pct_top50_up)) +
  geom_col(fill = "#C0392B", alpha = 0.85, width = 0.65) +
  geom_text(aes(label = paste0(pef_pct_top50_up, "%")), hjust = -0.15, size = 3.2, fontface = "bold") +
  coord_flip() +
  scale_y_continuous(limits = c(0, max(deg_audit_dt$pef_pct_top50_up, 20) * 1.22), expand = c(0, 0)) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5)) +
  labs(title = "A. Parenchyma Contamination in Top-50 Naive Site DEGs",
       x = NULL, y = "% of Top-50 Up-Regulated Genes in G_PEF")

site_order <- c("Nodal", "IP_CNS", "IP_Testis", "GI_Mucosa", "Other_Extranodal")
site_lm[, site_domain := factor(site_domain, levels = site_order)]
site_lm[, site_label := paste0(site_domain, "\n(n=", n, ")")]
site_label_levels <- site_lm[order(site_domain)]$site_label
lm_site_long <- melt(site_lm[, .(site_label, FMAC = pct_FMAC, LN = pct_LN, TEX = pct_TEX)],
                     id.vars = "site_label", variable.name = "LymphoMAP", value.name = "Pct")
lm_site_long[, site_label := factor(site_label, levels = site_label_levels)]

p_lm_site <- ggplot(lm_site_long, aes(x = site_label, y = Pct, fill = LymphoMAP)) +
  geom_col(position = "stack", width = 0.65) +
  geom_text(aes(label = ifelse(Pct >= 10, paste0(round(Pct, 0), "%"), "")),
            position = position_stack(vjust = 0.5), color = "white", size = 3, fontface = "bold") +
  scale_fill_manual(values = c("FMAC" = "#D98880", "LN" = "#5499C7", "TEX" = "#884EA0")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1),
        plot.title = element_text(face = "bold", size = 10.5),
        legend.position = "bottom") +
  labs(title = "B. LymphoMAP TME Archetypes by Anatomic Site", x = NULL, y = "Percentage (%)")

ldh_sum[, group_lbl := paste0(cohort, "\nLDH ", ldh_binary, " (n=", n, ")")]
lm_ldh_long <- melt(ldh_sum[, .(group_lbl, FMAC = pct_FMAC, LN = pct_LN, TEX = pct_TEX)],
                    id.vars = "group_lbl", variable.name = "LymphoMAP", value.name = "Pct")

p_lm_ldh <- ggplot(lm_ldh_long, aes(x = group_lbl, y = Pct, fill = LymphoMAP)) +
  geom_col(position = "stack", width = 0.6) +
  geom_text(aes(label = ifelse(Pct >= 10, paste0(round(Pct, 0), "%"), "")),
            position = position_stack(vjust = 0.5), color = "white", size = 3, fontface = "bold") +
  scale_fill_manual(values = c("FMAC" = "#D98880", "LN" = "#5499C7", "TEX" = "#884EA0")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1),
        plot.title = element_text(face = "bold", size = 10.5),
        legend.position = "bottom") +
  labs(title = "C. LymphoMAP Archetypes by Serum LDH Status", x = NULL, y = "Percentage (%)")

fig2b <- (p_cont | p_lm_site | p_lm_ldh) + plot_layout(widths = c(1.25, 1.0, 0.95))
ggsave("results/phase2/Fig2B_ParenchymaContamination_and_LymphoMAP.pdf", fig2b, width = 16, height = 5.5)
ggsave("results/phase2/Fig2B_ParenchymaContamination_and_LymphoMAP.png", fig2b, width = 16, height = 5.5, dpi = 300)
message("\n[DONE] Refreshed biopsy_site_parenchyma_contamination_audit.csv and Fig2B!")
