#!/usr/bin/env Rscript
# ==============================================================================
# Phase 2A-QC: Principled Multi-Compartment Anti-Leakage Refinement for G_PEF
#   Ensures ZERO authentic TME immune (Macrophage/Microglia/T/NK) or nodal
#   Stromal/CAF/Endothelial genes (e.g., SPP1, DCN, IGFBP7, SELENOP) enter G_PEF!
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(SummarizedExperiment)
})

get_expr_mat <- function(obj, layer = "data") {
  tryCatch(LayerData(obj, assay = "RNA", layer = layer),
           error = function(e) GetAssayData(obj, assay = "RNA", slot = layer))
}

pef_old <- fread("data_processed/singlecell/PEF_exclusion_genes.csv")
sigs    <- readRDS("data_processed/singlecell/sc_tme_signature_genes.rds")
tme_all_genes <- unique(unlist(sigs))

# 1. Inspect compartment-level expression in PCNSL scRNA (GSE181304)
seu_pcnsl <- readRDS("data_processed/singlecell/seu_pcnsl_annotated.rds")
expr_p <- get_expr_mat(seu_pcnsl, "data")
comp <- seu_pcnsl$cell_lineage
message("PCNSL cell lineages:")
print(table(comp))

# Also load Nodal DLBCL scRNA (GSE182434) with cell-type stratified expression
steen_meta <- fread("data_raw/singlecell/GSE182434/GSE182434_cell_annotation.txt.gz")
dlbcl_meta <- steen_meta[Tissue == "DLBCL"]
hdr <- names(fread("data_raw/singlecell/GSE182434/GSE182434_raw_count_matrix.txt.gz", nrows = 0))
sel_cols <- c(hdr[1], intersect(hdr[-1], dlbcl_meta$ID))
steen_cnt  <- fread("data_raw/singlecell/GSE182434/GSE182434_raw_count_matrix.txt.gz", select = sel_cols)
gene_col   <- colnames(steen_cnt)[1]
gnames     <- as.character(steen_cnt[[gene_col]])
keep_g     <- !is.na(gnames) & gnames != "" & !duplicated(gnames)
steen_cnt  <- steen_cnt[keep_g]; gnames <- gnames[keep_g]
mat_s      <- as.matrix(steen_cnt[, -1, with = FALSE])
rownames(mat_s) <- gnames
dlbcl_meta <- dlbcl_meta[ID %in% colnames(mat_s)]

# Load LymphoMAP nodal LBCL bulk RNA-seq (153 nodal tumors)
load("data_raw/singlecell/LymphoMapR/train_data.rda")
lm_logtpm <- as.matrix(assay(train_data, "logTPM"))

# Helper to compute fraction > 0 safely
calc_frac <- function(mat, cells, genes) {
  out <- rep(0, length(genes)); names(out) <- genes
  ov <- intersect(genes, rownames(mat))
  if (length(ov) > 0 && length(cells) > 0) {
    out[ov] <- Matrix::rowMeans(mat[ov, cells, drop = FALSE] > 0)
  }
  out
}

# Re-evaluate ALL candidate genes from empirical PCNSL + canonical panels
emp_all <- fread("data_processed/singlecell/pcnsl_parenchyma_enrichment_all_genes.csv")
cand_genes <- unique(c(pef_old$gene, emp_all[delta_log2 > 2.0 & frac_parenchyma > 0.15]$gene))

f_pcnsl_par   <- calc_frac(expr_p, colnames(seu_pcnsl)[comp %in% c("Oligodendro", "Neuron_OPC")], cand_genes)
f_pcnsl_malig <- calc_frac(expr_p, colnames(seu_pcnsl)[comp == "B_Malignant"], cand_genes)
f_pcnsl_tnk   <- calc_frac(expr_p, colnames(seu_pcnsl)[comp == "T_NK"], cand_genes)
f_pcnsl_myel  <- calc_frac(expr_p, colnames(seu_pcnsl)[comp == "Myeloid_Micro"], cand_genes)
f_pcnsl_vasc  <- calc_frac(expr_p, colnames(seu_pcnsl)[comp == "Vascular_Str"], cand_genes)

# Cell-type stratified fractions in GSE182434 nodal DLBCL
message("GSE182434 Nodal DLBCL CellTypes:")
print(table(dlbcl_meta$CellType))
ct_list <- unique(dlbcl_meta$CellType)
nodal_ct_max <- rep(0, length(cand_genes)); names(nodal_ct_max) <- cand_genes
nodal_ct_which <- rep("", length(cand_genes)); names(nodal_ct_which) <- cand_genes
for (ct in ct_list) {
  cids <- dlbcl_meta[CellType == ct]$ID
  if (length(cids) < 20) next
  fv <- calc_frac(mat_s, cids, cand_genes)
  higher <- fv > nodal_ct_max
  nodal_ct_max[higher] <- fv[higher]
  nodal_ct_which[higher] <- ct
}

# Median logTPM in 153 nodal LBCLs (LymphoMAP training set)
lm_med <- rep(0, length(cand_genes)); names(lm_med) <- cand_genes
ov_lm  <- intersect(cand_genes, rownames(lm_logtpm))
lm_med[ov_lm] <- apply(lm_logtpm[ov_lm, , drop = FALSE], 1, median, na.rm = TRUE)

audit <- data.table(
  gene = cand_genes,
  in_old_pef = cand_genes %in% pef_old$gene,
  organs_old = pef_old$organs[match(cand_genes, pef_old$gene)],
  in_tme_sigs = cand_genes %in% tme_all_genes,
  f_pcnsl_par = round(f_pcnsl_par, 4),
  f_pcnsl_malig = round(f_pcnsl_malig, 4),
  f_pcnsl_tnk = round(f_pcnsl_tnk, 4),
  f_pcnsl_myel = round(f_pcnsl_myel, 4),
  f_pcnsl_vasc = round(f_pcnsl_vasc, 4),
  nodal_ct_max = round(nodal_ct_max, 4),
  nodal_ct_which = nodal_ct_which,
  lm_nodal_med_logTPM = round(lm_med, 3)
)

message("\n=== Inspecting ALL previously included PEF genes with ANY immune/stromal/nodal leakage ===")
leakers <- audit[in_old_pef == TRUE & (in_tme_sigs == TRUE | f_pcnsl_myel >= 0.10 | f_pcnsl_vasc >= 0.15 | nodal_ct_max >= 0.10 | lm_nodal_med_logTPM >= 3.0)]
print(leakers[order(-lm_nodal_med_logTPM)])

# Principled multi-compartment anti-leakage guard:
# Drop any gene that is:
#  (a) in our canonical immune/stromal TME signatures, OR
#  (b) expressed in >=10% of PCNSL Myeloid/Microglia (immune TAM leakage e.g. SPP1, SELENOP), OR
#  (c) expressed in >=15% of PCNSL Vascular/Stromal cells (CAF/Endothelial leakage e.g. DCN, IGFBP7, PPP1R14A), OR
#  (d) expressed in >=10% of ANY nodal DLBCL cell compartment (B, T, NK, Macrophage in GSE182434), OR
#  (e) abundantly expressed in nodal LBCL bulk RNA-seq (median logTPM >= 3.5 across 153 nodal LBCLs, i.e., ~10 TPM)
keep_flag <- !(audit$in_tme_sigs |
               audit$f_pcnsl_myel >= 0.10 |
               audit$f_pcnsl_vasc >= 0.15 |
               audit$nodal_ct_max >= 0.10 |
               audit$lm_nodal_med_logTPM >= 3.5)

drop_genes <- audit[in_old_pef == TRUE & !keep_flag]$gene
message(sprintf("\nDropping %d immune/stromal-leaking genes from G_PEF: %s",
                length(drop_genes), paste(drop_genes, collapse = ", ")))

pef_clean <- pef_old[!(gene %in% drop_genes)]
# Append audit diagnostics for full transparency
pef_clean <- merge(pef_clean,
                   audit[, .(gene, f_pcnsl_myel, f_pcnsl_vasc, nodal_ct_max, nodal_ct_which, lm_nodal_med_logTPM)],
                   by = "gene", all.x = TRUE, sort = FALSE)
fwrite(pef_clean[order(-max_delta_log2, gene)], "data_processed/singlecell/PEF_exclusion_genes.csv")
fwrite(audit[in_old_pef == TRUE], "results/phase2/PEF_anti_leakage_audit_table.csv")
message(sprintf("[SAVED] Purified G_PEF: %d -> %d pure non-immune organ parenchyma genes (0 TME overlap!)",
                nrow(pef_old), nrow(pef_clean)))
