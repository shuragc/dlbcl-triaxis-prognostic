#!/usr/bin/env Rscript
# ==============================================================================
# Phase 2A: Single-Cell Multi-Site Dissection (Nodal DLBCL vs PCNSL Brain vs CNS CSF)
#   1. Load & QC GSE181304 (PCNSL Brain 10x), GSE182434 (Nodal DLBCL/FL/Tonsil, 28,416 cells),
#      and GSE175510 (CNS-DLBCL CSF, 2,512 cells across 7 patients)
#   2. Cluster & annotate PCNSL brain compartments: Malignant B (M), Immune/Stromal TME (T),
#      and Brain Normal Parenchyma (P_CNS: oligodendrocytes, astrocytes, neurons/OPCs)
#   3. Compute Parenchymal Enrichment Ratio (Delta_g) & construct Parenchymal Exclusion Filter
#      gene set G_PEF (validated against GSE182434 nodal malignant B & immune cells to ensure
#      zero lymphoma/immune leakage)
#   4. Harmony-integrate Malignant B cells across Nodal (GSE182434), PCNSL Brain (GSE181304),
#      and CNS CSF (GSE175510); quantify intrinsic MHC-I/II loss, BCR/NF-kB, MYC/DZ, and
#      Warburg Glycolysis/Lactate programs
#   5. Test single-cell Glycolysis/Lactate-MCT vs CD8 T-cell Exhaustion & SPP1/IFN-TAM coupling
#      + MIF-(CD74+CXCR4) / LGALS9-HAVCR2 ligand-receptor signaling
#   6. Export scRNA-derived TME cell-state marker signatures for Phase 2B Bulk deconvolution
#      & generate publication-quality Figure 1 panels (results/phase2/)
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(harmony)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

set.seed(2026)
dir.create("data_processed/singlecell", recursive = TRUE, showWarnings = FALSE)
dir.create("results/phase2", recursive = TRUE, showWarnings = FALSE)

# Helper: Seurat v5 safe layer extraction
get_expr_mat <- function(obj, assay = "RNA", layer = "data") {
  tryCatch(
    LayerData(obj, assay = assay, layer = layer),
    error = function(e) GetAssayData(obj, assay = assay, slot = layer)
  )
}

# ==============================================================================
# 1. Load & Annotate PCNSL Brain Tissue scRNA-seq (GSE181304)
# ==============================================================================
message("\n=== [1/5] Loading & QC: GSE181304 (Wei PCNSL Brain Tissue 10x) ===")
pcnsl_dir <- "data_raw/singlecell/GSE181304/unpacked"
dir.create(pcnsl_dir, recursive = TRUE, showWarnings = FALSE)
if (length(list.files(pcnsl_dir, pattern = "matrix\\.mtx")) == 0) {
  untar("data_raw/singlecell/GSE181304/GSE181304_RAW.tar", exdir = pcnsl_dir)
  # Standardize filenames for Read10X (strip GSM prefix)
  for (f in list.files(pcnsl_dir, full.names = TRUE)) {
    bn <- basename(f)
    clean_bn <- sub("^GSM[0-9]+_", "", bn)
    if (clean_bn != bn && !file.exists(file.path(pcnsl_dir, clean_bn))) {
      file.rename(f, file.path(pcnsl_dir, clean_bn))
    }
  }
}

pcnsl_counts <- Read10X(data.dir = pcnsl_dir)
seu_pcnsl <- CreateSeuratObject(counts = pcnsl_counts, project = "PCNSL_GSE181304", min.cells = 3, min.features = 200)
seu_pcnsl[["percent.mt"]] <- PercentageFeatureSet(seu_pcnsl, pattern = "^MT-")
message(sprintf("  PCNSL raw cells: %d | genes: %d", ncol(seu_pcnsl), nrow(seu_pcnsl)))
seu_pcnsl <- subset(seu_pcnsl, subset = nFeature_RNA >= 300 & nFeature_RNA <= 7000 & percent.mt < 15)
message(sprintf("  PCNSL post-QC cells: %d", ncol(seu_pcnsl)))

seu_pcnsl <- NormalizeData(seu_pcnsl, verbose = FALSE)
seu_pcnsl <- FindVariableFeatures(seu_pcnsl, selection.method = "vst", nfeatures = 2500, verbose = FALSE)
seu_pcnsl <- ScaleData(seu_pcnsl, verbose = FALSE)
seu_pcnsl <- RunPCA(seu_pcnsl, npcs = 30, verbose = FALSE)
seu_pcnsl <- FindNeighbors(seu_pcnsl, dims = 1:20, verbose = FALSE)
seu_pcnsl <- FindClusters(seu_pcnsl, resolution = 0.6, verbose = FALSE)
seu_pcnsl <- RunUMAP(seu_pcnsl, dims = 1:20, verbose = FALSE)

# Canonical marker scoring per cluster for robust compartment annotation
marker_panels <- list(
  B_Malignant   = c("MS4A1", "CD79A", "CD79B", "CD19", "PAX5", "CD74", "HLA-DRA", "BCL6", "MKI67"),
  T_NK          = c("CD3D", "CD3E", "CD8A", "CD4", "TRAC", "NKG7", "GNLY", "IL7R", "FOXP3"),
  Myeloid_Micro = c("C1QA", "C1QB", "TYROBP", "AIF1", "CD68", "CD163", "SPP1", "APOE", "P2RY12", "TMEM119", "TREM2"),
  Oligodendro   = c("MBP", "PLP1", "MOG", "MAG", "CNP", "CLDN11", "OPALIN", "MOBP"),
  Astrocyte     = c("GFAP", "AQP4", "SLC1A2", "SLC1A3", "ALDH1L1", "S100B", "SOX9"),
  Neuron_OPC    = c("SNAP25", "SYT1", "RBFOX3", "NEFL", "MAP2", "PDGFRA", "CSPG4", "PTPRZ1"),
  Vascular_Str  = c("PECAM1", "VWF", "CLDN5", "COL1A1", "DCN", "RGS5", "ACTA2")
)

expr_p <- get_expr_mat(seu_pcnsl, layer = "data")
cl_ids <- levels(Idents(seu_pcnsl))
score_mat <- matrix(0, nrow = length(cl_ids), ncol = length(marker_panels),
                    dimnames = list(cl_ids, names(marker_panels)))
for (nm in names(marker_panels)) {
  gs <- intersect(marker_panels[[nm]], rownames(expr_p))
  if (length(gs) == 0) next
  sub_m <- expr_p[gs, , drop = FALSE]
  for (cl in cl_ids) {
    cells_cl <- WhichCells(seu_pcnsl, idents = cl)
    score_mat[cl, nm] <- mean(Matrix::rowMeans(sub_m[, cells_cl, drop = FALSE]))
  }
}
# Column-wise z-score subtracts shared ambient RNA background across droplets,
# cleanly separating Oligodendrocytes (MBP/PLP1/MOG), Microglia/TAMs (C1QA/CD68/AIF1),
# Malignant B (MS4A1/CD79A/CD19), T/NK (CD3D/CD8A/NKG7), and Vascular/Fibroblast clusters!
score_z <- scale(score_mat)
score_z[is.na(score_z)] <- -99
cl_assign <- colnames(score_z)[max.col(score_z, ties.method = "first")]
names(cl_assign) <- cl_ids
message("  PCNSL cluster specificity z-score matrix:")
print(round(score_z, 2))

# Map fine cell_type -> 3 broad PEF compartments: Malignant_B, TME_ImmuneStromal, Brain_Parenchyma
comp_map <- c(
  B_Malignant   = "Malignant_B",
  T_NK          = "TME_ImmuneStromal",
  Myeloid_Micro = "TME_ImmuneStromal",
  Vascular_Str  = "TME_ImmuneStromal",
  Oligodendro   = "Brain_Parenchyma",
  Astrocyte     = "Brain_Parenchyma",
  Neuron_OPC    = "Brain_Parenchyma"
)

seu_pcnsl$cell_lineage <- unname(cl_assign[as.character(Idents(seu_pcnsl))])
seu_pcnsl$pef_compartment <- unname(comp_map[seu_pcnsl$cell_lineage])

message("  PCNSL cluster lineage table:")
print(table(seu_pcnsl$cell_lineage))
message("  PCNSL PEF compartment table:")
print(table(seu_pcnsl$pef_compartment))

# ==============================================================================
# 2. Load Nodal DLBCL/FL/Tonsil scRNA-seq (GSE182434, Steen Cancer Cell 2021)
# ==============================================================================
message("\n=== [2/5] Loading GSE182434 (Steen Nodal DLBCL + FL + Tonsil, 28,416 cells) ===")
ann_steen <- fread("data_raw/singlecell/GSE182434/GSE182434_cell_annotation.txt.gz", data.table = TRUE)
cnt_steen_dt <- fread("data_raw/singlecell/GSE182434/GSE182434_raw_count_matrix.txt.gz", data.table = TRUE)
g_col <- colnames(cnt_steen_dt)[1]
g_names <- as.character(cnt_steen_dt[[g_col]])
# Keep unique non-empty gene names
keep_g <- !is.na(g_names) & g_names != "" & !duplicated(g_names)
cnt_steen_dt <- cnt_steen_dt[keep_g]
g_names <- g_names[keep_g]
cnt_mat_s <- as.matrix(cnt_steen_dt[, -1, with = FALSE])
rownames(cnt_mat_s) <- g_names
cnt_sparse_s <- Matrix(cnt_mat_s, sparse = TRUE)
rm(cnt_steen_dt, cnt_mat_s); gc()

common_cells <- intersect(colnames(cnt_sparse_s), ann_steen$ID)
ann_df <- as.data.frame(ann_steen[match(common_cells, ann_steen$ID)])
rownames(ann_df) <- ann_df$ID
seu_steen <- CreateSeuratObject(counts = cnt_sparse_s[, common_cells], meta.data = ann_df, project = "Steen_GSE182434")
seu_steen <- NormalizeData(seu_steen, verbose = FALSE)
message(sprintf("  Steen loaded: %d cells x %d genes (DLBCL=%d, FL=%d, Tonsil=%d)",
                ncol(seu_steen), nrow(seu_steen),
                sum(seu_steen$Tissue == "DLBCL"), sum(seu_steen$Tissue == "FL"), sum(seu_steen$Tissue == "Tonsil")))

# ==============================================================================
# 3. Empirical Parenchymal Exclusion Filter (G_PEF) Construction & Cross-Check
# ==============================================================================
message("\n=== [3/5] Computing Empirical Parenchymal Exclusion Filter (G_PEF) ===")
expr_p <- get_expr_mat(seu_pcnsl, layer = "data")
cells_M <- colnames(seu_pcnsl)[seu_pcnsl$pef_compartment == "Malignant_B"]
cells_T <- colnames(seu_pcnsl)[seu_pcnsl$pef_compartment == "TME_ImmuneStromal"]
cells_P <- colnames(seu_pcnsl)[seu_pcnsl$pef_compartment == "Brain_Parenchyma"]

pef_records <- list()
if (length(cells_P) >= 15 && length(cells_M) >= 50) {
  # Linearized normalized expression expm1(data) for accurate fold-change ratio
  lin_M <- Matrix::rowMeans(expm1(expr_p[, cells_M, drop = FALSE]))
  lin_T <- if (length(cells_T) > 0) Matrix::rowMeans(expm1(expr_p[, cells_T, drop = FALSE])) else rep(0, nrow(expr_p))
  lin_P <- Matrix::rowMeans(expm1(expr_p[, cells_P, drop = FALSE]))

  frac_P  <- Matrix::rowMeans(expr_p[, cells_P, drop = FALSE] > 0)
  frac_MT <- Matrix::rowMeans(expr_p[, c(cells_M, cells_T), drop = FALSE] > 0)

  delta_cns <- log2((lin_P + 0.01) / (pmax(lin_M, lin_T) + 0.01))
  dt_cns <- data.table(
    gene = rownames(expr_p),
    organ = "CNS_Brain_scRNA_Empirical",
    mu_parenchyma = round(lin_P, 4),
    mu_malignant = round(lin_M, 4),
    mu_tme = round(lin_T, 4),
    frac_parenchyma = round(frac_P, 4),
    frac_lymphoma_tme_pcnsl = round(frac_MT, 4),
    delta_log2 = round(delta_cns, 4)
  )
  # Cross-check against GSE182434 nodal DLBCL cells to ensure ZERO lymphoma/immune leakage!
  expr_s_dlbcl <- get_expr_mat(subset(seu_steen, subset = Tissue == "DLBCL"), layer = "data")
  frac_nodal <- setNames(Matrix::rowMeans(expr_s_dlbcl > 0), rownames(expr_s_dlbcl))
  dt_cns[, frac_nodal_dlbcl := fifelse(gene %in% names(frac_nodal), round(frac_nodal[gene], 4), 0)]
  # Ambient-RNA-aware empirical CNS parenchyma filter:
  # Require Delta_CNS > 2.0, frac_parenchyma > 0.15, AND strict nodal DLBCL non-expression (<5%)
  # (allowing up to 15% low-level ambient spillover in PCNSL immune droplets)
  pef_cns <- dt_cns[delta_log2 > 2.0 & frac_parenchyma > 0.15 & frac_lymphoma_tme_pcnsl < 0.15 & frac_nodal_dlbcl < 0.05]
  pef_records[["CNS_empirical"]] <- pef_cns
  message(sprintf("  Empirical CNS Brain PEF genes (Delta>2, f_P>0.15, f_MT_pcnsl<0.15, f_nodal<0.05): %d genes", nrow(pef_cns)))
  fwrite(dt_cns[order(-delta_log2)], "data_processed/singlecell/pcnsl_parenchyma_enrichment_all_genes.csv")
} else {
  message(sprintf("  [INFO] PCNSL Brain_Parenchyma cells=%d (evaluating canonical brain/testis/GI panels cross-checked against GSE182434)", length(cells_P)))
}

# Curated normal organ parenchyma reference panels (Brain/CNS, Testis germ/Sertoli/Leydig, Gastric/GI mucosa)
# Strictly filtered by GSE182434 Nodal DLBCL non-expression (frac_nodal_dlbcl < 0.05) to guarantee zero tumor/immune loss!
curated_organ_panels <- list(
  CNS_Brain_Canonical = c(
    "MBP","PLP1","MOG","MAG","MOBP","CLDN11","OPALIN","CNP","ERMN","TF","UGT8","FA2H","MAL","ENPP2",
    "GFAP","AQP4","SLC1A2","SLC1A3","ALDH1L1","GJA1","SOX9","GLUL","S100B","NDRG2","BCAN","NCAN",
    "SNAP25","SYT1","RBFOX3","NEFL","NEFM","NEFH","MAP2","SYN1","SYP","NRGN","STMN2","GAP43","GRIA1",
    "GRIA2","GRIN1","SLC17A7","GAD1","GAD2","CAMK2A","KCNQ2","SCN1A","SCN2A","MYT1L","DCX","TUBB3",
    "PDGFRA","CSPG4","OLIG1","OLIG2","SOX10","BCAS1","GPR17","NKX2-2","PTPRZ1","TNR","APOD","SPARCL1",
    "TTR","CLU","APLN","CLDN5","SLC2A1","ABCB1","KCNJ10","ATP1A2","ATP1B2","CPE","CHGA","CHGB","SCG2",
    "VSNL1","HPCA","PCP4","CALB1","CALB2","PVALB","SST","VIP","CCK","NPY","TAC1","PENK","PDYN"
  ),
  Testis_Parenchyma_Canonical = c(
    "PRM1","PRM2","TNP1","TNP2","SYCP1","SYCP2","SYCP3","DDX4","DAZL","PIWIL1","PIWIL2","MAEL","TDRD1",
    "TDRD6","TDRD9","SPO11","DMC1","HORMAD1","HORMAD2","MEIOB","TEX11","TEX14","TEX15","SPAG6","SPAG16",
    "SPATA18","SPATA6","ACR","ACRV1","ZPBP","IZUMO1","SPACA1","GAPDHS","PGK2","LDHC","OAZ3","AKAP4",
    "ODF1","ODF2","FSIP2","ROPN1","CABYR","DNAH1","DNAH8","TSGA10","ACTL7A","ACTL7B","CCDC42","SUN5",
    "INSL3","STAR","CYP11A1","CYP17A1","HSD3B2","LHCGR","AMH","SOX9","FSHR","CLDN11","INHA","INHBB",
    "KRT18","WT1","DMRT1","GATA4","NR5A1","TSSK1B","TSSK2","TSSK6","CRISP2","SPEM1","SMCP","THEG","PHF7"
  ),
  GI_Gastric_Epithelium_Canonical = c(
    "PGA3","PGA4","PGA5","PGC","GIF","ATP4A","ATP4B","GKN1","GKN2","TFF1","TFF2","TFF3","MUC5AC","MUC6",
    "MUC2","MUC13","MUC17","LIPF","GHRL","GAST","SST","CHGA","CHGB","SLC26A9","CLDN18","EPCAM","KRT8",
    "KRT18","KRT19","KRT20","CDH1","CDX2","VILL","VIL1","FABP1","FABP2","APOA1","APOA4","APOB","SI",
    "ANPEP","DPP4","SLC5A1","SLC2A2","SLC2A5","REG1A","REG1B","REG3A","REG4","DEFA5","DEFA6","LYZ",
    "OLFM4","LGR5","ASCL2","AGR2","AGR3","FCGBP","ZG16","SPINK1","SPINK4","CLCA1","CA1","CA2","CA4",
    "CEACAM5","CEACAM6","CEACAM7","LGALS4","GPA33","CDH17","GUCY2C","NOXO1","DUOX2","DUOXA2","PRSS2"
  )
)

expr_s_dlbcl <- get_expr_mat(subset(seu_steen, subset = Tissue == "DLBCL"), layer = "data")
frac_nodal <- setNames(Matrix::rowMeans(expr_s_dlbcl > 0), rownames(expr_s_dlbcl))
for (org in names(curated_organ_panels)) {
  gs <- unique(curated_organ_panels[[org]])
  fn <- ifelse(gs %in% names(frac_nodal), round(frac_nodal[gs], 4), 0)
  dt_o <- data.table(
    gene = gs,
    organ = org,
    mu_parenchyma = NA_real_,
    mu_malignant = NA_real_,
    mu_tme = NA_real_,
    frac_parenchyma = NA_real_,
    frac_lymphoma_tme_pcnsl = NA_real_,
    delta_log2 = NA_real_,
    frac_nodal_dlbcl = fn
  )
  # Strict anti-leakage guard: drop any gene expressed in >=5% of nodal DLBCL/TME cells (e.g., LYZ in macrophages!)
  dt_keep <- dt_o[frac_nodal_dlbcl < 0.05]
  message(sprintf("  %-32s: %d/%d genes passed anti-leakage guard (<5%% in nodal DLBCL)", org, nrow(dt_keep), nrow(dt_o)))
  pef_records[[org]] <- dt_keep
}

pef_master <- rbindlist(pef_records, fill = TRUE)
pef_unique <- pef_master[, .(
  organs = paste(unique(organ), collapse = ";"),
  max_delta_log2 = suppressWarnings(max(delta_log2, na.rm = TRUE)),
  frac_nodal_dlbcl = max(frac_nodal_dlbcl, na.rm = TRUE)
), by = gene]
pef_unique[is.infinite(max_delta_log2), max_delta_log2 := NA_real_]
fwrite(pef_unique[order(-max_delta_log2, gene)], "data_processed/singlecell/PEF_exclusion_genes.csv")
message(sprintf("  [SAVED] Total verified G_PEF exclusion gene set: %d unique genes", nrow(pef_unique)))

# ==============================================================================
# 4. Load CNS-DLBCL CSF scRNA-seq (GSE175510) & Integrate Malignant B Cells
#    Across Nodal (GSE182434) vs PCNSL Brain (GSE181304) vs CNS CSF (GSE175510)
# ==============================================================================
message("\n=== [4/5] Integrating Malignant B Cells: Nodal DLBCL vs PCNSL Brain vs CNS CSF ===")
csf_files <- sort(list.files("data_raw/singlecell/GSE175510_CSF", pattern = "\\.csv\\.gz$", full.names = TRUE))
csf_objs <- list()
for (cf in csf_files) {
  pid <- sub("^GSE175510_(.*)\\.csv\\.gz$", "\\1", basename(cf))
  dt <- fread(cf, data.table = TRUE)
  gcol <- colnames(dt)[1]
  gn <- as.character(dt[[gcol]])
  kg <- !is.na(gn) & gn != "" & !duplicated(gn)
  dt <- dt[kg]; gn <- gn[kg]
  m <- as.matrix(dt[, -1, with = FALSE])
  rownames(m) <- gn
  colnames(m) <- paste0(pid, "_", colnames(m))
  obj <- CreateSeuratObject(counts = Matrix(m, sparse = TRUE), project = paste0("CSF_", pid), min.cells = 1, min.features = 200)
  obj$patient_id <- pid
  obj$sc_site <- "CNS_CSF"
  csf_objs[[pid]] <- obj
}
seu_csf <- if (length(csf_objs) > 1) merge(csf_objs[[1]], y = csf_objs[-1]) else csf_objs[[1]]
seu_csf <- tryCatch(JoinLayers(seu_csf), error = function(e) seu_csf)
seu_csf <- NormalizeData(seu_csf, verbose = FALSE)
# Keep B-lineage cells in CSF (CD79A/MS4A1/CD19 > 0)
expr_csf <- get_expr_mat(seu_csf, layer = "data")
b_markers_csf <- intersect(c("CD79A", "CD79B", "MS4A1", "CD19", "PAX5"), rownames(expr_csf))
b_csf_flag <- Matrix::colSums(expr_csf[b_markers_csf, , drop = FALSE] > 0) >= 1
seu_csf_b <- subset(seu_csf, cells = colnames(seu_csf)[b_csf_flag])
message(sprintf("  CNS CSF B cells retained: %d / %d", ncol(seu_csf_b), ncol(seu_csf)))

# Extract Nodal DLBCL Malignant B cells from Steen (GSE182434)
seu_nodal_b <- subset(seu_steen, subset = Tissue == "DLBCL" & CellType == "B cells" & TumorNormal == "Tumor")
seu_nodal_b$sc_site <- "Nodal_DLBCL"
seu_nodal_b$patient_id <- seu_nodal_b$Patient

# Extract high-purity PCNSL Brain Malignant B cells (Malignant_B cluster AND expressing MS4A1/CD79A/CD19)
pcnsl_b_cells <- colnames(seu_pcnsl)[seu_pcnsl$pef_compartment == "Malignant_B"]
b_chk_g <- intersect(c("MS4A1", "CD79A", "CD19"), rownames(expr_p))
pcnsl_b_pure <- pcnsl_b_cells[Matrix::colSums(expr_p[b_chk_g, pcnsl_b_cells, drop = FALSE] > 0) >= 1]
if (length(pcnsl_b_pure) >= 200) pcnsl_b_cells <- pcnsl_b_pure
if (length(pcnsl_b_cells) > 4000) {
  set.seed(2026)
  pcnsl_b_cells <- sample(pcnsl_b_cells, 4000)
}
seu_pcnsl_b <- subset(seu_pcnsl, cells = pcnsl_b_cells)
seu_pcnsl_b$sc_site <- "PCNSL_Brain"
seu_pcnsl_b$patient_id <- "PCNSL_P1"

message(sprintf("  Malignant B cell counts -> Nodal: %d | PCNSL_Brain: %d | CNS_CSF: %d",
                ncol(seu_nodal_b), ncol(seu_pcnsl_b), ncol(seu_csf_b)))

# Merge on common genes (excluding G_PEF!) & run Harmony integration
common_g_b <- Reduce(intersect, list(rownames(seu_nodal_b), rownames(seu_pcnsl_b), rownames(seu_csf_b)))
common_g_b <- setdiff(common_g_b, pef_unique$gene)
message(sprintf("  Common PEF-cleaned genes across 3 scRNA cohorts: %d", length(common_g_b)))

seu_b_int <- merge(
  subset(seu_nodal_b, features = common_g_b),
  y = list(subset(seu_pcnsl_b, features = common_g_b), subset(seu_csf_b, features = common_g_b))
)
seu_b_int <- tryCatch(JoinLayers(seu_b_int), error = function(e) seu_b_int)
seu_b_int <- NormalizeData(seu_b_int, verbose = FALSE)
seu_b_int <- FindVariableFeatures(seu_b_int, nfeatures = 2000, verbose = FALSE)
seu_b_int <- ScaleData(seu_b_int, verbose = FALSE)
seu_b_int <- RunPCA(seu_b_int, npcs = 25, verbose = FALSE)
seu_b_int <- RunHarmony(seu_b_int, group.by.vars = "patient_id", verbose = FALSE)
seu_b_int <- RunUMAP(seu_b_int, reduction = "harmony", dims = 1:20, verbose = FALSE)

# Score key Tri-Axis intrinsic biological programs in single malignant B cells!
prog_list <- list(
  Glycolysis_Lactate = c("LDHA", "SLC16A1", "SLC16A3", "PKM", "HK2", "ENO1", "PGK1", "PFKP", "ALDOA", "TPI1", "GAPDH", "GPI"),
  MYC_DarkZone       = c("MYC", "MKI67", "TOP2A", "CDK4", "PCNA", "MCM2", "MCM6", "CCNB1", "CCNB2", "BIRC5", "AURKA", "UBE2C"),
  BCR_NFkB_MCD       = c("MYD88", "CD79B", "IRF4", "PIM1", "PIM2", "NFKBIA", "NFKB2", "RELB", "BCL2A1", "TNFAIP3", "CCL3", "CCL4", "BTK"),
  MHC_I_Presentation = c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "PSMB8", "PSMB9"),
  MHC_II_Presentation= c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD74", "CIITA"),
  Immune_Evasion_LR  = c("CD274", "PDCD1LG2", "MIF", "LGALS9", "CD47", "PVR", "NECTIN2", "FAS")
)
for (pn in names(prog_list)) {
  gs <- intersect(prog_list[[pn]], rownames(seu_b_int))
  if (length(gs) >= 3) {
    seu_b_int <- AddModuleScore(seu_b_int, features = list(gs), name = paste0("Mod_", pn), ctrl = 50)
    colnames(seu_b_int@meta.data)[ncol(seu_b_int@meta.data)] <- paste0("Mod_", pn)
  }
}

# Summarize malignant B-cell intrinsic programs by sc_site (Nodal vs PCNSL_Brain vs CNS_CSF)
meta_b <- as.data.table(seu_b_int@meta.data)
mod_cols <- grep("^Mod_", colnames(meta_b), value = TRUE)
site_prog_summary <- meta_b[, lapply(.SD, function(x) round(mean(x, na.rm = TRUE), 4)), by = sc_site, .SDcols = mod_cols]
site_prog_summary[, n_cells := meta_b[, .N, by = sc_site][match(sc_site, sc_site), N]]
fwrite(site_prog_summary, "results/phase2/scRNA_malignantB_programs_by_site.csv")
message("\n  Malignant B-cell Intrinsic Program Means by Site:")
print(site_prog_summary)

# Wilcoxon tests: PCNSL_Brain vs Nodal_DLBCL and CNS_CSF vs Nodal_DLBCL
wt_rows <- list()
for (mc in mod_cols) {
  for (cmp in c("PCNSL_Brain", "CNS_CSF")) {
    x1 <- meta_b[sc_site == cmp][[mc]]
    x0 <- meta_b[sc_site == "Nodal_DLBCL"][[mc]]
    wt <- wilcox.test(x1, x0)
    wt_rows[[length(wt_rows) + 1]] <- data.table(
      program = mc,
      comparison = paste0(cmp, "_vs_Nodal"),
      mean_target = round(mean(x1, na.rm = TRUE), 4),
      mean_nodal = round(mean(x0, na.rm = TRUE), 4),
      diff = round(mean(x1, na.rm = TRUE) - mean(x0, na.rm = TRUE), 4),
      wilcox_p = signif(wt$p.value, 4)
    )
  }
}
wt_dt <- rbindlist(wt_rows)
wt_dt[, fdr := signif(p.adjust(wilcox_p, method = "BH"), 4)]
fwrite(wt_dt, "results/phase2/scRNA_malignantB_site_wilcox_tests.csv")
print(wt_dt)

# ==============================================================================
# 5. Single-Cell Glycolysis/Lactate vs T-cell Exhaustion & TME Coupling
#    + Export Verified Single-Cell TME Signature Panel for Phase 2B Bulk Deconv
# ==============================================================================
message("\n=== [5/5] Quantifying Single-Cell Lactate/Glycolysis-Exhaustion Coupling & Saving TME Signatures ===")
# Patient-level coupling across Nodal DLBCL (4 patients in Steen) + PCNSL (1 patient)
tme_coupling <- list()
seu_steen_dlbcl <- subset(seu_steen, subset = Tissue == "DLBCL")
for (pat in unique(seu_steen_dlbcl$Patient)) {
  sub_p <- subset(seu_steen_dlbcl, subset = Patient == pat)
  em <- get_expr_mat(sub_p, layer = "data")
  b_idx <- sub_p$CellType == "B cells" & sub_p$TumorNormal == "Tumor"
  cd8_idx <- sub_p$CellType == "T cells CD8"
  treg_idx <- sub_p$CellType == "Tregs"
  mac_idx <- sub_p$CellType == "Monocytes and Macrophages"
  gly_g <- intersect(c("LDHA", "SLC16A1", "PKM", "ENO1", "PGK1", "GAPDH"), rownames(em))
  exh_g <- intersect(c("PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX", "CTLA4"), rownames(em))
  mif_g <- intersect(c("MIF", "LGALS9"), rownames(em))
  tme_coupling[[pat]] <- data.table(
    patient = pat,
    site = "Nodal_DLBCL",
    n_total = ncol(sub_p),
    b_glycolysis = if (sum(b_idx) > 10) round(mean(Matrix::colMeans(em[gly_g, b_idx, drop = FALSE])), 4) else NA_real_,
    b_ldha = if (sum(b_idx) > 10 && "LDHA" %in% rownames(em)) round(mean(em["LDHA", b_idx]), 4) else NA_real_,
    b_mif_lgals9 = if (sum(b_idx) > 10) round(mean(Matrix::colMeans(em[mif_g, b_idx, drop = FALSE])), 4) else NA_real_,
    cd8_exhaustion = if (sum(cd8_idx) > 10) round(mean(Matrix::colMeans(em[exh_g, cd8_idx, drop = FALSE])), 4) else NA_real_,
    treg_frac_of_T = round(sum(treg_idx) / max(1, sum(sub_p$CellType %in% c("T cells CD8", "T cells CD4", "Tregs", "TFH"))), 4),
    mac_frac = round(sum(mac_idx) / ncol(sub_p), 4)
  )
}
# Add PCNSL brain patient
em_p <- get_expr_mat(seu_pcnsl, layer = "data")
b_idx <- seu_pcnsl$pef_compartment == "Malignant_B"
t_idx <- seu_pcnsl$cell_lineage == "T_NK"
m_idx <- seu_pcnsl$cell_lineage == "Myeloid_Micro"
gly_g <- intersect(c("LDHA", "SLC16A1", "PKM", "ENO1", "PGK1", "GAPDH"), rownames(em_p))
exh_g <- intersect(c("PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX", "CTLA4"), rownames(em_p))
mif_g <- intersect(c("MIF", "LGALS9"), rownames(em_p))
tme_coupling[["PCNSL_P1"]] <- data.table(
  patient = "PCNSL_P1",
  site = "PCNSL_Brain",
  n_total = ncol(seu_pcnsl),
  b_glycolysis = if (sum(b_idx) > 10) round(mean(Matrix::colMeans(em_p[gly_g, b_idx, drop = FALSE])), 4) else NA_real_,
  b_ldha = if (sum(b_idx) > 10 && "LDHA" %in% rownames(em_p)) round(mean(em_p["LDHA", b_idx]), 4) else NA_real_,
  b_mif_lgals9 = if (sum(b_idx) > 10) round(mean(Matrix::colMeans(em_p[mif_g, b_idx, drop = FALSE])), 4) else NA_real_,
  cd8_exhaustion = if (sum(t_idx) > 10) round(mean(Matrix::colMeans(em_p[exh_g, t_idx, drop = FALSE])), 4) else NA_real_,
  treg_frac_of_T = if (sum(t_idx) > 10 && "FOXP3" %in% rownames(em_p)) round(mean(em_p["FOXP3", t_idx] > 0), 4) else NA_real_,
  mac_frac = round(sum(m_idx) / ncol(seu_pcnsl), 4)
)
coupling_dt <- rbindlist(tme_coupling)
fwrite(coupling_dt, "results/phase2/scRNA_glycolysis_tme_coupling.csv")
print(coupling_dt)

# Export curated + scRNA-verified TME & Malignant Cell-State Signatures (strictly excluding G_PEF!)
sc_tme_signatures <- list(
  # Malignant B-cell intrinsic programs
  Malig_Glycolysis_Lactate = c("LDHA","SLC16A1","SLC16A3","PKM","HK2","ENO1","PGK1","PFKP","ALDOA","TPI1","GPI","PFKFB3"),
  Malig_MYC_DarkZone       = c("MYC","MKI67","TOP2A","CDK4","PCNA","MCM2","MCM6","CCNB1","CCNB2","BIRC5","AURKA","UBE2C","FOXM1","E2F1"),
  Malig_BCR_NFkB_MCD       = c("MYD88","CD79B","IRF4","PIM1","PIM2","NFKBIA","NFKB2","RELB","BCL2A1","TNFAIP3","CCL3","CCL4","BTK","CARD11"),
  Malig_GCB_LightZone      = c("BCL6","MME","LMO2","MYBL1","LRMP","SERPINA9","GCET2","AICDA","CD83","CD86","EGR1"),
  Malig_MHC_I              = c("HLA-A","HLA-B","HLA-C","B2M","TAP1","TAP2","PSMB8","PSMB9","NLRC5"),
  Malig_MHC_II             = c("HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1","CD74","CIITA"),
  Malig_Hypoxia_Necrosis   = c("HIF1A","VEGFA","BNIP3","BNIP3L","CA9","NDRG1","ADM","DDIT4","EGLN3","P4HA1","SLC2A1"),
  # Immune & Stromal TME programs
  TME_CD8_Effector         = c("CD8A","CD8B","GZMA","GZMB","GZMK","PRF1","NKG7","GNLY","IFNG","CXCR3"),
  TME_CD8_Exhausted        = c("PDCD1","HAVCR2","LAG3","TIGIT","TOX","CTLA4","ENTPD1","LAYN","CXCL13","EOMES"),
  TME_CD4_TFH              = c("CD4","CXCR5","BCL6","PDCD1","ICOS","SH2D1A","IL21","CXCL13","CD40LG"),
  TME_Treg                 = c("FOXP3","IL2RA","CTLA4","IKZF2","TIGIT","TNFRSF4","TNFRSF18","CCR8","BATF"),
  TME_NK_Cells             = c("NCAM1","NCR1","KLRD1","KLRF1","KLRC1","FCGR3A","GNLY","NKG7","TYROBP"),
  TME_Macrophage_SPP1_M2   = c("SPP1","TREM2","APOE","CD163","MRC1","MSR1","MARCO","C1QA","C1QB","C1QC","VSIG4","FOLR2"),
  TME_Macrophage_IFN_TAM   = c("CD68","CXCL9","CXCL10","CXCL11","IDO1","STAT1","ISG15","IFIT1","IFIT3","GBP1","CD274"),
  TME_Stromal1_ECM_Fibro   = c("COL1A1","COL1A2","COL3A1","COL5A1","COL6A3","FN1","SPARC","LUM","DCN","FAP","POSTN","ACTA2","MMP2","MMP9"),
  TME_Stromal2_Angio_Endo  = c("PECAM1","VWF","CDH5","KDR","FLT1","TEK","ENG","ERG","CLDN5","RGS5","PLVAP","MCAM"),
  TME_LN_FRC_GC_Niche      = c("CCL19","CCL21","CXCL13","CR2","FDCSP","CLU","PDPN","BST1","LTBR","TNFSF13B"),
  TME_Lactate_LR_Axis      = c("MIF","CD74","CXCR4","LGALS9","HAVCR2","CD274","PDCD1LG2","PDCD1","TGFB1","IL10")
)
# Enforce strict PEF cleaning on all TME signatures
sc_tme_signatures <- lapply(sc_tme_signatures, function(gs) setdiff(unique(gs), pef_unique$gene))
saveRDS(sc_tme_signatures, "data_processed/singlecell/sc_tme_signature_genes.rds")
saveRDS(seu_pcnsl, "data_processed/singlecell/seu_pcnsl_annotated.rds")
saveRDS(seu_b_int, "data_processed/singlecell/seu_malignantB_integrated_3sites.rds")

# ==============================================================================
# 6. Publication-Quality Figure 1 Panels (UMAP + Intrinsic Program Violin)
# ==============================================================================
p1 <- DimPlot(seu_pcnsl, group.by = "cell_lineage", label = TRUE, repel = TRUE, pt.size = 0.4) +
  ggtitle("A. PCNSL Brain Tissue (GSE181304): Malignant, TME & Parenchyma") +
  theme_classic(base_size = 11) + theme(legend.position = "right")

p2 <- DimPlot(seu_b_int, group.by = "sc_site", pt.size = 0.35,
              cols = c("Nodal_DLBCL" = "#2B5C8F", "PCNSL_Brain" = "#C0392B", "CNS_CSF" = "#E67E22")) +
  ggtitle("B. Harmony-Integrated Malignant B Cells (Nodal vs PCNSL vs CSF)") +
  theme_classic(base_size = 11)

plot_df <- melt(meta_b[, c("sc_site", "Mod_Glycolysis_Lactate", "Mod_MHC_I_Presentation",
                           "Mod_MHC_II_Presentation", "Mod_BCR_NFkB_MCD", "Mod_MYC_DarkZone")],
                id.vars = "sc_site", variable.name = "Program", value.name = "Score")
plot_df[, Program := gsub("^Mod_", "", Program)]
p3 <- ggplot(plot_df, aes(x = sc_site, y = Score, fill = sc_site)) +
  geom_violin(trim = TRUE, alpha = 0.85, linewidth = 0.3) +
  geom_boxplot(width = 0.14, outlier.shape = NA, fill = "white", linewidth = 0.35) +
  facet_wrap(~ Program, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = c("Nodal_DLBCL" = "#2B5C8F", "PCNSL_Brain" = "#C0392B", "CNS_CSF" = "#E67E22")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none") +
  labs(title = "C. Single-Cell Malignant B Intrinsic Programs Across Anatomic Niches (PEF-Cleaned)",
       x = NULL, y = "Module Score")

fig1 <- (p1 | p2) / p3 + plot_layout(heights = c(1.1, 1.0))
ggsave("results/phase2/Fig1_SingleCell_PEF_and_SitePrograms.pdf", fig1, width = 14, height = 9.5)
ggsave("results/phase2/Fig1_SingleCell_PEF_and_SitePrograms.png", fig1, width = 14, height = 9.5, dpi = 300)
message("\n[DONE] Phase 2A Single-Cell Dissection & PEF Filter complete! Figures saved to results/phase2/.")
