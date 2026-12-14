#!/usr/bin/env Rscript
# ==============================================================================
# Phase 1E: Bulk Expression Standardization, Probe/Ensembl -> HGNC Gene Mapping,
# Normalization (edgeR TMM log2-CPM for RNA-seq; log2 verification for arrays),
# Clinical Alignment & Cross-Cohort QC Report
#
# Run:
#   "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" scripts/phase1_05_standardize_bulk_expression.R
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
})

dir.create("data_processed/expression_clean", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Helper 1: Clean HGNC gene symbol strings (take first non-empty symbol before ///)
# ------------------------------------------------------------------------------
clean_symbol <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x %in% c("", "---", "NA", "N/A", "NULL", "null")] <- NA_character_
  # Handle Affymetrix multi-mapping "GENE1 /// GENE2" or "GENE1 // ..."
  x <- sub("\\s*(///|//|;|,|\\|).*$", "", x)
  x <- trimws(x)
  x[x %in% c("", "---", "NA", "N/A")] <- NA_character_
  x
}

# ------------------------------------------------------------------------------
# Helper 2: Parse official GEO GPL annotation (.annot.gz or _family.soft.gz)
# Returns named vector: probe_id -> HGNC_symbol
# ------------------------------------------------------------------------------
load_gpl_map <- function(gpl_id) {
  annot_f <- file.path("data_raw/gpl_annot", paste0(gpl_id, ".annot.gz"))
  plat_f  <- file.path("data_raw/gpl_annot", paste0(gpl_id, "_platform.soft"))
  soft_f  <- file.path("data_raw/gpl_annot", paste0(gpl_id, "_family.soft.gz"))

  target_f <- if (file.exists(annot_f)) annot_f else if (file.exists(plat_f)) plat_f else if (file.exists(soft_f)) soft_f else NA_character_
  if (is.na(target_f)) {
    message(sprintf("  [WARN] Missing GPL annotation file for %s", gpl_id))
    return(NULL)
  }

  if (endsWith(target_f, ".gz")) {
    con <- gzfile(target_f, open = "rt")
    on.exit(close(con), add = TRUE)
    all_lines <- readLines(con, warn = FALSE)
  } else {
    all_lines <- readLines(target_f, warn = FALSE)
  }
  start_idx <- grep("^!platform_table_begin", all_lines)
  end_idx   <- grep("^!platform_table_end", all_lines)
  if (length(start_idx) == 0) {
    message(sprintf("  [WARN] No !platform_table_begin in %s", basename(target_f)))
    return(NULL)
  }
  s <- start_idx[1] + 1
  e <- if (length(end_idx) > 0 && end_idx[1] > s) end_idx[1] - 1 else length(all_lines)
  dt <- fread(text = paste(all_lines[s:e], collapse = "\n"), sep = "\t", quote = "", fill = TRUE, data.table = TRUE)

  cols <- colnames(dt)
  id_col <- cols[1]
  sym_candidates <- c("Gene symbol", "GENE_SYMBOL", "Symbol", "ILMN_Gene", "Gene_Symbol", "SYMBOL", "HGNC_Symbol", "ORF")
  sym_col <- intersect(sym_candidates, cols)[1]
  if (is.na(sym_col)) {
    # Fallback regex match
    m <- grep("symbol|ilmn_gene", cols, ignore.case = TRUE, value = TRUE)
    sym_col <- if (length(m) > 0) m[1] else NA_character_
  }
  if (is.na(sym_col)) {
    message(sprintf("  [WARN] Could not identify symbol column in %s (cols: %s)", gpl_id, paste(head(cols, 12), collapse = ", ")))
    return(NULL)
  }
  syms <- clean_symbol(dt[[sym_col]])
  pids <- trimws(as.character(dt[[id_col]]))
  keep <- !is.na(pids) & pids != "" & !is.na(syms)
  mp <- setNames(syms[keep], pids[keep])
  message(sprintf("  [GPL] %s loaded from %s (%s -> %s): %d mapped probes (%d unique symbols)",
                  gpl_id, basename(target_f), id_col, sym_col, length(mp), length(unique(mp))))
  mp
}

# ------------------------------------------------------------------------------
# Helper 3: Collapse duplicate gene symbols by highest mean expression across samples
# ------------------------------------------------------------------------------
collapse_to_symbol <- function(mat, symbols) {
  keep <- !is.na(symbols) & symbols != ""
  mat <- mat[keep, , drop = FALSE]
  symbols <- symbols[keep]
  # Remove rows with all NA
  all_na <- rowSums(!is.na(mat)) == 0
  if (any(all_na)) {
    mat <- mat[!all_na, , drop = FALSE]
    symbols <- symbols[!all_na]
  }
  row_means <- rowMeans(mat, na.rm = TRUE)
  ord <- order(symbols, -row_means)
  mat <- mat[ord, , drop = FALSE]
  symbols <- symbols[ord]
  first_idx <- !duplicated(symbols)
  mat_clean <- mat[first_idx, , drop = FALSE]
  rownames(mat_clean) <- symbols[first_idx]
  mat_clean
}

# ------------------------------------------------------------------------------
# Helper 4: Align with harmonized clinical table, filter Pure DLBCL, save RDS+TSV.GZ
# ------------------------------------------------------------------------------
finalize_and_save <- function(cohort, mat, modality) {
  clin_f <- file.path("data_processed/clinical", paste0(cohort, "_clinical.csv"))
  n_clin_matched <- NA_integer_
  if (file.exists(clin_f)) {
    clin <- fread(clin_f, data.table = TRUE)
    clin_pure <- clin[toupper(as.character(include_main_dlbcl)) == "TRUE"]
    common_ids <- intersect(colnames(mat), clin_pure$sample_id)
    if (length(common_ids) == 0 && "patient_id" %in% colnames(clin_pure)) {
      # Try patient_id mapping (e.g., GOYA counts columns vs GSM accessions)
      common_p <- intersect(colnames(mat), clin_pure$patient_id)
      if (length(common_p) > 0) {
        pid_to_sid <- setNames(clin_pure$sample_id, clin_pure$patient_id)
        mat <- mat[, common_p, drop = FALSE]
        colnames(mat) <- unname(pid_to_sid[common_p])
        common_ids <- colnames(mat)
      }
    } else if (length(common_ids) > 0) {
      mat <- mat[, common_ids, drop = FALSE]
    }
    n_clin_matched <- length(common_ids)
  }

  # Compute summary stats
  q <- quantile(as.numeric(mat), probs = c(0.01, 0.50, 0.99), na.rm = TRUE)
  na_pct <- round(100 * sum(is.na(mat)) / length(mat), 3)

  out_rds <- file.path("data_processed/expression_clean", paste0(cohort, "_log2expr.rds"))
  out_tsv <- file.path("data_processed/expression_clean", paste0(cohort, "_log2expr.tsv.gz"))
  saveRDS(mat, out_rds)
  dt_out <- cbind(data.table(gene_symbol = rownames(mat)), as.data.table(round(mat, 4)))
  fwrite(dt_out, out_tsv, sep = "\t", compress = "gzip")

  message(sprintf("  [SAVED] %-14s | genes=%5d | samples=%4d (clin=%s) | p01=%.2f med=%.2f p99=%.2f | NA=%.2f%%",
                  cohort, nrow(mat), ncol(mat), as.character(n_clin_matched), q[1], q[2], q[3], na_pct))

  data.table(
    cohort = cohort,
    modality = modality,
    n_genes = nrow(mat),
    n_samples = ncol(mat),
    n_clin_aligned = n_clin_matched,
    p01 = round(q[1], 3),
    median = round(q[2], 3),
    p99 = round(q[3], 3),
    na_pct = na_pct,
    output_rds = out_rds
  )
}

# ------------------------------------------------------------------------------
# Processor A: GDC STAR-Counts RNA-seq -> edgeR TMM log2-CPM
# ------------------------------------------------------------------------------
process_gdc_rnaseq <- function(project) {
  cnt_f <- file.path("data_processed/expression", paste0("gdc_", project, "_star_counts.tsv.gz"))
  if (!file.exists(cnt_f)) {
    message(sprintf("[SKIP-NOT-READY] %s (%s not found yet)", project, cnt_f))
    return(NULL)
  }
  message(sprintf("\n=== Standardizing GDC RNA-seq: %s ===", project))
  dt <- fread(cnt_f, data.table = TRUE)
  # Restrict to protein_coding + lncRNA or valid symbols (keep all valid HGNC symbols)
  syms <- clean_symbol(dt$gene_name)
  sample_cols <- setdiff(colnames(dt), c("gene_id", "gene_name", "gene_type"))
  raw_mat <- as.matrix(dt[, ..sample_cols])
  storage.mode(raw_mat) <- "numeric"
  # Collapse duplicate symbols at raw count level by max mean before TMM
  cnt_sym <- collapse_to_symbol(raw_mat, syms)
  # Filter ultra-low zero genes (keep genes with count >= 5 in at least 5% of samples)
  min_samp <- max(3, ceiling(0.05 * ncol(cnt_sym)))
  keep_g <- rowSums(cnt_sym >= 5, na.rm = TRUE) >= min_samp
  cnt_filt <- cnt_sym[keep_g, , drop = FALSE]
  dge <- DGEList(counts = cnt_filt)
  dge <- normLibSizes(dge, method = "TMM")
  log_cpm <- cpm(dge, log = TRUE, prior.count = 1)
  finalize_and_save(project, log_cpm, "GDC_RNAseq_log2CPM")
}

# ------------------------------------------------------------------------------
# Processor B: GSE125966 (GOYA RNA-seq raw counts -> edgeR TMM log2-CPM)
# ------------------------------------------------------------------------------
process_goya_rnaseq <- function() {
  cnt_f <- "data_raw/geo_bulk/GSE125966_GOYA_stranded_counts.csv.gz"
  if (!file.exists(cnt_f)) {
    message("[SKIP-NOT-READY] GSE125966 counts not downloaded yet")
    return(NULL)
  }
  message("\n=== Standardizing GEO RNA-seq: GSE125966 (GOYA) ===")
  dt <- fread(cnt_f, data.table = TRUE)
  id_col <- colnames(dt)[1]
  ids <- as.character(dt[[id_col]])
  sample_cols <- setdiff(colnames(dt), id_col)

  # Map GeneID:<entrez> -> HGNC Symbol using org.Hs.eg.db (or Ensembl if ENSG)
  if (mean(grepl("^GeneID:", ids)) > 0.5) {
    entrez <- sub("^GeneID:", "", ids)
    syms <- suppressMessages(AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = entrez,
      column = "SYMBOL",
      keytype = "ENTREZID",
      multiVals = "first"
    ))
    syms <- clean_symbol(unname(syms))
    message(sprintf("  [MAP] GSE125966 Entrez->HGNC mapped %d / %d rows", sum(!is.na(syms)), length(syms)))
  } else if (mean(grepl("^ENSG", ids)) > 0.5) {
    ens_strip <- sub("\\..*$", "", ids)
    syms <- suppressMessages(AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = ens_strip,
      column = "SYMBOL",
      keytype = "ENSEMBL",
      multiVals = "first"
    ))
    syms <- clean_symbol(unname(syms))
  } else {
    syms <- clean_symbol(ids)
  }

  raw_mat <- as.matrix(dt[, ..sample_cols])
  storage.mode(raw_mat) <- "numeric"
  # Extract bo21005\d+ token from column names to align 1-to-1 with GSE125966_clinical.csv patient_id
  tok <- regmatches(sample_cols, regexpr("bo21005[0-9]+", sample_cols))
  if (length(tok) == length(sample_cols)) {
    colnames(raw_mat) <- tok
  }

  cnt_sym <- collapse_to_symbol(raw_mat, syms)
  min_samp <- max(5, ceiling(0.05 * ncol(cnt_sym)))
  cnt_filt <- cnt_sym[rowSums(cnt_sym >= 5, na.rm = TRUE) >= min_samp, , drop = FALSE]
  dge <- DGEList(counts = cnt_filt)
  dge <- normLibSizes(dge, method = "TMM")
  log_cpm <- cpm(dge, log = TRUE, prior.count = 1)
  finalize_and_save("GSE125966", log_cpm, "GEO_RNAseq_log2CPM")
}

# ------------------------------------------------------------------------------
# Processor C: GEO Microarray series_matrix.txt.gz + GPL probe mapping
# ------------------------------------------------------------------------------
gpl_cache <- list()

process_geo_matrix <- function(cohort, fname, gpl_id, force_log2_ratio = FALSE) {
  f <- file.path("data_raw/geo_bulk", fname)
  if (!file.exists(f)) {
    message(sprintf("[SKIP-NOT-READY] %s (%s not downloaded yet)", cohort, fname))
    return(NULL)
  }
  message(sprintf("\n=== Standardizing GEO Microarray: %s (%s / %s) ===", cohort, fname, gpl_id))

  con <- gzfile(f, open = "rt")
  lines <- readLines(con, warn = FALSE)
  close(con)
  b <- grep("^!series_matrix_table_begin", lines)[1] + 1
  e <- grep("^!series_matrix_table_end", lines)[1] - 1
  if (is.na(b) || is.na(e) || e <= b) {
    message(sprintf("  [ERR] Empty expression table in %s", fname))
    return(NULL)
  }
  dt <- fread(text = paste(lines[b:e], collapse = "\n"), sep = "\t", data.table = TRUE)
  probe_ids <- gsub('"', "", trimws(as.character(dt[[1]])))
  sample_cols <- gsub('"', "", colnames(dt)[-1])
  mat <- as.matrix(dt[, -1, with = FALSE])
  storage.mode(mat) <- "numeric"
  colnames(mat) <- sample_cols

  # Map probe_ids -> HGNC symbol: handle Brainarray Ensembl CDF (ENSG..._at) natively via org.Hs.eg.db!
  if (mean(grepl("^ENSG[0-9]+", probe_ids)) > 0.5) {
    ens_ids <- sub("_at$", "", sub("\\..*$", "", probe_ids))
    syms <- suppressMessages(AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = ens_ids,
      column = "SYMBOL",
      keytype = "ENSEMBL",
      multiVals = "first"
    ))
    syms <- clean_symbol(unname(syms))
    message(sprintf("  [MAP] Brainarray Ensembl CDF (%s) -> HGNC mapped %d / %d probes", gpl_id, sum(!is.na(syms)), length(syms)))
  } else {
    if (is.null(gpl_cache[[gpl_id]])) {
      gpl_cache[[gpl_id]] <<- load_gpl_map(gpl_id)
    }
    gmap <- gpl_cache[[gpl_id]]
    if (is.null(gmap)) {
      message(sprintf("  [SKIP] Waiting for GPL map %s", gpl_id))
      return(NULL)
    }
    syms <- unname(gmap[probe_ids])
  }

  # Scale normalization: two-color linear ratios OR linear intensity -> log2
  p01 <- quantile(as.numeric(mat), 0.01, na.rm = TRUE)
  p50 <- quantile(as.numeric(mat), 0.50, na.rm = TRUE)
  p99 <- quantile(as.numeric(mat), 0.99, na.rm = TRUE)
  if (force_log2_ratio || (!is.na(p01) && p01 >= 0 && p50 > 0.5 && p50 < 2.0 && p99 > 20)) {
    mat <- log2(pmax(mat, 1e-4))
    message(sprintf("  [LOG2-RATIO] Positive linear ratio detected (p01=%.2f med=%.2f p99=%.1f); applied log2(pmax(x, 1e-4))", p01, p50, p99))
  } else if (!is.na(p99) && p99 > 100) {
    min_v <- min(mat, na.rm = TRUE)
    shift <- if (min_v <= 0) abs(min_v) + 1 else 0
    mat <- log2(mat + shift)
    message(sprintf("  [LOG2] Linear scale detected (p99=%.1f); applied log2(x + %.2f)", p99, shift))
  }

  mat_sym <- collapse_to_symbol(mat, syms)
  finalize_and_save(cohort, mat_sym, paste0("GEO_", gpl_id))
}

# ==============================================================================
# Main Execution
# ==============================================================================
qc_list <- list()

for (proj in c("TCGA-DLBC", "CTSP-DLBCL1", "NCICCR-DLBCL")) {
  res <- process_gdc_rnaseq(proj)
  if (!is.null(res)) qc_list[[proj]] <- res
}

res_goya <- process_goya_rnaseq()
if (!is.null(res_goya)) qc_list[["GSE125966"]] <- res_goya

geo_specs <- list(
  list("GSE181063", "GSE181063_series_matrix.txt.gz", "GPL14951"),
  list("GSE117556", "GSE117556_series_matrix.txt.gz", "GPL14951"),
  list("GSE10846",  "GSE10846_series_matrix.txt.gz",  "GPL570"),
  list("GSE87371",  "GSE87371_series_matrix.txt.gz",  "GPL570"),
  list("GSE98588",  "GSE98588_series_matrix.txt.gz",  "GPL23432"),
  list("GSE23501",  "GSE23501_series_matrix.txt.gz",  "GPL570"),
  list("GSE10524",  "GSE10524-GPL570_series_matrix.txt.gz", "GPL570"),
  list("GSE61578",  "GSE61578-GPL570_series_matrix.txt.gz", "GPL570"),
  list("GSE11392",  "GSE11392_series_matrix.txt.gz",  "GPL570"),
  list("GSE34771",  "GSE34771_series_matrix.txt.gz",  "GPL570"),
  list("GSE182362", "GSE182362-GPL17077_series_matrix.txt.gz", "GPL17077")
)

# Auto-check actual GPL for GSE11392 from its audited metadata
if (file.exists("data_audit/geo_GSE11392_metadata.csv")) {
  g113 <- unique(fread("data_audit/geo_GSE11392_metadata.csv")$platform_id)[1]
  if (!is.na(g113) && startsWith(g113, "GPL")) {
    for (i in seq_along(geo_specs)) {
      if (geo_specs[[i]][[1]] == "GSE11392") geo_specs[[i]][[3]] <- g113
    }
  }
}

for (sp in geo_specs) {
  res <- process_geo_matrix(sp[[1]], sp[[2]], sp[[3]])
  if (!is.null(res)) qc_list[[sp[[1]]]] <- res
}

if (length(qc_list) > 0) {
  qc_dt <- rbindlist(qc_list)
  fwrite(qc_dt, "data_processed/expression_clean/expression_qc_summary.csv")

  # Compute common gene intersection across all standardized cohorts
  gene_sets <- lapply(qc_dt$output_rds, function(p) rownames(readRDS(p)))
  common_genes <- Reduce(intersect, gene_sets)

  md <- c(
    "# Phase 1E Standardized Bulk Expression QC Summary",
    "",
    "| Cohort | Modality | HGNC Genes | Pure DLBCL Samples | Aligned to Clinical | p01 | Median | p99 | NA% |",
    "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |"
  )
  for (i in seq_len(nrow(qc_dt))) {
    r <- qc_dt[i]
    md <- c(md, sprintf("| **%s** | %s | %d | %d | %s | %.2f | %.2f | %.2f | %.2f%% |",
                        r$cohort, r$modality, r$n_genes, r$n_samples, as.character(r$n_clin_aligned),
                        r$p01, r$median, r$p99, r$na_pct))
  }
  md <- c(md, "", sprintf("- **Standardized cohorts ready**: %d", nrow(qc_dt)),
          sprintf("- **Common HGNC gene intersection across all ready cohorts**: **%d genes**", length(common_genes)))
  writeLines(md, "data_processed/expression_clean/expression_qc_report.md")
  cat("\n", paste(md, collapse = "\n"), "\n")
} else {
  message("[INFO] No expression matrices ready yet; re-run once downloads finish.")
}
