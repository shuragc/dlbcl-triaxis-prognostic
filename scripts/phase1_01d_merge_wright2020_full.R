#!/usr/bin/env Rscript
# ==============================================================================
# Phase 1A-Full Merge: Wright et al. (Cancer Cell 2020, PMC8459709) Table S1
# Merges exact 7-class LymphGen (MCD/BN2/N1/ST2/A53/EZB-MYC+/EZB-MYC-/Composite/Other),
# Dbl.Hit Call, COO, IPI LDH, IPI Stage, IPI ENI, IPI Score, R-CHOP-like & OS
# across NCICCR-DLBCL, CTSP-DLBCL1, TCGA-DLBC, and GSE98588 (Harvard/Chapuy).
# ==============================================================================
suppressPackageStartupMessages({
  library(readxl)
  library(data.table)
})

xlsx_f <- "data_raw/labels/NIHMS1733130-supplement-Supple_table_S1.xlsx"
wdt <- as.data.table(read_excel(xlsx_f, sheet = 1, skip = 1))
setnames(wdt, gsub("[\r\n]+", " ", colnames(wdt)))
setnames(wdt, gsub("\\s+", " ", trimws(colnames(wdt))))

# Inspect Harvard IDs vs GSE98588
g98 <- fread("data_processed/clinical/GSE98588_clinical.csv")
harv <- wdt[Cohort == "Harvard"]
cat("Harvard Donor name examples:", paste(head(harv$`Donor name`, 8), collapse = ", "), "\n")
cat("GSE98588 sample_id examples:", paste(head(g98$sample_id, 8), collapse = ", "), "\n")
cat("GSE98588 patient_id examples:", paste(head(g98$patient_id, 8), collapse = ", "), "\n")

# Parse clean harmonized Wright columns
w_clean <- wdt[, .(
  donor_id = trimws(as.character(`Donor name`)),
  w_cohort = trimws(as.character(Cohort)),
  w_sex = fifelse(`Gender` %in% c("M", "F"), as.character(`Gender`), NA_character_),
  w_age = suppressWarnings(as.numeric(`Age at Diagnosis`)),
  w_ipi_ldh = suppressWarnings(as.integer(`IPI LDH`)),
  w_ipi_stage = suppressWarnings(as.integer(`IPI Stage`)),
  w_ipi_eni = suppressWarnings(as.integer(`IPI Extranodal Sites`)),
  w_ipi_score = suppressWarnings(as.numeric(`IPI Score`)),
  w_os_years = suppressWarnings(as.numeric(`Time to last Follow up (Years)`)),
  w_os_status = fifelse(tolower(trimws(as.character(`Status at last Follow up`))) == "dead", 1L,
                fifelse(tolower(trimws(as.character(`Status at last Follow up`))) == "alive", 0L, NA_integer_)),
  w_rchop = fifelse(tolower(trimws(as.character(`R-CHOp-like Chemo`))) == "yes", TRUE,
            fifelse(tolower(trimws(as.character(`R-CHOp-like Chemo`))) == "no", FALSE, NA)),
  w_coo = fifelse(`COO Class` %in% c("ABC", "GCB"), as.character(`COO Class`),
          fifelse(tolower(trimws(as.character(`COO Class`))) %in% c("unclass", "unclassified"), "Unclassified", NA_character_)),
  w_lg_raw = trimws(as.character(`LymphGen call`)),
  w_dblhit = toupper(trimws(as.character(`Dbl.Hit Call`)))
)]

# Build exact LymphGen 7-class label (splitting EZB by Dbl.Hit Call -> EZB-MYC+ vs EZB-MYC-!)
w_clean[, w_lg7 := fcase(
  is.na(w_lg_raw) | w_lg_raw == "", NA_character_,
  grepl("/", w_lg_raw), "Composite",
  toupper(w_lg_raw) %in% c("OTHER", "NEC"), "Other",
  w_lg_raw == "EZB" & w_dblhit == "POS", "EZB-MYC+",
  w_lg_raw == "EZB" & w_dblhit == "NEG", "EZB-MYC-",
  w_lg_raw == "EZB", "EZB",
  default = w_lg_raw
)]
# Also save primary single-class or composite tag for A53/MCD/etc. sensitivity
w_clean[, w_ldh_bin := fifelse(w_ipi_ldh == 1L, "raised", fifelse(w_ipi_ldh == 0L, "normal", NA_character_))]

# Save clean parsed Wright table for provenance
fwrite(w_clean, "data_raw/labels/Wright2020_TableS1_cleaned.csv")

# Also build normalized lookup key for Harvard/Chapuy matching (strip non-alnum & DLBCL prefix)
norm_id <- function(x) toupper(gsub("[^A-Z0-9]", "", as.character(x)))
norm_noprefix <- function(x) gsub("^DLBCL", "", norm_id(x))
w_clean[, key_norm := norm_id(donor_id)]
w_clean[, key_nopref := norm_noprefix(donor_id)]
harv_keys <- w_clean[w_cohort == "Harvard"]
# Check GSE98588 title / patient_id match against Harvard
g98_raw <- fread("data_audit/geo_GSE98588_metadata.csv")
cat("GSE98588 raw title examples:", paste(head(g98_raw$title, 8), collapse = ", "), "\n")
g98_raw[, key_title := norm_id(title)]
g98_raw[, key_nopref := norm_noprefix(title)]
ov_h1 <- sum(g98_raw$key_title %in% harv_keys$key_norm)
ov_h2 <- sum(g98_raw$key_nopref %in% harv_keys$key_nopref)
cat(sprintf("Harvard -> GSE98588 matches: via norm_id=%d, via noprefix=%d\n", ov_h1, ov_h2))

# Helper to merge Wright 2020 onto a harmonized clinical table
master <- fread("data_processed/clinical/master_bulk_clinical.csv", data.table = TRUE)
# Ensure columns exist with proper types
if (!("dbl_hit_call" %in% names(master))) master[, dbl_hit_call := NA_character_]
if (!("ipi_stage_high" %in% names(master))) master[, ipi_stage_high := NA_integer_]
if (!("ipi_eni_high" %in% names(master))) master[, ipi_eni_high := NA_integer_]

# 1. Exact ID join for NCICCR-DLBCL, CTSP-DLBCL1, TCGA-DLBC
w_dedup <- unique(w_clean, by = "donor_id")
idx <- match(master$sample_id, w_dedup$donor_id)
hit_exact <- which(!is.na(idx) & master$cohort %in% c("NCICCR-DLBCL", "CTSP-DLBCL1", "TCGA-DLBC"))
cat(sprintf("\nExact Wright 2020 joins across GDC cohorts: %d rows\n", length(hit_exact)))
print(table(master$cohort[hit_exact]))

if (length(hit_exact) > 0) {
  w_sub <- w_dedup[idx[hit_exact]]
  # Overwrite LymphGen with gold-standard Wright 2020 7-class (including A53, EZB-MYC+, EZB-MYC-, Composite)
  master[hit_exact, `:=`(
    lymphgen_raw   = fifelse(!is.na(w_sub$w_lg_raw), w_sub$w_lg_raw, lymphgen_raw),
    lymphgen_7     = fifelse(!is.na(w_sub$w_lg7), w_sub$w_lg7, lymphgen_7),
    dbl_hit_call   = fifelse(!is.na(w_sub$w_dblhit), w_sub$w_dblhit, dbl_hit_call),
    coo            = fifelse((is.na(coo) | coo == "") & !is.na(w_sub$w_coo), w_sub$w_coo, coo),
    sex            = fifelse((is.na(sex) | sex == "") & !is.na(w_sub$w_sex), fifelse(w_sub$w_sex == "M", "Male", "Female"), sex),
    age            = fifelse(is.na(age) & !is.na(w_sub$w_age), w_sub$w_age, age),
    ipi            = fifelse((is.na(ipi) | ipi == "") & !is.na(w_sub$w_ipi_score), as.character(w_sub$w_ipi_score), as.character(ipi)),
    ldh_binary     = fifelse((is.na(ldh_binary) | ldh_binary == "") & !is.na(w_sub$w_ldh_bin), w_sub$w_ldh_bin, ldh_binary),
    ipi_stage_high = fifelse(!is.na(w_sub$w_ipi_stage), w_sub$w_ipi_stage, ipi_stage_high),
    ipi_eni_high   = fifelse(!is.na(w_sub$w_ipi_eni), w_sub$w_ipi_eni, ipi_eni_high),
    stage          = fifelse((is.na(stage) | stage == "") & !is.na(w_sub$w_ipi_stage), fifelse(w_sub$w_ipi_stage == 1L, "III/IV", "I/II"), stage),
    eni_group      = fifelse((is.na(eni_group) | eni_group == "") & !is.na(w_sub$w_ipi_eni), fifelse(w_sub$w_ipi_eni == 1L, ">=2", "0-1"), eni_group),
    os_time_years  = fifelse(is.na(os_time_years) & !is.na(w_sub$w_os_years), w_sub$w_os_years, os_time_years),
    os_event       = fifelse(is.na(os_event) & !is.na(w_sub$w_os_status), w_sub$w_os_status, os_event),
    is_rchop_like  = fifelse(!is.na(w_sub$w_rchop), fifelse(w_sub$w_rchop, "True", "False"), as.character(is_rchop_like))
  )]
}

# 2. Match Harvard (Chapuy 2018) -> GSE98588 if matchable via title/patient_id
if (ov_h1 > 0 || ov_h2 > 0) {
  # Build lookup from GSE98588 GSM -> normalized Harvard donor key
  m98 <- merge(g98_raw[, .(sample_id = geo_accession, key_nopref)], harv_keys, by = "key_nopref", all = FALSE)
  m98 <- unique(m98, by = "sample_id")
  idx98 <- match(master$sample_id, m98$sample_id)
  hit98 <- which(!is.na(idx98) & master$cohort == "GSE98588")
  cat(sprintf("Harvard -> GSE98588 Wright 2020 joins: %d rows\n", length(hit98)))
  if (length(hit98) > 0) {
    w98 <- m98[idx98[hit98]]
    master[hit98, `:=`(
      lymphgen_raw   = fifelse(!is.na(w98$w_lg_raw), w98$w_lg_raw, lymphgen_raw),
      lymphgen_7     = fifelse(!is.na(w98$w_lg7), w98$w_lg7, lymphgen_7),
      dbl_hit_call   = fifelse(!is.na(w98$w_dblhit), w98$w_dblhit, dbl_hit_call),
      coo            = fifelse((is.na(coo) | coo == "") & !is.na(w98$w_coo), w98$w_coo, coo),
      ipi            = fifelse((is.na(ipi) | ipi == "") & !is.na(w98$w_ipi_score), as.character(w98$w_ipi_score), as.character(ipi)),
      ldh_binary     = fifelse((is.na(ldh_binary) | ldh_binary == "") & !is.na(w98$w_ldh_bin), w98$w_ldh_bin, ldh_binary),
      ipi_stage_high = fifelse(!is.na(w98$w_ipi_stage), w98$w_ipi_stage, ipi_stage_high),
      ipi_eni_high   = fifelse(!is.na(w98$w_ipi_eni), w98$w_ipi_eni, ipi_eni_high),
      stage          = fifelse((is.na(stage) | stage == "") & !is.na(w98$w_ipi_stage), fifelse(w98$w_ipi_stage == 1L, "III/IV", "I/II"), stage),
      eni_group      = fifelse((is.na(eni_group) | eni_group == "") & !is.na(w98$w_ipi_eni), fifelse(w98$w_ipi_eni == 1L, ">=2", "0-1"), eni_group),
      os_time_years  = fifelse(is.na(os_time_years) & !is.na(w98$w_os_years), w98$w_os_years, os_time_years),
      os_event       = fifelse(is.na(os_event) & !is.na(w98$w_os_status), w98$w_os_status, os_event),
      is_rchop_like  = fifelse(!is.na(w98$w_rchop), fifelse(w98$w_rchop, "True", "False"), as.character(is_rchop_like))
    )]
  }
}

# Save updated per-cohort clinical files and master_bulk_clinical.csv
fwrite(master, "data_processed/clinical/master_bulk_clinical.csv")
for (coh in c("NCICCR-DLBCL", "CTSP-DLBCL1", "TCGA-DLBC", "GSE98588")) {
  fwrite(master[cohort == coh], file.path("data_processed/clinical", paste0(coh, "_clinical.csv")))
}

# Also update data_processed/tme/master_clinical_tme_lymphomap.csv seamlessly!
tme_only <- fread("data_processed/tme/all_bulk_tme_and_lymphomap.csv")
full_dt <- merge(
  master[toupper(as.character(include_main_dlbcl)) == "TRUE"],
  tme_only,
  by = c("cohort", "sample_id"),
  all.x = FALSE
)
fwrite(full_dt, "data_processed/tme/master_clinical_tme_lymphomap.csv")

# Print rich summary across all cohorts!
cat("\n=== POST-MERGE PURE DLBCL (EXPRESSION-ALIGNED, N=4,083) SUMMARY ===\n")
sum_coh <- full_dt[, .(
  N = .N,
  RCHOP = sum(toupper(as.character(is_rchop_like)) == "TRUE", na.rm = TRUE),
  With_OS = sum(!is.na(os_time_years) & !is.na(os_event)),
  With_LG7 = sum(!is.na(lymphgen_7) & lymphgen_7 != ""),
  With_LDH = sum(ldh_binary %in% c("normal", "raised")),
  LDH_raised = sum(ldh_binary == "raised", na.rm = TRUE),
  LDH_normal = sum(ldh_binary == "normal", na.rm = TRUE)
), by = cohort][order(-N)]
print(sum_coh)

cat("\n=== LymphGen 7-Class Counts Across All Expression-Aligned Pure DLBCL ===\n")
print(full_dt[!is.na(lymphgen_7) & lymphgen_7 != "", .N, by = .(cohort, lymphgen_7)][order(cohort, -N)])
cat("\n=== Total LymphGen 7-Class Counts (Pooled Across Anchors) ===\n")
print(full_dt[!is.na(lymphgen_7) & lymphgen_7 != "", .N, by = lymphgen_7][order(-N)])
