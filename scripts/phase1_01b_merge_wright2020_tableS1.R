#!/usr/bin/env Rscript
# ==============================================================================
# Phase 1A-supplement: Merge Wright et al. (Cancer Cell 2020, PMC8459709)
# Supplementary Table S1 (NIHMS1733130-supplement-Supple_table_S1.xlsx) into
# data_processed/clinical/NCICCR-DLBCL_clinical.csv & master_bulk_clinical.csv
#
# Place the downloaded .xlsx file anywhere in data_raw/labels/ (filename matching
# *S1*.xlsx or *Wright*.xlsx) and run:
#   "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" scripts/phase1_01b_merge_wright2020_tableS1.R
# ==============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(data.table)
})

cands <- list.files("data_raw/labels", pattern = "(S1|Wright|NIHMS1733130).*\\.xlsx$", ignore.case = TRUE, full.names = TRUE)
if (length(cands) == 0) {
  stop("No Wright 2020 Table S1 .xlsx file found in data_raw/labels/.\n",
       "Please download NIHMS1733130-supplement-Supple_table_S1.xlsx from https://pmc.ncbi.nlm.nih.gov/articles/PMC8459709/ ",
       "and save it into data_raw/labels/.")
}

xlsx_f <- cands[1]
message("Reading Wright 2020 Table S1: ", xlsx_f)
sheets <- excel_sheets(xlsx_f)
message("Sheets found: ", paste(sheets, collapse = ", "))

# Auto-locate sheet containing LymphGen subtype calls and NCI/DLBCL sample IDs
best_dt <- NULL
best_sheet <- NA_character_
for (sh in sheets) {
  dt <- as.data.table(read_excel(xlsx_f, sheet = sh))
  cols_l <- tolower(colnames(dt))
  if (any(grepl("lymphgen|subtype|prediction", cols_l)) && nrow(dt) >= 200) {
    best_dt <- dt
    best_sheet <- sh
    break
  }
}
if (is.null(best_dt)) {
  # Try skipping 1-2 header title rows
  for (sh in sheets) {
    for (sk in 1:3) {
      dt <- as.data.table(read_excel(xlsx_f, sheet = sh, skip = sk))
      cols_l <- tolower(colnames(dt))
      if (any(grepl("lymphgen|subtype|prediction", cols_l)) && nrow(dt) >= 200) {
        best_dt <- dt
        best_sheet <- paste0(sh, " (skip=", sk, ")")
        break
      }
    }
    if (!is.null(best_dt)) break
  }
}
if (is.null(best_dt)) stop("Could not auto-detect LymphGen predictions sheet in ", xlsx_f)

message(sprintf("Selected sheet: %s (%d rows x %d cols)", best_sheet, nrow(best_dt), ncol(best_dt)))
message("Columns: ", paste(head(colnames(best_dt), 25), collapse = ", "))
fwrite(best_dt, "data_raw/labels/Wright2020_TableS1_parsed.csv")

# Detect Sample ID column & LymphGen call column
cols <- colnames(best_dt)
id_col <- cols[grep("dbgap|sample|subject|case|name|id", tolower(cols))][1]
lg_col <- cols[grep("lymphgen.*call|subtype.*prediction|lymphgen", tolower(cols))][1]
if (is.na(id_col) || is.na(lg_col)) {
  stop("Inspect data_raw/labels/Wright2020_TableS1_parsed.csv and specify id_col/lg_col.")
}
message(sprintf("Joining on id_col='%s' -> lg_col='%s'", id_col, lg_col))

# Merge into NCICCR-DLBCL_clinical.csv
nci_f <- "data_processed/clinical/NCICCR-DLBCL_clinical.csv"
nci <- fread(nci_f, data.table = TRUE)

w_sub <- unique(best_dt[, .(
  join_id = trimws(as.character(get(id_col))),
  wright_lg = trimws(as.character(get(lg_col)))
)], by = "join_id")

nci[, join_id := trimws(as.character(sample_id))]
nci_m <- merge(nci, w_sub, by = "join_id", all.x = TRUE, sort = FALSE)
n_hit <- sum(!is.na(nci_m$wright_lg) & nci_m$wright_lg != "")
message(sprintf("Matched Wright 2020 7-class LymphGen to NCICCR-DLBCL: %d / %d", n_hit, nrow(nci_m)))

if (n_hit > 0) {
  nci_m[!is.na(wright_lg) & wright_lg != "", `:=`(
    lymphgen_raw = wright_lg,
    lymphgen_7 = fifelse(grepl("/", wright_lg), "Composite",
                 fifelse(toupper(wright_lg) %in% c("OTHER", "NEC"), "Other", wright_lg))
  )]
  nci_m[, c("join_id", "wright_lg") := NULL]
  fwrite(nci_m, nci_f)
  print(nci_m[, .N, by = lymphgen_7][order(-N)])

  # Update master_bulk_clinical.csv cleanly
  master_f <- "data_processed/clinical/master_bulk_clinical.csv"
  master <- fread(master_f, data.table = TRUE)
  master <- rbindlist(list(master[cohort != "NCICCR-DLBCL"], nci_m), use.names = TRUE, fill = TRUE)
  fwrite(master, master_f)
  message("[OK] Updated NCICCR-DLBCL_clinical.csv and master_bulk_clinical.csv with full Wright 2020 7-class labels!")
}
