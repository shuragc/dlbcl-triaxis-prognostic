suppressPackageStartupMessages({
  library(readxl)
  library(data.table)
})

xlsx_f <- "data_raw/labels/NIHMS1733130-supplement-Supple_table_S1.xlsx"
dt <- as.data.table(read_excel(xlsx_f, sheet = 1, skip = 1))
setnames(dt, gsub("[\r\n]+", " ", colnames(dt)))
setnames(dt, gsub("\\s+", " ", trimws(colnames(dt))))

cat("Cleaned colnames:\n")
print(colnames(dt))
cat("\nCohort breakdown:\n")
print(dt[, .N, by = Cohort])

nci <- dt[Cohort == "NCI"]
cat("\nNCI Donor name examples:\n")
print(head(nci$`Donor name`, 10))
cat("\nNCI LymphGen call:\n")
print(nci[, .N, by = `LymphGen call`][order(-N)])
cat("\nNCI Dbl.Hit Call vs LymphGen:\n")
print(nci[, .N, by = .(`LymphGen call`, `Dbl.Hit Call`)][order(-N)])
cat("\nNCI IPI LDH:\n")
print(nci[, .N, by = `IPI LDH`])
cat("\nNCI IPI Stage:\n")
print(nci[, .N, by = `IPI Stage`])
cat("\nNCI IPI Extranodal Sites:\n")
print(nci[, .N, by = `IPI Extranodal Sites`])
cat("\nNCI IPI Score:\n")
print(nci[, .N, by = `IPI Score`])
cat("\nNCI R-CHOp-like Chemo:\n")
print(nci[, .N, by = `R-CHOp-like Chemo`])
cat("\nNCI Status at last Follow up:\n")
print(nci[, .N, by = `Status at last Follow up`])
cat("\nNCI COO Class:\n")
print(nci[, .N, by = `COO Class`])

# Check overlap with our 481 NCICCR RNA-seq samples & other cohorts
clin <- fread("data_processed/clinical/master_bulk_clinical.csv")
nci_clin <- clin[cohort == "NCICCR-DLBCL"]
expr_nci <- readRDS("data_processed/expression_clean/NCICCR-DLBCL_log2expr.rds")
cat(sprintf("\nOverlap with NCICCR clinical (N=%d): %d\n", nrow(nci_clin), sum(nci_clin$sample_id %in% dt$`Donor name`)))
cat(sprintf("Overlap with NCICCR RNA-seq  (N=%d): %d\n", ncol(expr_nci), sum(colnames(expr_nci) %in% dt$`Donor name`)))

# Check if BCC/other cohorts overlap any other sample_id in master_bulk_clinical
for (coh in unique(clin$cohort)) {
  ov <- sum(clin[cohort == coh]$sample_id %in% dt$`Donor name`)
  if (ov > 0) cat(sprintf("  Cohort %-14s overlap with Wright S1: %d / %d\n", coh, ov, nrow(clin[cohort == coh])))
}
