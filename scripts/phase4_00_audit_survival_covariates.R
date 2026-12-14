suppressPackageStartupMessages(library(data.table))
df <- fread("data_processed/triaxis/master_triaxis_4083_dlbcl.csv")
df[, rchop := toupper(as.character(is_rchop_like)) == "TRUE"]
surv_cohs <- c("GSE181063", "NCICCR-DLBCL", "GSE125966", "GSE10846", "GSE87371", "GSE98588", "GSE23501", "GSE34771", "TCGA-DLBC")
cat("=== Survival & Clinical Covariate Completeness (R-CHOP vs All OS) ===\n")
res <- df[cohort %in% surv_cohs, .(
  N_total = .N,
  N_OS = sum(!is.na(os_time_years) & os_time_years > 0 & !is.na(os_event)),
  N_RCHOP_OS = sum(rchop & !is.na(os_time_years) & os_time_years > 0 & !is.na(os_event)),
  Events_RCHOP = sum(rchop & !is.na(os_time_years) & os_time_years > 0 & os_event == 1, na.rm = TRUE),
  N_PFS = sum(rchop & !is.na(pfs_time_years) & pfs_time_years > 0 & !is.na(pfs_event)),
  With_IPI = sum(rchop & !is.na(os_time_years) & os_time_years > 0 & !is.na(ipi) & ipi != ""),
  With_COO = sum(rchop & !is.na(os_time_years) & os_time_years > 0 & !is.na(coo) & coo != ""),
  With_Age = sum(rchop & !is.na(os_time_years) & os_time_years > 0 & !is.na(age)),
  With_Stage = sum(rchop & !is.na(os_time_years) & os_time_years > 0 & !is.na(stage) & stage != ""),
  With_LDH = sum(rchop & !is.na(os_time_years) & os_time_years > 0 & ldh_binary %in% c("normal", "raised")),
  With_ENI = sum(rchop & !is.na(os_time_years) & os_time_years > 0 & (!is.na(eni_group) & eni_group != ""))
), by = cohort]
print(res)

# Check GSE10846 raw metadata columns for ECOG to reconstruct exact IPI & NCCN-IPI!
g108_raw <- fread("data_audit/geo_GSE10846_metadata.csv")
cat("\nGSE10846 raw metadata columns:\n")
print(colnames(g108_raw))
# Check GSE181063 raw metadata columns for ECOG / NCCN-IPI!
g181_raw <- fread("data_audit/geo_GSE181063_metadata.csv", nrows = 5)
cat("\nGSE181063 raw metadata columns:\n")
print(colnames(g181_raw))
# Check GSE125966 treatment_raw & ipi values!
cat("\nGSE125966 treatment_raw x ipi:\n")
print(df[cohort == "GSE125966", .N, by = .(treatment_raw, ipi)])
