suppressPackageStartupMessages(library(data.table))
# Check ALL clinical IPI component availability across R-CHOP cohorts (including Wright S1 ECOG for NCICCR & GSE98588!)
df <- fread("data_processed/prognostic/master_triaxis_prognostic_4083.csv")
df[, rchop := toupper(as.character(is_rchop_like)) == "TRUE"]
df[, surv_ok := !is.na(os_time_years) & os_time_years > 0 & !is.na(os_event)]

# Also check Wright S1 for IPI ECOG, IPI Age, IPI LDH, IPI Stage, IPI ENI!
w <- fread("data_raw/labels/Wright2020_TableS1_cleaned.csv")
cat("Wright S1 columns:", paste(colnames(w), collapse = ", "), "\n")
# Check original Wright S1 xlsx for IPI ECOG (did we save w_ipi_ecog? Let's check!)
library(readxl)
wx <- as.data.table(read_excel("data_raw/labels/NIHMS1733130-supplement-Supple_table_S1.xlsx", sheet = 1, skip = 1))
setnames(wx, gsub("\\s+", " ", trimws(gsub("[\r\n]+", " ", colnames(wx)))))
cat("Wright S1 exact cols:", paste(colnames(wx), collapse = " | "), "\n")
cat("Wright NCI IPI ECOG table:\n")
print(wx[Cohort == "NCI", .N, by = `IPI ECOG`])
cat("Wright Harvard IPI ECOG table:\n")
print(wx[Cohort == "Harvard", .N, by = `IPI ECOG`])

# Check GSE87371 raw metadata columns for ECOG / LDH / ENI!
g87 <- fread("data_audit/geo_GSE87371_metadata.csv", nrows = 5)
cat("\nGSE87371 raw cols:", paste(colnames(g87), collapse = " | "), "\n")
print(g87[1:3])
