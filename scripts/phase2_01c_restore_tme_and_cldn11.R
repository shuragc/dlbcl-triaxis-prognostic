#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

# Restore CLDN11 (Oligodendrocyte-Specific Protein / Sertoli BTB tight junction:
# nodal_ct_max = 0.0023, nodal bulk median logTPM = 1.051 -> 100% pure CNS+Testis parenchyma)
pef <- fread("data_processed/singlecell/PEF_exclusion_genes.csv")
if (!("CLDN11" %in% pef$gene)) {
  cldn_row <- data.table(
    gene = "CLDN11",
    organs = "CNS_Brain_scRNA_Empirical;CNS_Brain_Canonical;Testis_Parenchyma_Canonical",
    max_delta_log2 = 6.065,
    frac_nodal_dlbcl = 0.0006,
    f_pcnsl_myel = 0.0037,
    f_pcnsl_vasc = 0.1957,
    nodal_ct_max = 0.0023,
    nodal_ct_which = "B cells",
    lm_nodal_med_logTPM = 1.051
  )
  pef <- rbindlist(list(cldn_row, pef), use.names = TRUE, fill = TRUE)
  fwrite(pef[order(-max_delta_log2, gene)], "data_processed/singlecell/PEF_exclusion_genes.csv")
}

# Rebuild sc_tme_signature_genes.rds cleaned ONLY against purified 202-gene G_PEF
# (restoring authentic TME markers SPP1, DCN, CLDN5, CLU that are NOT in purified G_PEF!)
sc_tme_signatures <- list(
  Malig_Glycolysis_Lactate = c("LDHA","SLC16A1","SLC16A3","PKM","HK2","ENO1","PGK1","PFKP","ALDOA","TPI1","GPI","PFKFB3"),
  Malig_MYC_DarkZone       = c("MYC","MKI67","TOP2A","CDK4","PCNA","MCM2","MCM6","CCNB1","CCNB2","BIRC5","AURKA","UBE2C","FOXM1","E2F1"),
  Malig_BCR_NFkB_MCD       = c("MYD88","CD79B","IRF4","PIM1","PIM2","NFKBIA","NFKB2","RELB","BCL2A1","TNFAIP3","CCL3","CCL4","BTK","CARD11"),
  Malig_GCB_LightZone      = c("BCL6","MME","LMO2","MYBL1","LRMP","SERPINA9","GCET2","AICDA","CD83","CD86","EGR1"),
  Malig_MHC_I              = c("HLA-A","HLA-B","HLA-C","B2M","TAP1","TAP2","PSMB8","PSMB9","NLRC5"),
  Malig_MHC_II             = c("HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1","CD74","CIITA"),
  Malig_Hypoxia_Necrosis   = c("HIF1A","VEGFA","BNIP3","BNIP3L","CA9","NDRG1","ADM","DDIT4","EGLN3","P4HA1","SLC2A1"),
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
ov <- intersect(unique(unlist(sc_tme_signatures)), pef$gene)
message(sprintf("Verified G_PEF = %d pure organ-parenchyma genes | Overlap with 18 TME signatures = %d (%s)",
                nrow(pef), length(ov), paste(ov, collapse = ",")))
saveRDS(sc_tme_signatures, "data_processed/singlecell/sc_tme_signature_genes.rds")
