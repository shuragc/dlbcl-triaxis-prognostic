# Phase 1 开源数据拉取、清洗与标准化操作手册（Tri-Axis Framework）

> **当前状态**：Phase 1 全套自动化脚本已构建就绪；**全部 15 个 Bulk 队列临床表已清洗并对齐完成**（共计 **4,391 条记录 / 4,102 例纯 DLBCL**）；三大后台下载任务（GDC RNA-seq、GEO Bulk + GPL、单细胞参考图谱）已分离域名并行运行，均支持断点续传（HTTP Range Resume）。

---

## 一、Phase 1 产出目录结构

```text
2026-25 DLBCL lymphgen and site prognostic/
├── data_audit/                         # 原始 API/GEO 表头审计结果 (28 份 CSV + audit_summary.json)
├── data_raw/
│   ├── labels/                         # 外部开源标签表 (Roider2024 Schmitz/Chapuy/CITE-seq, HMRN genomic_data.csv)
│   ├── gdc/                            # GDC 原始 STAR-Counts 压缩包与 TCGA-DLBC 开源 MAF/CNV
│   ├── geo_bulk/                       # 12 个开源 GEO Bulk 表达矩阵与 GSE61578 CNV
│   ├── gpl_annot/                      # NCBI GEO 官方 GPL 探针-基因注释表 (GPL570, GPL14951, GPL17077 等)
│   └── singlecell/                     # 开源单细胞参考图谱 (Roider2020 heiDATA, LymphoMapR, Liu2023 Zenodo, GSE175510 CSF)
├── data_processed/
│   ├── clinical/                       # [已完成] 15 个队列统一格式临床表 + master_bulk_clinical.csv + QC 报告
│   ├── expression/                     # GDC 组装后的 Ensembl/HGNC counts & TPM 矩阵 (.tsv.gz)
│   └── expression_clean/               # 最终统一 HGNC 符号、log2 标准化、临床对齐矩阵 (.rds + .tsv.gz + QC 报告)
├── docs/                               # 审计报告、三轴研究方案与本运行手册
└── scripts/                            # 全套可复现 Phase 1 脚本 (phase1_00 ~ phase1_06 + status_check)
```

---

## 二、已完成的核心产出：15 队列统一临床主表（`master_bulk_clinical.csv`）

详见 [harmonization_qc_report.md](../data_processed/clinical/harmonization_qc_report.md)：
- **纯 DLBCL 有效总样本**：**4,102 例**（已自动剔除 `GSE181063` 中 263 例非 DLBCL 病种与 `GSE87371` 中 20 例 PMBL）；
- **一线 R-CHOP 样同质队列**：**2,965 例**（其中 **2,043 例含完整 OS**，另含 `GSE34771` 30 例独立 PCNSL OS；已修复 `GSE87371` 反向删失编码、`GSE181063` `'CHOP-R'` 筛选排除 100 例姑息病例、`GSE10846` 剔除 181 例 CHOP）；
- **Axis 1 (LymphGen/Chapuy 标签)**：当前已有 **854 例**（含 `GSE181063` 529 + `NCICCR` Schmitz 240 + `GSE98588` Chapuy 85；待补入 Wright 2020 Table S1 后可扩至 **~1,100+ 例全 7 类含完整 A53**）；
- **Axis 2 (解剖部位与区域 LN)**：`Nodal` 533 (+ `Nodal_ENI0` 413)、`IP_CNS` 79、`IP_Testis` 26、`GI_Mucosa` 37、`Other_Extranodal` 26；`TCGA-DLBC` 区域 LN 分层共 **25 例**（头颈 12 / 腋窝 4 / 腹股沟 4 / 腹腔 3 / 胸腔纵隔 2）；
- **Axis 3 (基线血清 LDH)**：**1,149 例纯 DLBCL**（`raised`: 703, `normal`: 446；含 `GSE10846` 351 例连续 `LDH ratio` 及 NCCN-IPI 三阶梯分层）。

---

## 三、两项需浏览器手动点选保存的开源补充文件（无任何反爬绕过）

由于以下两个开源门户在脚本直连时分别触发浏览器端下载等待页或 API 短暂 502，请你在浏览器中点击保存至指定路径，随后运行一行命令即可自动合入：

1. **Wright 2020 (*Cancer Cell*) 完整 7 类 LymphGen 附表（补齐 `NCICCR-DLBCL` 全部 481 例的 A53 / ST2 / EZB-MYC+ 标签）**：
   - 打开 [PMC8459709](https://pmc.ncbi.nlm.nih.gov/articles/PMC8459709/) $\rightarrow$ 页面底部 `Supplementary Data` $\rightarrow$ 下载 `NIHMS1733130-supplement-Supple_table_S1.xlsx`；
   - 保存到：`data_raw/labels/NIHMS1733130-supplement-Supple_table_S1.xlsx`；
   - 运行合并命令：
     ```powershell
     & "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" scripts/phase1_01b_merge_wright2020_tableS1.R
     ```
2. **LymphoMAP 232 例 LBCL 单核参考图谱（Li *Cancer Cell* 2025，用于 Phase 2 单细胞去实质污染与 TME 去卷积）**：
   - 打开 [CZ CELLxGENE Discover](https://cellxgene.cziscience.com/)，搜索 `"Single cell atlas of large B-cell lymphoma"`，点击下载 `.h5ad`（或 `.rds`）；
   - 保存到：`data_raw/singlecell/LymphoMAP/`。

---

## 四、一键监控与全量标准化命令

```powershell
# 1. 查看所有下载与清洗实时进度仪表盘
& "$HOME\.local\bin\uv.exe" run python scripts/phase1_status_check.py

# 2. 若任何下载中断，可随时无损断点续传（已下完文件自动跳过）
& "$HOME\.local\bin\uv.exe" run python scripts/phase1_02_download_gdc_bulk.py
& "$HOME\.local\bin\uv.exe" run python scripts/phase1_03_download_geo_bulk.py --tier all --workers 2
& "$HOME\.local\bin\uv.exe" run python scripts/phase1_06_download_singlecell.py --tier 1

# 3. 当任意队列下载完成后，运行 R 标准化与跨队列 QC 汇总管线
& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" scripts/phase1_05_standardize_bulk_expression.R
```
