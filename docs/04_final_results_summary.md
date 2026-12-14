# 三轴整合解耦 DLBCL 异质性：投稿前审定定稿总览（Phase 1–5 最终版）

> **课题架构**：100% 基于开源 Bulk 与单细胞多组学数据（**15 个跨平台 Bulk 队列 4,083 例纯 DLBCL + 3 个跨生态位单细胞队列 65,780 原始 / 64,467 质控后细胞 + 官方 2025 `LymphoMAP` 参考图谱 + `TCGA-DLBC` 47 MAF / 48 ASCAT CNV**），构建 **“遗传驱动轴（`LG7-RNA`）× 解剖生态位轴（`Site-TME` + $\mathcal{G}_{\mathrm{PEF}}$）× 代谢负荷酸化轴（`LDH-RNA`）”** 三轴整合框架与 **Hierarchical Ridge `TriAxisScore`** 预后模型，完成**零测试集偷看（Zero-Test-Peeking）跨平台锚定 + 零重拟合外部验证**及相对 **IPI / 精确 NCCN-IPI + COO + 4-类 `LGsig`-like 代理 + 嵌套交叉验证 Ridge DNA LymphGen 7-Class** 的严格公平对标。

---

## 一、全流程核心资产与出版级主图清单（8 张高清图全部逐张视觉核验通过）

| 论文图号（*Blood* / *Nat Commun*） | 主题内容 | 高清文件（PDF + 300 dpi PNG） | 核心支撑数据表 |
| :--- | :--- | :--- | :--- |
| **Figure 1** | PCNSL 脑组织单细胞分群（33,539 细胞，用于队列内 $\mathcal{G}_{\mathrm{PEF}}$ 构建）+ 跨生态位恶性 B 细胞程序 | [Fig1_SingleCell_PEF_and_SitePrograms.png](../results/phase2/Fig1_SingleCell_PEF_and_SitePrograms.png) | [PEF_exclusion_genes.csv](../data_processed/singlecell/PEF_exclusion_genes.csv)、[scRNA_malignantB_site_wilcox_tests.csv](../results/phase2/scRNA_malignantB_site_wilcox_tests.csv) |
| **Supplemental Figure S1** | 11 组朴素部位 DEG 正常实质污染率审计 + 4,083 例 `LymphoMAP` 跨部位/跨 LDH 格局 | [Fig2B_ParenchymaContamination_and_LymphoMAP.png](../results/phase2/Fig2B_ParenchymaContamination_and_LymphoMAP.png) | [biopsy_site_parenchyma_contamination_audit.csv](../results/phase2/biopsy_site_parenchyma_contamination_audit.csv)、[summary_tme_lymphomap_by_site.csv](../results/phase2/summary_tme_lymphomap_by_site.csv) |
| **Figure 2** | **Axis 1 (`LG7-RNA`)**：4 核心类跨平台与留出验证（Macro-AUROC 0.948）、3 正交轴（含 `GSE117556` MHG 0.982）、`TCGA-DLBC` FGA/*TP53* 基因组落地及结外 MCD 自洽 | [Fig2_Axis1_LG7_RNA_Validation.png](../results/phase3/Fig2_Axis1_LG7_RNA_Validation.png) | [axis1_lg7_4core_validation.csv](../results/phase3/axis1_lg7_4core_validation.csv)、[axis1_lg7_3orthogonal_validation.csv](../results/phase3/axis1_lg7_3orthogonal_validation.csv) |
| **Figure 3** | **Axis 2 (解剖部位双因素解耦)**：基因型 vs 部位偏方差分解（6 项 `FDR<0.05`）、Within-MCD 同源异地重塑（睾丸 → 55% TEX, 9% LN）、`TCGA-DLBC` 区域 LN $B=5,000$ 置换检验 | [Fig3_Axis2_Site_Disentanglement_and_RegionalLN.png](../results/phase3/Fig3_Axis2_Site_Disentanglement_and_RegionalLN.png) | [axis2_variance_partitioning_genotype_vs_site.csv](../results/phase3/axis2_variance_partitioning_genotype_vs_site.csv)、[axis2_within_mcd_plasticity.csv](../results/phase3/axis2_within_mcd_plasticity.csv) |
| **Figure 4** | **Axis 3 (`LDH-RNA`)**：去负荷/去基因型糖酵解-T 细胞荒漠化特征、`GSE10846` 剂量效应、4 队列零泄漏验证及 **1,061 例 2×2 不一致亚群 KM 曲线（含精确风险表）** | [Fig4_Axis3_LDH_RNA_and_2x2_Discordant.png](../results/phase3/Fig4_Axis3_LDH_RNA_and_2x2_Discordant.png) | [axis3_ldh_burden_adjusted_deg_meta.csv](../results/phase3/axis3_ldh_burden_adjusted_deg_meta.csv)、[axis3_2x2_discordant_biology_and_5yrOS.csv](../results/phase3/axis3_2x2_discordant_biology_and_5yrOS.csv) |
| **Figure 5** | 活检部位分类器漂移审计（无 $\mathcal{G}_{\mathrm{PEF}}$ 时 GI 翻转率 **24.3%**）+ 4,083 例 13 维正交矩阵 + **平台锚定去偏置部位热图** + LymphGen 7 `M_LDH` 分布 | [Fig5_BiopsyDrift_and_TriAxis_Coupling.png](../results/phase3/Fig5_BiopsyDrift_and_TriAxis_Coupling.png) | [axis2_biopsy_site_drift_audit.csv](../results/phase3/axis2_biopsy_site_drift_audit.csv)、[triaxis_site_domain_zscore_profile.csv](../results/phase3/triaxis_site_domain_zscore_profile.csv) |
| **Figure 6** | **Hierarchical Ridge `TriAxisScore`**：1,000 次 Bootstrap 效应森林图（无共线性反向）、6 队列零重拟合验证（含统一 0–100% KM 与风险表）及 PCNSL 独立对齐（93.3% 高危） | [Fig6_TriAxis_Cox_Model_and_6Cohort_Validation.png](../results/phase4/Fig6_TriAxis_Cox_Model_and_6Cohort_Validation.png) | [triaxis_cox_locked_coefficients.csv](../results/phase4/triaxis_cox_locked_coefficients.csv)、[triaxis_6cohort_validation_metrics.csv](../results/phase4/triaxis_6cohort_validation_metrics.csv) |
| **Figure 7** | **真零重拟合 M0–M4 增量对标**、3 年 DCA（14%–52%）与双模式校准曲线（Strict Zero-Refit 斜率 0.95 / CITL 斜率 1.13，Brier 0.139）、ENI 分层、探索性 GOYA 交互（含 BH-FDR）及 4,083 例靶向图谱 | [Fig7_Incremental_Benchmark_DCA_GOYA_Translation.png](../results/phase4/Fig7_Incremental_Benchmark_DCA_GOYA_Translation.png) | [benchmark_M0_to_M4_metrics.csv](../results/phase4/benchmark_M0_to_M4_metrics.csv)、[benchmark_M4_incremental_LRT_cNRI_IDI.csv](../results/phase4/benchmark_M4_incremental_LRT_cNRI_IDI.csv) |
| **Figure 8（*Blood* 附表图 S2）** | **严格外部零重叠（N=971, N=230, N=200）与嵌套交叉验证（N=555 Ridge DNA LymphGen 7 / N=481 aaIPI / N=396 smIPI）全景头对头擂台** | [Fig8_Comprehensive_Model_Comparison_IPI_COO_LymphGen.png](../results/phase4/Fig8_Comprehensive_Model_Comparison_IPI_COO_LymphGen.png) | [comprehensive_mainstream_model_comparison.csv](../results/phase4/comprehensive_mainstream_model_comparison.csv) |

---

## 二、最终锁定核心数据摘要（全部与最新脚本输出 100% 一致）

1. **数据质控与 $\mathcal{G}_{\mathrm{PEF}}$（202 基因）**：
   - 修复 `GSE98588` 生存时间误除 12 倍 Bug（与 Wright 2020 附表 $r = 1.00000$，中位随访校正为 **5.26 年**），修正 `GSE11392` 为 `Agilent_TwoColor`，固化 `GSE34771` 区间中点。
   - 多区室防泄漏 202 基因 $\mathcal{G}_{\mathrm{PEF}}$ 消除胃肠活检 **24.3%** `LG7-RNA` 误判翻转，同时 100% 保留 `SPP1`/`DCN`/`CLDN5` 等 18 项真实免疫/基质特征。
2. **Axis 1（`LG7-RNA`）**：
   - 留出外部 Macro-AUROC **0.948**（`MCD 0.998`, `EZB 0.997`, `BN2 0.904`, `ST2 0.895`）；外部 `GSE117556` `MHG` **0.982**；`TCGA-DLBC` ASCAT FGA $\rho = 0.444$ ($p = 0.0016$)、*TP53*/17p 缺失 **AUROC = 0.837**；无部位标签下自动还原睾丸 84.6% `MCD`、CNS 59.5% `MCD`。
3. **Axis 2（`Site-TME`）**：
   - 队列内多部位对照（$N = 224$）证实控制 7 维基因型后部位仍独立解释 6 项程序方差（`FDR < 0.05`）；同基因型 `Within-MCD` 下睾丸显著转向 **54.5% `TEX` / 9.1% `LN`**（$p = 0.016$），CNS 与睾丸一致丢失 `LN_FRC_GC_Niche`；纯部位适应轴 `E_IP_Adaptation` 区分未见 PCNSL vs 结内达 **AUROC = 0.927**。
4. **Axis 3（`LDH-RNA`）**：
   - 校正 `Stage + ENI + LG7` 后聚焦 `HK2`/`HK1`/`TKT`/`PLIN2` 糖酵解与 `IL7R`/`CD28`/`CD3G`/`CTLA4` T 细胞荒漠化；零泄漏验证跨 4 外部队列（`GSE10846 >3× ULN` **0.760**，`NCICCR` **0.718**，`GSE98588` **0.741**）。
   - 4 队列 1,061 例 R-CHOP（420 死亡）：连续 `M_LDH` 校正临床血清 LDH 后 **HR = 1.360 ($p = 7.57 \times 10^{-8}$)**，校正 LDH + IPI 后 **HR = 1.222 ($p = 0.00222$)**；临床高 LDH 组内（$n = 619$）**Bulk-Driven High**（5 年 OS **68.5%**, 46.4% `LN`）vs **Concordant High**（5 年 OS **53.3%**, **15.2% 差距**, **HR = 1.59, $p = 3.81 \times 10^{-4}$**）；正常 LDH 组内 **Occult Metabolic-High** vs **Concordant Low**（79.7% vs 81.3%, HR = 1.42, $p = 0.066$）。
5. **Hierarchical Ridge `TriAxisScore` 与零偷看跨平台锚定外部验证**：
   - **零测试集偷看锚定**：`DASL` → `GSE181063` 训练集 ($n=1,047$)；`RNA-seq` → `NCICCR` 训练集 ($n=481$)；`Affymetrix/Microarray` → 已剔除的 CHOP 单药臂 `GSE10846` ($n=181$)。
   - **Hierarchical Ridge Cox**（$\alpha = 0$，1,000 Bootstrap，训练 OOF C = **0.6344** vs DualAxis 0.6181）：完全消除 `E_ImmuneEscape_MHC` 方向反转并恢复保护性 `E_TME_LN_Protect`（HR = 0.962, 98.3% 一致性）；冻结三分位界值 `-0.532 / +0.439`。
   - **5/5 独立外部 R-CHOP 队列零重拟合全部显著（$N = 1,105$, 243 死亡）**：合并 OS **HR = 1.773 ($p = 6.26 \times 10^{-23}$), C-index = 0.651**, 5 年 OS **87.2% vs 58.6%** ($p = 4.86 \times 10^{-16}$)；合并 PFS（$N = 869$）**HR = 1.535 ($p = 8.53 \times 10^{-12}$)**；单队列 `GSE10846` C=**0.740**（5y AUC **0.813**）、`GSE23501` C=**0.724**、`GSE87371` C=**0.681**、`GSE98588` C=**0.676**（5y OS 82.9% vs 42.7%）、GOYA RNA-seq C=**0.624**（HR=1.930, $p=1.20 \times 10^{-7}$）；独立 PCNSL（`GSE34771`, $n=30$）**28/30 (93.3%) 高危**（$p = 2.4 \times 10^{-8}$），C = **0.597**。
6. **真零重拟合临床增量与公平擂台对比**：
   - 外部 4 R-CHOP IPI（$N = 971$, 真零重拟合）：`M0 (IPI)` **0.6780** → `M1 (+COO)` 0.6772 → `M2 (+LGsig-like Proxy)` 0.6728 → `M3 (+DualAxis)` 0.7078 → **`M4 (+TriAxis)` 0.7083**（$\Delta C = +0.0303$, 3y AUC **0.7443**, 3y Brier **0.1387**, IBS **0.1324**, $P_{\mathrm{LRT}} = 9.72 \times 10^{-12}$, 5y **cNRI = +0.573, IDI = +0.0636**），DCA 在 **14%–52%** 全程占优，3 年校准斜率（Strict Zero-Refit **0.95** / CITL **1.13** / Cox **1.23**）。
   - 外部 `GSE10846` 精确 NCCN-IPI (0–8, $n = 163$, 真零重拟合)：`M0` **0.7226** → **`M4` 0.7760**（1-df `M4a` **0.7777**, 5y AUC **0.8510**, $P_{\mathrm{LRT}} = 3.02 \times 10^{-5}$, cNRI = **+1.065**, IDI = **+0.0775**）。
   - 外部 `GSE10846+GSE98588` 全 IPI 家族（$N = 230$）：`NCCN-IPI + TriAxisScore` **C = 0.767**（5y AUC **0.804**）；严格嵌套 CV DNA LymphGen 7-Class（$N = 555$, Ridge 正则化）：`TriAxisScore`（**0.642**）显著优于 Ridge DNA LymphGen 7（**0.553**, $p_{\mathrm{boot}} = 3.08 \times 10^{-4}$），`NCCN-IPI + TriAxis` 达 **0.719** vs `NCCN-IPI + DNA LymphGen 7` **0.682**（$P_{\mathrm{LRT}} = 4.46 \times 10^{-5}$）。
7. **转化启示与透明边界**：
   - 4,083 例可靶向通路图谱：`TriAxis` 高危强富集 `BTK / BCR-NF-κB`（$\rho = +0.312, p = 6.2 \times 10^{-93}$）与 `HK2 / MCT1`（$\rho = +0.113$），显著缺失 `MHC-II`（$\rho = -0.315$）与 `Bispecific T-Engager Substrate`（$\rho = -0.264$）。
   - GOYA 治疗臂交互（`E_TME_TEX_Exhaust × GA101` OS 名义 $p_{\mathrm{int}} = 0.025$，OS 内 BH-FDR = 0.20，全 16 检验 BH-FDR = 0.40）已严格界定为**探索性假设生成信号**，不列入摘要与 Key Points。
