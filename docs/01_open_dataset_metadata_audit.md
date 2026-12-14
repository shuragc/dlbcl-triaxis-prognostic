# 开源 DLBCL Bulk 与单细胞数据集临床及解剖部位元数据实测核查报告

> **核查方式**：通过零依赖 Python 实测脚本 [audit_open_dlbcl_metadata.py](../scripts/audit_open_dlbcl_metadata.py) 与 [deep_inspect_audit.py](../scripts/deep_inspect_audit.py)，实时拉取 NCI GDC Open API、NCBI GEO Series Matrix 表头、Zenodo API、heiDATA Dataverse API、Staudt Lab 门户与 GitHub 开源仓库，所有原始元数据表均已保存于 `data_audit/` 目录。
> **核查日期**：2026-12-09

---

## 一、实测核心发现速览（直接影响课题设计）

1. **重大利好 #1：`GSE181063` (HMRN, $N=1,310$) 开源表头直接自带 LymphGen 分型列与生存、结外计数！**
   - 直接包含 `lymphgen_class_pmid_32187361` 与 `lymphgen_class_myc_pmid_32187361`（共 583 例有标签：`EZB`=125, `EZB-MYC`=7, `ST2`=60, `BN2`=51, `MCD`=36, `N1`=16, 复合型=7, `NEC`=281），以及 `num_extranodal`（0: 500, 1: 277, $\ge 2$: 234）、`marrow`、`ipi_score`、`Stage`、`firstline_regimen`、`os_status`、`os_followup_y`。
   - **【实测质控避坑】**：`GSE181063` 混有 160+ 例非 DLBCL（Burkitt 83、Hodgkin 40、PMBCL 45、THRLBCL 31、Plasmablastic 26、Plasmacytoma 15 等），必须按 `case_diagnostic_subtype_icdo3` 过滤出纯 DLBCL-NOS（$n=1,042$）与原发 CNS-DLBCL（$n=5$）；且因其使用 293 基因 Panel 无臂级 CNV，**不含 A53 亚型**，A53 转录轴必须依托 `NCICCR-DLBCL` + `Chapuy/GSE98588 (C2)` + `TCGA-DLBC` 锚定。
2. **重大利好 #2：结内 vs 免疫豁免部位（CNS / 睾丸）在 Bulk 与单细胞层面均具备高质量开源同平台队列！**
   - **Bulk 开源核心**：`GSE10524`（GPL570 同平台 RNA+DNA：睾丸 16 vs 脑 9 vs 结内 15）、`GSE61578`（GPL570 表达：脑 15 vs 睾丸 6 vs 结内 5；配对 GPL6801 SNP6.0 CNV $N=221$）、`GSE11392`（脑 13 vs 结内 11 vs 多器官结外 19）、`GSE34771`（PCNSL $N=34$，**含完整生存与 KPS**）。
   - **单细胞开源核心**：PCNSL 脑组织 **Zenodo `10.5281/zenodo.10656046`**（实测 14 个开源 `.rds`，含整合单细胞、B 细胞、inferCNV、CellChat 与 GeoMx 空间去卷积！）+ `GSE181304`（PCNSL 脑组织 1 例）+ `GSE175510`（CNS 脑脊液 2,511 单细胞）；结内对照 **`GSE252455` + `GSE252608`**（Roider *Nat Cell Biol* 2024，含 28 例 DLBCL + 13 例 rLN 的 CITE-seq/scRNA/TCR，配对开源 GitHub）+ **heiDATA `VRJUNV`**（Roider 2020，3 例 DLBCL + 4 例 FL + rLN，全部 `restricted=False`）+ **`GSE182434`**（Steen 2021）+ **CZ CELLxGENE `LymphoMAP`**（232 例 LBCL 单核多组学，浏览器开放下载；注：核查时 API 节点短暂 502）。
3. **重大现实预警（关于“各个部位的淋巴结分层”）：**
   - 经全量实测，**绝大部分开源 Bulk 队列**（`NCICCR-DLBCL` 489 例全硬编码为 `Lymph node, NOS`、`CTSP-DLBCL1` 45 例全为 `Not Reported/NOS`、`GSE10846` 420 例全标 `lymph node`、`GSE53786`/`GSE23501`/`GSE11392`/`GSE10524`/`GSE252455` 均仅标 `lymph node`）**缺失细粒度的区域淋巴结定位**！
   - **唯一在开源临床表中直接给出细粒度区域淋巴结分层的队列是 `TCGA-DLBC`**（24 例结内带区域标注：头颈部 LN=12、腹股沟/下肢 LN=4、腋窝/上肢 LN=4、腹腔内 LN=3、胸腔/纵隔 LN=2）。
   - **对策**：在 100% 开源约束下，区域淋巴结分层（浅表头颈/腋窝/腹股沟 LN vs 深部胸腹腔 LN）样本量受限，**应在方案中精准定位为“探索性敏感性分析模块”**（验证结内不同解剖区是否存在基线微环境梯度，以及合并结内作为主对照组的稳健性），并后续下载检查 CZ CELLxGENE `LymphoMAP` 232 例 `.h5ad` 内部元数据是否包含更细的淋巴结活检区域标注。
4. **实测隐藏避坑点（节省大量返工时间）**：
   - `GSE87371` (LYSA, $N=223$) 的 `cens_os` / `cens_pfs` 是 **反向编码**（`0 = 死亡/进展事件`，`1 = 删失`），且含 20 例 PMBL 需剔除！
   - `GSE10846` ($N=420$) 的生存、R-CHOP/CHOP 分组与 `Number of extranodal sites` 嵌套在 `Clinical info_6` 至 `Clinical info_13` 字符列中，且包含 181 例未用利妥昔单抗的 CHOP 病例（预后建模必须仅保留 233 例 R-CHOP 亚组）。
   - `GSE182362` 中仅 `GPL17077`（$n=16$）为原发胃 DLBCL 治疗前活检表达谱，`GPL18086`（$n=17$）为 miRNA 芯片，`GPL14550`/`GPL21185`（及 `GSE182357`）为 U2932/BJAB 细胞系，解析时必须剥离。
   - **`GSE181063` 治疗方案编码陷阱**：一线 R-CHOP 在该队列中编码为 **`CHOP-R`**（纯 DLBCL 中 $n=732$），且混有 **100 例仅支持/姑息治疗（`Supportive/palliativeonly`）**、41 例 `CVP-R`、30 例单纯放疗等非标准方案，生存建模必须严格筛选 `firstline_regimen == "CHOP-R"`！
   - **LLMPP 样本高度重叠陷阱**：经病人 ID 比对，`GSE10846 ∩ GSE11318 = 165/203 (81.3%)`，`GSE10846 ∩ GSE53786 = 114/119 (95.8%)`，**严禁将 `GSE11318` 或 `GSE53786` 作为 `GSE10846` 的独立外部验证集**！

---

## 一之续、血清 LDH 临床字段与关联特征实测核查（新增第 3 维度）

通过脚本 [audit_ldh_crosstab.py](../scripts/audit_ldh_crosstab.py) 对全部 28 份本地元数据 CSV 检索，**两大独立大样本开源队列**包含高质量基线血清 LDH 数据（分别提供大样本二分类 `raised/normal` 与 NCCN-IPI 级连续 `LDH ratio`）：

| 开源队列 | LDH 字段与类型 | 有效例数（过滤后） | 分布与剂量-生存梯度（实测） | 核心建模角色 |
| :--- | :--- | :---: | :--- | :--- |
| **`GSE181063`** (HMRN) | `ldh`（二分类：`raised` vs `normal`，相对实验室 ULN） | 纯 DLBCL 有效 **$n=798$**（`raised` 525 [65.8%] / `normal` 273 [34.2%]）；<br>其中 `CHOP-R` 有效 **$n=592$**（312 例同时含 LymphGen + LDH） | `CHOP-R` 组死亡率：<br>• Normal LDH ($n=215$): **35.3%**<br>• Raised LDH ($n=377$): **49.9%** | **高 vs 正常 LDH 转录特征主发现集**（唯一同时具备大样本 LDH + LymphGen + Stage + ENI + OS） |
| **`GSE10846`** (LLMPP) | `Clinical info_12`（连续 **`LDH ratio`** = 血清 LDH / ULN） | 全队列有效 **$n=351/420$**（中位 1.01，$>1\times$: 50.7%，$>3\times$: 9.1%）；<br>R-CHOP 有效 **$n=192/233$** | R-CHOP 组 NCCN-IPI 三阶梯死亡率：<br>• $\le 1\times$ ULN ($n=99$): **14.1%**<br>• $1\text{–}3\times$ ULN ($n=75$): **34.7%**<br>• $>3\times$ ULN ($n=18$): **55.6%** | **连续剂量-效应校准与独立验证集**（验证单调递增基因与极高 LDH $>3\times$ 特征） |
| 其余部位/生存队列（`GSE125966`、`GSE87371`、`GSE10524`、`GSE61578`、`GSE11392`、`TCGA-DLBC`、`GSE23501`、`GSE34771`） | 开源表头不含独立血清 LDH 列（`GSE125966`/`GSE87371` 仅含综合 `ipi`） | — | — | 通过 `GSE181063` + `GSE10846` 训练出的 **`LDH-RNA` 转录轴**向全队列跨平台投影 |

### `GSE181063` 实测混杂结构（证明必须做多因素解耦校正！）
- **高 LDH 与分期强共线性**：Stage I **40.5%** (`49/121`) $\rightarrow$ Stage II **52.2%** (`72/138`) $\rightarrow$ Stage III **72.6%** (`151/208`) $\rightarrow$ Stage IV **78.6%** (`217/276`)。
- **高 LDH 与结外累及数正相关**：ENI=0 **58.0%** (`221/381`) $\rightarrow$ ENI=1 **68.9%** (`126/183`) $\rightarrow$ ENI $\ge 2$ **77.0%** (`107/139`)。
- **高 LDH 与 LymphGen 呈现反直觉解耦**：高 LDH 比例最高的是 `EZB-MYC` (**83.3%**) > `N1` (**81.8%**) > `BN2` (**80.0%**) > `EZB` (**72.9%**) > `ST2` (**68.8%**) > `NEC` (**61.0%**) > **`MCD` (55.6%)** —— 说明高 LDH **并非 MCD 的简单替代变量**，与遗传分型和解剖部位具有显著的独立变异空间！

---

## 二、开源 Bulk 数据集实测明细表

### 2.1 NCI GDC Open API 实测结果

| 项目 ID | 总例数 | 开源 RNA-seq | 开源 MAF/CNV | 含生存天数例数 | 实测 `tissue_or_organ_of_origin` / 部位分布 | 在课题中的定位 |
| :--- | :---: | :---: | :---: | :---: | :--- | :--- |
| **`NCICCR-DLBCL`** | 489 | **481** (STAR-Counts) | 0 / 0（需配 Wright 2020 PMC8459709 附表） | 240（+ Roider GitHub `MetaData_Schmitz_2018.txt` 完整 OS/PFS） | **全部 489 例硬编码为 `Lymph node, NOS`**（精确活检部位需 dbGaP，开源表缺失） | **步骤一核心训练集**：含全部 7 类 LymphGen 标签（含 A53、EZB-MYC+/–）与 R-CHOP 生存 |
| **`TCGA-DLBC`** | 58 | **48** (STAR-Counts) | **47 MAF / 545 CNV** | 46（Alive 39 / Dead 9） | **唯一开源细粒度区域 LN + 多器官队列**：<br>• 区域 LN (24): 头颈 12、腹股沟 4、腋窝 4、腹腔 3、胸腔 1 (+前纵隔 1)<br>• 免疫豁免 (3): 脑干 1、小脑 1、睾丸 1<br>• 胃肠 (7): 胃 2、小肠/空肠 3、结肠 2<br>• 其他结外 (12): 甲状腺 2、腹膜 2、软组织 2、乳腺 1、颅面骨 1、皮肤 1、卵巢 1、颌下腺 1 | **区域 LN 探索分层 + 多器官 RNA-seq 独立锚点验证**（可直接算全 7 类 LymphGen） |
| **`CTSP-DLBCL1`** | 45 | **44** (STAR-Counts) | 0 / 0 | 37 | `Not Reported`: 37, `Lymph node, NOS`: 8 | RNA-seq 补充生存验证集 |

### 2.2 NCBI GEO 开源 Bulk 队列实测结果

| GEO 登录号 | 平台 / 模态 | 实测 $N$ | LymphGen / 亚型列 | 实测部位 / 结外字段 | 生存字段 | 课题核心用途与质控提示 |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- |
| **`GSE181063`** (HMRN) | Illumina DASL (FFPE) | 1,310<br>*(纯 DLBCL-NOS 1,042 + PCNSL 5)* | **直接内置 `lymphgen_class_myc_pmid_32187361`** ($n=583$: EZB 125, EZB-MYC 7, ST2 60, BN2 51, MCD 36, N1 16, 复合 7, NEC 281) | `num_extranodal` (0=500, 1=277, $\ge 2$=234); `marrow`; `PCNSL`=5；无单器官名 | `os_status` (683 死亡/627 存活), `os_followup_y`, `ipi_score`, `firstline_regimen` | **步骤一联合训练/校准 + 步骤三大样本生存验证**；必须剔除非 DLBCL 病种 |
| **`GSE125966`** (GOYA) | **TruSeq RNA-seq** (FFPE) | 553 | `cell of origin` (GCB 298, ABC 151, UNC 89) | 无器官部位字段（`region` 为地理大区） | `pfstt/pfscs` (152 事件), `ostt/oscs` (100 事件), `ipi`, `treatment` (R 272 vs GA101 281) | **首选开源 RNA-seq 同平台独立生存验证集** + 靶向单抗疗效交互检验 |
| **`GSE117556`** (REMoDL-B) | Illumina DASL (FFPE) | 928 | `molecular subtype` (GCB 468, ABC 249, UNC 128, **MHG 83**) | 无器官部位字段 | GEO 表头缺生存列（需对接论文开源附表） | **MHG / EZB-MYC+ 转录轴大样本外部校准集** |
| **`GSE10846`** (LLMPP) | Affymetrix GPL570 | 420<br>*(R-CHOP 233)* | `Clinical info_6` (GCB 183, ABC 167, UNC 64) | `Tissue` 全为 `lymph node`；`Clinical info_13` 含 `Number of extranodal sites` (0=238, 1=115, $\ge 2$=30) | `Clinical info_7/8` (OS), `Clinical info_9` (R-CHOP 233 vs CHOP 181), ECOG/Stage/LDH | **纯结内基准对照 + 经典 R-CHOP 芯片外部生存验证集** |
| **`GSE87371`** (LYSA) | Affymetrix GPL570 | 223<br>*(去 PMBL 后 203)* | `coo` (GC 85, ABC 83, Other 35, **PMBL 20 需剔除**) | 无器官部位字段 | `pfs_time/cens_pfs`, `os_time/cens_os` (**注意 0=事件, 1=删失!**), `ipi`, `treatment` | **R-CHOP 外部生存验证集**（需先修正删失方向编码并剔除 PMBL） |
| **`GSE98588`** (Chapuy) | Affymetrix GPL570 | 137 | 配套 GitHub `MetaData_Chapuy_2018.txt` (C1–C5) + Wright 2020 LymphGen | 无单器官字段（原文附表含结外累及） | 配套 GitHub 含完整 `time_os/status_os`, `time_pfs/status_pfs`, `IPI` | **A53 (C2) 芯片映射校准 + 跨分型体系对标验证** |
| **`GSE31312`** (IDRCP) | Affymetrix GPL570 | 498 | `GCB` 237, `ABC` 214, `UC` 47 | 无单器官字段 | GEO 表头缺生存列（需补原文附表） | 补充大样本芯片验证集 |
| **`GSE32918`** (HMRN-1) | Illumina BeadChip | 249 | `predicted class` | 无单器官字段 | `follow-up status`, `follow-up years`, `treated status` | 补充外部生存验证集 |
| **`GSE23501`** (Shaknovich) | Affymetrix GPL570 | 69 | `GCB` 40, `ABC` 20, `NC` 9 | **含精确活检器官**：`lymph node` 55, `spleen` 4, `GI/gastric` 4, `ENT` 2, `tonsil` 1, `thyroid` 1, `breast` 1, `testis` 1 | **完整 `code_os/overall_survival`, `code_pfs/progression-free_survival`, `txprimary` (R-CHOP 为主)** | **稀缺的“精确多器官活检 + 生存”全开源验证队列** |
| **`GSE10524`** | Affymetrix GPL570 (配对 DNA+RNA) | 40 | 可用 LG7-RNA 映射 | **16 原发睾丸 (PTL) vs 9 PCNSL vs 15 结内** | 无 | **步骤二核心发现队列 #1（免疫豁免 vs 结内同平台金标准）** |
| **`GSE61578`** (Chapuy 2016) | Affymetrix GPL570 + SNP6.0 CNV | 26 (表达)<br>221 (CNV) | 可用 LG7-RNA + SNP6.0 CNV 交叉验证 | **表达：15 PCNSL vs 6 PTL vs 5 结内**（CNV：PCNSL 23, PTL 7, MLBCL 11, DLBCL 180） | 无 | **步骤二核心发现队列 #2（与 GSE10524 同 GPL570 平台，可合并分析并做 CNV 机制佐证）** |
| **`GSE11392`** | Affymetrix 芯片 | 43 | 可用 LG7-RNA 映射 | **13 脑 (PCNSL) vs 11 淋巴结 vs 19 多器官结外**（扁桃体 4、骨 3、睾丸 2、胃/皮肤/甲状腺/肝/卵巢/脾/胸膜等各 1） | 无 | **步骤二核心跨器官验证队列（结内 vs 免疫豁免 vs 多器官结外）** |
| **`GSE34771`** | Affymetrix GPL570 | 34 | 可用 LG7-RNA 映射 | **全部 34 例为原发中枢神经系统脑肿瘤 (PCNSL)** | **完整 `outcome`, `survival time`, `KPS`** | **免疫豁免部位 (PCNSL) 独立生存验证队列** |
| **`GSE182362`** (`GPL17077`) | Agilent 芯片 | 16 *(仅取患者子集)* | 可用 LG7-RNA 映射 | **16 例原发胃 DLBCL 治疗前组织**（剔除细胞系与 miRNA 平台） | 无 | 黏膜/胃肠结外部位探索队列 |

---

## 三、开源单细胞 / 单核数据集实测明细表

| 数据集 / 来源 | 登录号 / 公开链接 | 实测规模与技术 | 解剖部位覆盖 | 实测获取状态 | 课题核心用途 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **PCNSL 脑肿瘤单细胞 + 空间图谱** (Liu *Cell Discovery* 2023) | Zenodo `10.5281/zenodo.10656046` | 14 个预整合 `.rds` 对象（含全细胞 `02.post_integrated.rds` 2.9 GB、B 细胞、inferCNV、CellChat、**GeoMx 空间去卷积**） | **原发脑实质 (PCNSL)** | **实测 100% 开放直下** | **构建脑实质正常细胞污染过滤库 (PEF) + 免疫豁免 TME 与恶性 B 细胞内源程序基准** |
| **Roider 2024 结内多模态单细胞图谱** (*Nat Cell Biol* 2024) | GEO `GSE252455` (34 样本 RNA+TCR) + `GSE252608` (102 样本 CITE-seq)<br>GitHub `Huber-group-EMBL/CITEseqLN-Tcells` | 101 例临床元数据（实测 **28 例 DLBCL** [16 non-GCB, 12 GCB] + 30 FL + 15 MCL + 15 MZL + **13 rLN**） | **纯淋巴结 (Nodal)** | **实测 100% 开放直下** | **核心结内单细胞与 T 细胞微环境参照基准** |
| **Roider 2020 结内单细胞图谱** (*Nat Cell Biol* 2020) | heiDATA `doi:10.11588/data/VRJUNV` | 15 个文件（**3 例 DLBCL** + 4 FL + rLN 计数矩阵 + 细胞注释表） | **纯淋巴结 (Nodal)** | **实测全部 `restricted=False` 开放** | 结内恶性 B 细胞与 TME 补充基准 |
| **Steen 2021 EcoTyper 单细胞** (*Cancer Cell* 2021) | GEO `GSE182434` (GPL20301 + GPL24676) | 16 个单细胞样本（8 DLBCL 亚库 + 6 FL + 2 扁桃体，含 COO 标签） | 淋巴结 + 扁桃体 | **实测 100% 开放** | 恶性 B 细胞状态（S1–S5）参照与对照验证 |
| **CNS-DLBCL 脑脊液单细胞** (Ruan 2021) | GEO `GSE175510` | **2,511 个单细胞**（脑脊液） | **脑脊液 (CSF)** | **实测 100% 开放** | 对比脑实质 PCNSL vs 脑脊液微环境中肿瘤细胞可塑性 |
| **Wei 2021 PCNSL 脑组织** (*Front Oncol* 2021) | GEO `GSE181304` | 1 例 PCNSL 脑组织 | 脑组织 (PCNSL) | **实测 100% 开放** | PCNSL 辅助独立验证（样本量小，仅作补充） |
| **LymphoMAP 单核多组学图谱** (Li *Cancer Cell* 2025) | CZ CELLxGENE Discover (`cellxgene.cziscience.com`) + `LymphoMapR` GitHub | **232 例 LBCL 活检**（217 肿瘤 + 15 良性对照，10x snRNA + snATAC） | 以淋巴结为主及多临床活检 | 网页端开放下载 `.h5ad`（本次 API 节点短暂 502，建议直接从网页/Python `cellxgene_census` 下载后核查活检部位列） | **最大规模开源 LBCL 单核参考图谱**（支撑高分辨率 TME 去卷积与实质细胞过滤） |
| **Staudt 2026 补充多组学包** | Mendeley `10.17632/r2jjfxjv36.1` + 门户 `llmpp.ccr.cancer.gov/local/DLBCL_singlecell/` | 22 例补充 Bulk RNA + 4 例补充 scRNA/scATAC + 门户探索 | DLBCL 多亚型 | 实测 HTTP 200 开放 | 补充单细胞/Bulk 验证与 LymphGen 特征交叉核对 |

---

## 四、所有本地审计产出文件清单

- 主审计脚本：[scripts/audit_open_dlbcl_metadata.py](../scripts/audit_open_dlbcl_metadata.py)
- 深度字段剖析脚本：[scripts/deep_inspect_audit.py](../scripts/deep_inspect_audit.py)
- 汇总 JSON：[data_audit/audit_summary.json](../data_audit/audit_summary.json)
- 逐队列完整原始临床元数据 CSV：`data_audit/gdc_*.csv` 与 `data_audit/geo_*_metadata.csv`（共 28 个表格文件，可直接用于下一步清洗与建模）
