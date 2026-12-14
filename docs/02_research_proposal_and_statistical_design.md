# 课题研究方案与统计建模方法学设计（三轴整合升级版）
## 题目（建议）：三轴解耦 DLBCL 异质性：LymphGen 7 分型、解剖部位生态位与 LDH 代谢负荷转录特征及其精准预后模型构建

> **核心定位**：100% 基于经实测验证的开源 Bulk 与单细胞/单核多组学队列，构建 **“遗传驱动轴（LymphGen 7 分型）× 解剖生态位轴（结内 vs 免疫豁免 vs 多器官结外 + 区域 LN 探索）× 代谢负荷与微环境酸化轴（高 vs 正常血清 LDH $\rightarrow$ `LDH-RNA`）”** 三轴解耦与交互预后框架，系统回答 *Who the tumor is*、*Where it lives*、*How fast it burns & acidifies its niche* 三大核心问题，并验证其超越 **NCCN-IPI（已含临床血清 LDH）+ COO + LGsig (2026)** 的独立增量价值。

---

## 一、新增“高 vs 正常 LDH 转录组特征”的创新性与风险再评估

### 1.1 为什么加入 LDH 维度是一次高价值升维？
1. **构建高度工整的“三轴系统生物学范式”**：
   - **Axis 1 — 遗传内源轴（LymphGen 7-class）**：决定肿瘤克隆的致癌信号通路（MCD / BN2 / N1 / ST2 / A53 / EZB-MYC+ / EZB-MYC–）；
   - **Axis 2 — 解剖生态位轴（Anatomic Site）**：决定肿瘤定植的器官微环境与免疫屏障（结内 vs CNS/睾丸免疫豁免 vs 胃肠/黏膜及其他结外；探索浅表 vs 深部区域 LN）；
   - **Axis 3 — 代谢负荷与微环境酸化轴（Elevated vs Normal LDH $\rightarrow$ `LDH-RNA`）**：刻画糖酵解（Warburg 效应）、细胞高速增殖/坏死更新及**乳酸外排（*LDHA/SLC16A1/SLC16A3*）介导的 CD8+ T 细胞耗竭与抑制性 TAM 极化**。
2. **实测证实 LDH 与 LymphGen 存在独立变异空间（并非冗余）**：
   - 经对 `GSE181063`（纯 DLBCL 有效 LDH $n=798$）实测，高 LDH 比例在 `EZB-MYC`（83.3%）、`N1`（81.8%）、`BN2`（80.0%）中最高，而在 `MCD` 中反倒仅 **55.6%**；同时在 `GSE10846` R-CHOP 组中，连续 `LDH ratio` 呈现教科书级三阶梯死亡率（$\le 1\times$: 14.1% $\rightarrow$ $1\text{–}3\times$: 34.7% $\rightarrow$ $>3\times$: 55.6%）。
3. **直击审稿人必问痛点的“2×2 不一致亚群（Discordant Subtypes）”核心卖点**：
   - 审稿人一定会质疑：*“临床抽血测血清 LDH 只需几十元且已包含在 NCCN-IPI 中，为何还要构建高 LDH 的转录组特征？”*
   - 本研究通过对比 **临床血清 LDH** 与 **肿瘤内部 `LDH-RNA` 代谢酸化转录评分** 的 2×2 解离，直接回答两大临床痛点：
     - **隐匿高代谢亚群（Normal Serum LDH + High `LDH-RNA`）**：外周血 LDH 尚未升高，但肿瘤微环境已处于高糖酵解/乳酸免疫抑制态，能否提前预警“看似低危”患者的早期复发与不良预后？
     - **纯瘤负荷型 vs 真代谢耗竭型（Raised Serum LDH + Low vs High `LDH-RNA`）**：同样伴随血清 LDH 升高（如 IV 期大包块释放），区分“高负荷但免疫微环境尚活跃”与“高负荷 + 深度乳酸酸化免疫耗竭”两类不同结局亚群！

### 1.2 加入 LDH 后必须严防的 3 大方法学陷阱
- **陷阱 1（瘤负荷与分期强混杂）**：实测 `GSE181063` 中 Stage I 高 LDH 为 40.5%，Stage IV 高达 78.6%；ENI=0 为 58.0%，ENI $\ge 2$ 高达 77.0%。**绝对不能做粗暴的 `Raised vs Normal LDH` 差异分析**，否则抓出的绝大多数是晚期分期/细胞周期噪声；**必须在差异与建模中强制校正 `Stage + num_extranodal + LymphGen`（并在 I/II 期与 III/IV 期内部做分层验证）**，同时结合 `GSE10846` 连续 `log2(LDH ratio)` 捕捉真实剂量-效应单调基因。
- **陷阱 2（跨队列元数据错位）**：大样本血清 LDH 存在于 `GSE181063` ($n=798$) 与 `GSE10846` ($n=351$)，而精确单器官部位存在于 `GSE10524`/`GSE61578`/`GSE11392`/`TCGA-DLBC`/`GSE23501`/`GSE34771`。**解法**：采用**三轴潜变量跨队列投影框架**——在锚点队列训练并验证 `LDH-RNA` ($M_i^{\mathrm{LDH}}$)，再将其与 $\mathbf{G}_i^{\mathrm{LG7}}$、$\mathbf{E}_i^{\mathrm{site}}$ 一并投影到所有 Bulk 与单细胞队列。
- **陷阱 3（高维交互项过拟合与样本重叠）**：限制仅检验先验生物学二阶交互（`LG7 × Site`、`LG7 × LDH-RNA`、`Site-TME × LDH-RNA`），绝不展开三阶组合爆炸；同时实测发现 `GSE11318`（81.3%）与 `GSE53786`（95.8%）和 `GSE10846` 病人高度重叠，**严禁重复用作独立验证集**！

---

## 二、总体研究架构（五模块三轴整合蓝图）

```mermaid
flowchart TD
    S1["模块一：单细胞三层拆解与乳酸-免疫轴定位<br/>• 结内 scRNA/snRNA: LymphoMAP (232例) + Roider 2024 (GSE252455/608) + Roider 2020 + Steen (GSE182434)<br/>• 免疫豁免 scRNA: PCNSL Zenodo (Liu 2023 + GeoMx空间) + GSE181304 + CSF (GSE175510)"]
    S1 --> O1A["产出 1A：正常器官实质污染过滤库 (G_PEF)<br/>剔除脑胶质/神经元、睾丸生殖、胃肠上皮背景"]
    S1 --> O1B["产出 1B：肿瘤内源状态 & 器官/乳酸重塑 TME 参考矩阵<br/>(BayesPrism 去卷积 + 糖酵解/LDHA-MCT4 高表达克隆与耗竭 T/TAM CellChat 互作)"]

    S2["模块二：Axis 1 — LymphGen 7 分型连续转录轴 (LG7-RNA)<br/>• 训练锚点：NCICCR-DLBCL (n=481, 全7类含A53) + GSE181063 (n=583, 6类+MYC)<br/>• 校准验证：Chapuy/GSE98588 (C1-C5) + TCGA-DLBC + GSE117556 (MHG)"]
    O1A --> S2
    S2 --> O2["产出 2：7 维连续遗传转录空间 G_i<br/>4核心概率轴(MCD/BN2/EZB/ST2) + 3正交轴(MYC/DZ, N1-MemB, A53-CIN/p53)"]

    S3["模块三：Axis 2 — 解剖部位双因素解耦与漂移审计<br/>• 结内 vs 免疫豁免: GSE10524 (PTL16/CNS9/LN15) + GSE61578 + GSE11392<br/>• 多器官拓展: TCGA-DLBC (48例) + GSE23501 (69例) + GSE182362 (胃16例)<br/>• 区域 LN 探索分层: TCGA-DLBC 浅表LN(20例) vs 深部LN(5例)"]
    O1A --> S3
    O1B --> S3
    O2 --> S3
    S3 --> O3["产出 3：去混淆部位微环境轴 E_i^site + Within-MCD 同源异地可塑性<br/>+ 现有分类器(COO/LME/LGsig)活检部位漂移量化与校准"]

    S4["模块四：Axis 3 — 负荷独立型高 LDH 代谢-乳酸转录轴 (LDH-RNA)<br/>• 主发现集：GSE181063 纯DLBCL (n=798, Raised 525 vs Normal 273, 校正Stage+ENI+LG7)<br/>• 剂量-效应校准集：GSE10846 (n=351, 连续 log2 LDH ratio, 含 >3x ULN 梯度)"]
    O1A --> S4
    O1B --> S4
    O2 --> S4
    S4 --> O4["产出 4：负荷独立型 LDH-RNA 代谢酸化轴 M_i^LDH<br/>+ 临床血清 LDH × LDH-RNA 2×2 不一致亚群解离 + 单细胞糖酵解-免疫耗竭验证"]

    S5["模块五：三轴分层惩罚交互 Cox 预后模型与多队列独立验证<br/>• R-CHOP 主训练：GSE181063 (CHOP-R n=732) + NCICCR (R-CHOP n=240)<br/>• R-CHOP 独立外部验证：GSE125966 (GOYA RNA-seq n=553), GSE10846 (R-CHOP n=233),<br/>  GSE87371 (LYSA去PMBL n=203), GSE23501 (n=69), GSE98588 (n=137)<br/>• PCNSL 独立生存验证：GSE34771 (n=34, 单独校验不混拟合)"]
    O2 --> S5
    O3 --> S5
    O4 --> S5
    S5 --> O5["产出 5：Tri-Axis Risk Score (G_i + E_i^site + M_i^LDH + 约束交互)<br/>增量验证超越 NCCN-IPI(含血清LDH) + COO + LGsig(2026) + 治疗交互/药敏推断"]
```

---

## 三、队列纳排标准与实测质控硬规则

依据实测审计 [01_open_dataset_metadata_audit.md](01_open_dataset_metadata_audit.md)，所有队列执行以下不可妥协的质控清洗规范：

1. **`GSE181063` (HMRN, $N=1,310$)**：
   - 病种过滤：仅保留 `case_diagnostic_subtype_icdo3 %in% c("Diffuse large B-cell lymphoma, NOS", "Primary DLBCL of the CNS")`（$n=1,047$，剔除 Burkitt/Hodgkin/PMBCL/THRLBCL/PBL/Plasmacytoma 等非 DLBCL）；
   - 生存建模治疗过滤：仅保留 **`firstline_regimen == "CHOP-R"`**（$n=732$，严格剔除 100 例 `Supportive/palliativeonly` 及非标准化疗）；
   - LDH 清洗：保留 `ldh %in% c("raised", "normal")`（剔除 `not done`/`unknown`/`MISSING` 及 2 例异常 `low`）；
   - A53 提示：因缺失臂级 CNV 不含 A53 标签，A53 轴须由 `NCICCR` + `Chapuy C2` + `TCGA-DLBC` 锚定。
2. **`GSE10846` (LLMPP, $N=420$)**：
   - 生存验证仅保留 **233 例 R-CHOP**（剔除 181 例 CHOP）；连续 `LDH ratio` 按 NCCN-IPI 分层 $\le 1\times$、$1\text{–}3\times$、$>3\times$ ULN；
   - **严禁将 `GSE11318`（81.3% 重叠）或 `GSE53786`（95.8% 重叠）当作 `GSE10846` 的独立验证集**！
3. **`GSE87371` (LYSA, $N=223$)**：
   - **翻转生存删失编码**（原矩阵 `0 = 死亡/进展事件, 1 = 删失` $\rightarrow$ 统一改为 `1 = 事件, 0 = 删失`），并剔除 20 例 PMBL（留 203 例）。
4. **`GSE182362`（胃 DLBCL）**：仅保留 `GPL17077` 原发胃治疗前活检 16 例，剔除 miRNA 平台（`GPL18086`）及细胞系（`GPL14550`/`GPL21185`/`GSE182357`）。
5. **`GSE34771`（PCNSL, $N=34$）**：因一线方案为大剂量甲氨蝶呤（HD-MTX），**绝不与 R-CHOP 队列混拟合单一 Cox 模型**，仅用于免疫豁免部位独立生存区分度验证。

---

## 四、核心统计建模公式与方法学设计

### 4.1 模块一：单细胞引导的正常器官实质污染过滤（Parenchymal Exclusion Filter, PEF）

将综合单细胞/单核参考图谱划分为恶性 B 细胞 $\mathcal{M}$、免疫/基质微环境细胞 $\mathcal{T}$ 与器官正常实质细胞 $\mathcal{P}_s$（脑胶质/神经元，并联合人类正常器官单细胞参考补充睾丸生精上皮与胃肠黏膜上皮）。定义基因 $g$ 在部位 $s$ 的实质富集比：

$$\Delta_{g,s} = \log_2 \frac{\mu_{g,\mathcal{P}_s} + \epsilon}{\max\left(\mu_{g,\mathcal{M}},\, \mu_{g,\mathcal{T}}\right) + \epsilon}$$

正常器官实质污染过滤基因库：

$$\mathcal{G}_{\mathrm{PEF}} = \bigcup_{s} \left\{\, g \;\middle|\; \Delta_{g,s} > 2.0 \;\wedge\; f_{g,\mathcal{P}_s} > 0.15 \;\wedge\; f_{g,\mathcal{M}\cup\mathcal{T}} < 0.05 \,\right\}$$

随后在 Bulk 队列中运行 **BayesPrism**，同步输出去污染的恶性 B 细胞表达估计 $\hat{\mathbf{X}}_i^{\mathcal{M}}$ 与各免疫/基质细胞状态丰度 $\hat{\boldsymbol{\pi}}_i^{\mathcal{T}}$。

---

### 4.2 模块二（Axis 1）：LymphGen 7 分型连续转录轴（LG7-RNA）

在剔除 $\mathcal{G}_{\mathrm{PEF}}$ 并行样本内秩次逆正态转换（Within-Sample Rank-INT）得到跨平台标准化表达 $\tilde{\mathbf{x}}_i \in \mathbb{R}^p$ 后：

1. **4 大核心类概率映射（MCD, BN2, EZB, ST2）**：在 `NCICCR` + `GSE181063` 锚点集上拟合类别逆频加权（$w_k = N_{\mathrm{train}} / (4 N_k)$）Elastic-Net 多项逻辑回归：
   $$\hat{\mathbf{B}} = \arg\min_{\mathbf{B}} \left\{ -\frac{1}{N_{\mathrm{train}}} \sum_{i=1}^{N_{\mathrm{train}}} \sum_{k=1}^{4} w_k\, y_{ik} \log \frac{\exp(\mathbf{b}_k^\top \tilde{\mathbf{x}}_i + b_{0k})}{\sum_{l=1}^{4}\exp(\mathbf{b}_l^\top \tilde{\mathbf{x}}_i + b_{0l})} + \lambda \left(\alpha \|\mathbf{B}\|_1 + \frac{1-\alpha}{2}\|\mathbf{B}\|_F^2\right) \right\}$$
   嵌套 10 折分层交叉验证择优 $(\lambda, \alpha)$，取对数几率 $g_{i,k} = \mathrm{logit}(\mathrm{clip}(\hat{p}_{i,k}, 10^{-3}, 1-10^{-3}))$。
2. **3 个正交补充轴（覆盖全 7 分型与 35%–45% DNA-Other）**：
   - **$g_{i,\mathrm{MYC/DZ}}$（EZB-MYC+ 暗区增殖轴）**：由 `NCICCR` (`EZB-MYC+` vs `EZB-MYC–`) 与 `GSE181063` (`EZB-MYC`/MHG) 监督构建，外部对齐 `GSE117556` MHG 亚型；
   - **$g_{i,\mathrm{N1}}$（N1 记忆 B 细胞静息轴）**：在先验 NOTCH1 / 记忆 B 细胞 / *KLF2* 模块内执行 Ridge 约束回归，防小样本过拟合；
   - **$g_{i,\mathrm{A53}}$（A53 染色体不稳定性与 p53 失活轴）**：由 `NCICCR` (A53) + `Chapuy/GSE98588` (C2) 联合锚定 p53 失活与 CIN 转录特征，在 `TCGA-DLBC` 开源 CNV 负荷（FGA）与 *TP53* 突变上验证生物学效度。

输出统一的 7 维连续遗传转录轴：

$$\mathbf{G}_i = \left(g_{i,\mathrm{MCD}},\, g_{i,\mathrm{BN2}},\, g_{i,\mathrm{EZB}},\, g_{i,\mathrm{ST2}},\, g_{i,\mathrm{MYC/DZ}},\, g_{i,\mathrm{N1}},\, g_{i,\mathrm{A53}}\right)^\top \in \mathbb{R}^7$$

---

### 4.3 模块三（Axis 2）：解剖部位双因素解耦、区域 LN 探索与活检部位漂移审计

1. **双因素线性混合模型（跨部位队列联合解耦）**：对每个去污染恶性程序或 TME 状态得分 $Y_{ij}$：
   $$Y_{ij} = \beta_{0j} + \boldsymbol{\beta}_{G,j}^\top \mathbf{G}_i + \boldsymbol{\beta}_{S,j}^\top \mathbf{S}_i + \boldsymbol{\beta}_{GS,j}^\top \left(\mathbf{G}_i^{\mathrm{dom}} \odot \mathbf{S}_i\right) + u_{c(i),j} + \varepsilon_{ij}, \quad u_{c,j} \sim \mathcal{N}(0, \sigma_{c,j}^2)$$
   通过偏方差分解（$R^2_G$ vs $R^2_S$ vs $R^2_{GS}$）及 **同基因型跨部位检验（Within-MCD：PCNSL-MCD vs PTL-MCD vs 结内-MCD）**，提取纯净的部位适应性与免疫微环境轴 $\mathbf{E}_i^{\mathrm{site}} \in \mathbb{R}^m$（预计 $m=4\text{–}5$，如免疫豁免免疫逃逸轴、IP 耗竭 T/髓系抑制轴、黏膜炎症基质轴、结内生发中心基质保护轴）。
2. **区域淋巴结探索性敏感性分析**：在 `TCGA-DLBC`（$n=24$：头颈 LN 12、腋窝 LN 4、腹股沟 LN 4 vs 胸腹腔深部 LN 5）及后续核查后的 `LymphoMAP` 单核数据中，通过置换检验（$B=5,000$）检验浅表外周 LN 与深部腔内 LN 间是否存在 LG7 分布或微环境缺氧/基质梯度。
3. **活检部位漂移审计**：量化现有分类器 $\mathcal{F} \in \{\text{COO}, \text{LME}, \text{EcoTyper}, \text{LGsig-294}\}$ 在原始矩阵与 PEF 去污染矩阵间的概率偏移 $D_{\mathrm{drift}}(\mathcal{F}, s) = \frac{1}{|I_s|}\sum_{i\in I_s}\|\mathcal{F}(\mathbf{X}_i)-\mathcal{F}(\mathbf{X}_{i,-\mathcal{G}_{\mathrm{PEF}}})\|_1$ 与翻转率 $\mathrm{FlipRate}(\mathcal{F}, s)$。

---

### 4.4 模块四（Axis 3，新增核心）：负荷独立型高 LDH 代谢-乳酸转录轴（`LDH-RNA`）

为彻底剥离 **Ann Arbor 分期（瘤负荷）**、**结外累及数** 与 **LymphGen 遗传亚型** 的混杂，采用 **“双队列双监督校正 + 单细胞机制锚定 + 2×2 解离检验”** 四步法：

#### (1) 多因素校正差异分析（Burden- & Genotype-Adjusted LDH DEG）
- **在 `GSE181063`（纯 DLBCL, $n=798$：`raised` 525 vs `normal` 273）**中，对每个非实质污染基因 $g \notin \mathcal{G}_{\mathrm{PEF}}$ 拟合 `limma` 多因素线性模型：
  $$\tilde{x}_{ig} = \gamma_{0g} + \gamma_{\mathrm{LDH},g}\,\mathbb{I}(\mathrm{LDH}_i=\mathrm{raised}) + \boldsymbol{\gamma}_{\mathrm{Stage},g}^\top \mathbf{D}_i^{\mathrm{Stage}} + \gamma_{\mathrm{ENI},g}\,\mathrm{ENI}_i + \boldsymbol{\gamma}_{G,g}^\top \mathbf{G}_i + \epsilon_{ig}$$
  同时在 **Stage I/II（局限期，$n=259$）** 与 **Stage III/IV（进展期，$n=484$）** 内部做分层敏感性检验，确保检出基因不依赖肿瘤分期。
- **在 `GSE10846`（$n=351$，连续 `LDH ratio`）**中，拟合连续剂量-效应模型（校验 $\le 1\times \to 1\text{–}3\times \to >3\times$ 单调一致性）：
  $$\tilde{x}_{ig} = \delta_{0g} + \delta_{\mathrm{dose},g}\,\log_2(\mathrm{LDH\_ratio}_i + 0.1) + \boldsymbol{\delta}_{\mathrm{Stage},g}^\top \mathbf{D}_i^{\mathrm{Stage}} + \delta_{\mathrm{ENI},g}\,\mathrm{ENI}_i + \boldsymbol{\delta}_{G,g}^\top \mathbf{G}_i + \epsilon'_{ig}$$
- 取跨平台方向一致（$\mathrm{sign}(\hat{\gamma}_{\mathrm{LDH},g}) = \mathrm{sign}(\hat{\delta}_{\mathrm{dose},g})$）且元分析合并 FDR $<0.05$ 的基因集 $\mathcal{G}_{\mathrm{LDH}}$，剔除纯细胞周期泛增殖基因的过度共线冗余（与 $g_{i,\mathrm{MYC/DZ}}$ 偏相关检验），重点保留**糖酵解/乳酸生成与转运（*LDHA, SLC16A1/MCT1, SLC16A3/MCT4, PKM, HK2, ENO1*）、缺氧/坏死应激（*HIF1A, VEGFA, BNIP3*）及乳酸诱导免疫抑制通路**。

#### (2) 负荷独立型连续 `LDH-RNA` 评分模型（$M_i^{\mathrm{LDH}}$）
在 `GSE181063` 上以去混杂后的候选基因 $\mathcal{G}_{\mathrm{LDH}}$ 训练嵌套 CV 正则化逻辑回归（Elastic-Net），输出标准化连续得分 $M_i^{\mathrm{LDH}}$：

$$M_i^{\mathrm{LDH}} = \mathrm{scale}\!\left(\hat{\mathbf{w}}_{\mathrm{LDH}}^\top \tilde{\mathbf{x}}_{i,\mathcal{G}_{\mathrm{LDH}}}\right), \quad \hat{\mathbf{w}}_{\mathrm{LDH}} = \arg\min_{\mathbf{w}} \left\{ -\frac{1}{N}\sum_{i=1}^N \ell\!\left(y_i^{\mathrm{LDH}},\, \mathbf{w}^\top \tilde{\mathbf{x}}_{i,\mathcal{G}_{\mathrm{LDH}}}\right) + \lambda\left(\alpha\|\mathbf{w}\|_1 + \frac{1-\alpha}{2}\|\mathbf{w}\|_2^2\right) \right\}$$

- **跨平台外部效度验证**：在独立队列 `GSE10846`（$n=351$）上验证 $M_i^{\mathrm{LDH}}$ 与真实连续 $\log_2(\mathrm{LDH\_ratio})$ 的 Spearman 相关性以及区分 `LDH > 1x`、`LDH > 3x` 的 AUROC（并确认在控制 `Stage + IPI` 后仍具显著偏相关）。
- **单细胞机制锚定**：将 $\mathcal{G}_{\mathrm{LDH}}$ 映射至 `LymphoMAP` + `Roider 2024` + `Liu PCNSL` 单细胞图谱，利用 `AUCell` 识别 **高 `LDH-RNA` 恶性 B 细胞亚群**，并通过 **CellChat / NicheNet** 解析其与耗竭 CD8+ T 细胞（*PDCD1/HAVCR2/LAG3*）、调节性 T 细胞与 *SPP1+ / IFN_TAM* 巨噬细胞的配体-受体（如 *MIF–(CD74+CXCR4)*）及代谢免疫抑制耦合！

#### (3) 核心转化亮点：临床血清 LDH × `LDH-RNA` 2×2 解离检验
在 `GSE181063`（`CHOP-R` $n=592$）与 `GSE10846`（R-CHOP $n=192$）中，按临床血清 LDH（Normal vs Raised）与转录组 $M_i^{\mathrm{LDH}}$（Low vs High）划分为 4 组：
1. **Concordant Low**（Normal LDH + Low `LDH-RNA`）：预期最佳预后；
2. **Occult Metabolic-High（隐匿高代谢型：Normal LDH + High `LDH-RNA`）**：检验其 OS 风险是否显著高于 Concordant Low（log-rank & 多因素 Cox 校正 NCCN-IPI）；
3. **Bulk-Driven High（单纯负荷升高型：Raised LDH + Low `LDH-RNA`）**：检验其是否保留较好免疫微环境与相对可控结局；
4. **Concordant High（真代谢酸化耗竭型：Raised LDH + High `LDH-RNA`）**：预期最差预后。

---

### 4.5 模块五：三轴整合分层惩罚交互 Cox 预后模型（Tri-Axis LG7–Site–LDH Model）

#### (1) 模型数学表达
在 **R-CHOP 同质训练集**（`GSE181063` `CHOP-R` $n=732$ + `NCICCR` R-CHOP $n=240$）中，构建按队列 $c(i)$ 分层的三轴交互 Cox 模型：

$$h_i\!\left(t \mid \mathbf{G}_i,\, \mathbf{E}_i^{\mathrm{site}},\, M_i^{\mathrm{LDH}}\right) = h_{0,c(i)}(t) \exp\!\left( \underbrace{\boldsymbol{\theta}_G^\top \mathbf{G}_i}_{\text{Axis 1: 遗传}} + \underbrace{\boldsymbol{\theta}_E^\top \mathbf{E}_i^{\mathrm{site}}}_{\text{Axis 2: 部位}} + \underbrace{\theta_M\, M_i^{\mathrm{LDH}}}_{\text{Axis 3: 代谢}} + \underbrace{\sum_{(u,v)\in \mathcal{I}_{GE}} \theta_{uv}\, G_{iu} E_{iv}^{\mathrm{site}} + \sum_{u\in \mathcal{I}_{GM}} \psi_u\, G_{iu} M_i^{\mathrm{LDH}} + \sum_{v\in \mathcal{I}_{EM}} \varphi_v\, E_{iv}^{\mathrm{site}} M_i^{\mathrm{LDH}}}_{\text{先验生物学约束的二阶交互项}} \right)$$

- **防过拟合正则化**：采用带 **强层次原则（Strong Heredity）** 的分组稀疏惩罚偏似然（对主效应施以 Elastic-Net 惩罚 $\lambda_1$，对所有二阶交互项施以更严苛的 L1 惩罚 $\lambda_2 \ge \lambda_1$；**不纳入三阶交互项**）；
- 通过 **5×10 折重复分层交叉验证 + 1,000 次 Bootstrap 重抽样（要求入选频率 $>70\%$）** 锁定最终精简公式 $\mathrm{TriAxisScore}_i = \hat{\eta}_i$。

#### (2) 严苛多队列验证与净增量对标体系
在 **5 个完全独立的 R-CHOP 外部队列**（`GSE125966` GOYA RNA-seq 553 例、`GSE10846` R-CHOP 233 例、`GSE87371` LYSA 去 PMBL 203 例、`GSE23501` 多器官 69 例、`GSE98588` 137 例）与 **1 个独立 PCNSL 队列**（`GSE34771` 34 例，单独评估），建立 **5 级嵌套基线对标**（特别验证在已纳入临床血清 LDH 的 NCCN-IPI 之上是否仍有显著净增益！）：

- **M0**：临床基线 **IPI / NCCN-IPI（已包含临床血清 LDH、分期与结外累及数）**
- **M1**：M0 + **COO (ABC/GCB)**
- **M2**：M0 + **LGsig (2026) 4 类转录分型**（复现顶刊基线！）
- **M3**：M0 + **双轴模型**（$\mathbf{G}_i + \mathbf{E}_i^{\mathrm{site}} + \text{交互}$）
- **M4 (Full Tri-Axis)**：M0 + **三轴交互模型**（$\mathbf{G}_i + \mathbf{E}_i^{\mathrm{site}} + M_i^{\mathrm{LDH}} + \text{二阶交互}$）

**核心统计指标**：
1. 区分度与校准度：Harrell's C-index、Uno's IPCW C-index、1/3/5 年时间依赖 AUROC、校准斜率与综合 Brier 评分（IBS）；
2. **净增量显著性检验**：嵌套似然比检验 $P_{\mathrm{LRT}}$（重点验证 M4 vs M3 证明 LDH 转录轴增益、M4 vs M2 证明超越 LGsig + NCCN-IPI）、3/5 年连续净重分类指数（cNRI）、综合判别改善指数（IDI）与临床决策曲线（DCA）；
3. **临床转化拓展**：在 `GSE125966` (GOYA: Rituximab vs Obinutuzumab) 中检验 $\mathrm{TriAxisScore} \times \mathrm{Treatment}$ 疗效交互，并利用 GDSC/CTRP 淋巴瘤细胞系药敏（`oncoPredict`）为“高代谢酸化 + MCD/免疫豁免”极高危亚群筛选潜在靶向与代谢干预方案（如 BTKi、MCT1/LDHA 抑制剂、PI3Ki 或免疫检查点阻断）。

---

## 五、升级版论文主图规划（7 张出版级主图）

- **Figure 1（三轴全景设计与单细胞去实质污染拆解）**：开源多组学队列全景图 + 结内/PCNSL 单细胞图谱 + $\mathcal{G}_{\mathrm{PEF}}$ 正常器官污染过滤前后 Bulk 部位差异信号净化效果。
- **Figure 2（Axis 1 — LG7-RNA 7 维连续遗传转录表征）**：4 核心概率轴 + 3 正交轴（MYC/DZ、N1-MemB、A53-CIN/p53）多队列 AUROC/CNV 效度验证，以及对 DNA-Other 的生物学重归类与对标 LGsig (2026)。
- **Figure 3（Axis 2 — 基因型 × 解剖部位双因素解耦与区域 LN 探索）**：结内 vs 免疫豁免（PCNSL/PTL）vs 胃肠/其他结外的偏方差分解 + Within-MCD 同源异地可塑性图谱 + `TCGA-DLBC` 浅表 vs 深部区域淋巴结探索对比。
- **Figure 4（Axis 3 — 负荷独立型高 LDH 转录程序与 2×2 不一致亚群）**：校正 Stage/ENI/LG7 后的高 LDH 代谢-乳酸特征图谱 + `GSE10846` 连续 `LDH ratio` 剂量效应曲线 + 单细胞高糖酵解克隆与耗竭 T/TAM 互作网络 + **临床血清 LDH × `LDH-RNA` 2×2 解离生存曲线（突出“隐匿高代谢型”与“纯负荷型”的预后分化）**。
- **Figure 5（活检部位漂移审计与三轴空间统一映射）**：量化原始矩阵下现有 RNA 分类器（COO/LME/EcoTyper/LGsig）的结外活检漂移与 PEF 校准效果 + 三轴在全队列（含免疫豁免部位）的耦合结构热图。
- **Figure 6（Tri-Axis 交互预后模型构建与 6 队列独立验证）**：三轴主效应与二阶交互森林图 + 训练集与 5 个独立 R-CHOP 队列（含 RNA-seq `GSE125966`）+ 独立 PCNSL 队列（`GSE34771`）KM 曲线与 1/3/5 年时间依赖 AUROC。
- **Figure 7（相对 NCCN-IPI + LGsig 的净增量临床价值与精准治疗指向）**：M0–M4 五级嵌套对标的 C-index / cNRI / IDI / DCA + ENI 分层稳健性 + GOYA 治疗臂交互与代谢/靶向药敏预测。
