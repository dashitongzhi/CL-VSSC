# Paper 2 (`CL-VSSC`) 投递操作与期刊战略指南

> **现状总览**：除个人实名信息外，技术审稿、多期刊直接上传件、Graphical Abstract、Supplementary Material 与开源仓已**100% 完备**。  
> - **公开代码仓**：[`https://github.com/dashitongzhi/CL-VSSC`](https://github.com/dashitongzhi/CL-VSSC)  
> - **9 页 `IEEEtran` 主稿 & 6 页补充材料 PDF（零警告排版）**：[`CL-VSSC_ClosedLoop_Control_IEEE.pdf`](CL-VSSC_ClosedLoop_Control_IEEE.pdf) & [`CL-VSSC_Supplementary_IEEE.pdf`](CL-VSSC_Supplementary_IEEE.pdf)（含 Sections S1–S4、Fig. S1 与 Tables S-I–S-V）  
> - **可视化摘要（Graphical Abstract）**：[`submission/Graphical_Abstract.pdf`](submission/Graphical_Abstract.pdf) / [`PNG (300 DPI)`](submission/Graphical_Abstract.png)  
> - **多顶刊排版好的 PDF Cover Letter & 附件**：[`Cover_Letter_IEEE_TCYB.pdf`](submission/Cover_Letter_IEEE_TCYB.pdf) / [`Cover_Letter_IEEE_TNNLS.pdf`](submission/Cover_Letter_IEEE_TNNLS.pdf) / [`Cover_Letter_Information_Fusion.pdf`](submission/Cover_Letter_Information_Fusion.pdf) / [`Highlights_Elsevier.pdf`](submission/Highlights_Elsevier.pdf) / [`Declaration_of_Interest_Elsevier.pdf`](submission/Declaration_of_Interest_Elsevier.pdf)  
> - **一键填署名自动化脚本**：[`submission/author_profile.template.json`](submission/author_profile.template.json) + [`src/apply_author_info.py`](src/apply_author_info.py)

---

## 一、投前 1 分钟一键替换个人实名信息（推荐流程）

**方法 A（推荐，一条命令自动替换全部文件并重编全部 PDF）：**
1. 可先用模板干跑预检全部 9 个目标文件（不改盘上文件）：
   ```sh
   python3 -B src/apply_author_info.py --profile submission/author_profile.template.json --dry-run
   ```
2. 复制模板文件并填写真实个人信息：
   ```sh
   cp submission/author_profile.template.json submission/author_profile.json
   ```
   只需修改里面的真实姓名、院系/学校/邮编、邮箱、ORCID 与基金说明（提交前注意勿将含个人邮箱的 `author_profile.json` 误推送或按需清理）。
3. 运行一键写入 + 全套编译与一致性验收命令（可先加 `--dry-run` 预检）：
   ```sh
   python3 -B src/apply_author_info.py --profile submission/author_profile.json --build
   git add -A && git commit -m "chore: populate author and affiliation metadata" && git push origin main
   ```

**方法 B（手工检索 `TODO(PERSONAL_INFO)`）：**
全局检索 `TODO(PERSONAL_INFO)` 亦可定位所有占位，对应文件包括 [`manuscript/main.tex`](manuscript/main.tex)、[`manuscript/supplementary.tex`](manuscript/supplementary.tex)、[`CITATION.cff`](CITATION.cff) 与 [`submission/`](submission/) 内的声明及 Cover Letter 源码。

改完上述信息后，[`submission/IEEE_LaTeX_Source_Submission.zip`](submission/) 会由 `src/build_submission_bundle.py` 自动刷新（含 `main.tex`、`supplementary.tex`、`references.bib`、全部图/表，直接传 ScholarOne TeX Source 包即可）。

> **投稿前本地终验与 CI 门禁说明**：
> - **重建并校验源码压缩包**：投稿前务必在本地依次运行 `python3 -B src/build_submission_bundle.py` 与 `python3 -B src/verify_paper.py`。当磁盘存在 `submission/IEEE_LaTeX_Source_Submission.zip` 时，`verify_paper.py` 会自动核验必须条目（`main.tex`、`supplementary.tex`、`references.bib`、`tables/p2_stab2_multiview_datasets.tex`）、确认其与 `manuscript/main.tex` 及 `manuscript/supplementary.tex` 字节完全一致、清除任何历史遗留/已排除基准文件，并核查全部 7 份 `.log` 文件零警告/零报错。
> - **GitHub Actions CI（[`.github/workflows/ci.yml`](.github/workflows/ci.yml)）**：每次向 `main` 推送或发起 PR 时会在 `ubuntu-latest`（Python 3.12 + CPU PyTorch）自动执行 `python -B tests/smoke_test.py` 与 `python -B src/verify_paper.py`。在无 gitignored `.log`/`.zip` 构建产物的全新克隆中，`verify_paper.py` 会自动进入 CI-clone 模式，继续强制校对 PDF SHA-256、精确页数（正文 `9` 页 / 补充材料 `6` 页）、全部 CSV 指标及独立性/纯净度守卫。

---

## 二、分层期刊投递策略与研究定位区隔

| 优先级 | 目标期刊 | 定位与适配度 | 模板 / 页数限制 | 初审与送审要点 |
|---|---|---|---|---|
| **首选主冲 (1st)** | ***IEEE Transactions on Cybernetics* (TCYB)** | 控制论 + 多智能体/网络化谱聚类最对口顶刊，长期青睐“闭环反馈 + 严格收敛/ISS 界 + 大规模图聚类” | `IEEEtran` 双栏；常规论文一般 10–12 页免超页费（当前 **9 页**，余量充裕） | 重点把 Eq. (7) ISS + Davis–Kahan 界、`Prop. 1` 零近似二分图等价、以及 `536` 点 $(K_p,K_i,\delta_{\mathrm{dz}})$ 相图放在 Cover Letter 首推亮点 |
| **同档主冲 (2nd)** | ***IEEE Transactions on Neural Networks and Learning Systems* (TNNLS)** | 覆盖神经网络与流形/图表示学习，对比基线含 `Attention-MOAE` / `Subtype-GAN` 等深度多模态模型 | `IEEEtran` 双栏；通常 10–12 页（当前 **9 页**可直接送） | 强调 `CL-VSSC` 为何能以正交闭环限制单细胞 ADT 故障跌幅（`-13.2%` vs `Subtype-GAN -60.8%`）、压紧 `scRNA` 故障（`0.060` vs `Attention-MOAE 0.331`）与实现 `300k` 扩展线性内存 |
| **稳妥备选 (3rd)** | ***IEEE TSMC: Systems*** | 偏重系统级容错与多传感器信息融合，极其看重传感器故障阶跃响应与自愈时间 | `IEEEtran` 双栏；无模板改造成本 | 突出 `1,560` 次跨视图传感器压测、BIBO 抗饱和以及 `N=200k` 7 步阶跃故障自愈 |
| **跨社备选 (4th)** | ***Information Fusion* (Elsevier)** | 多源异构信息融合顶刊 | 需由 `IEEEtran` 切换为 `elsarticle` 模板，并附上 `SUBMISSION_GUIDE` 与 `DECLARATIONS_AND_METADATA.md` 第 5 节的 5 条 `Highlights`（每条 `<=85` 字符） | 重点突出多视图可信融合、死区权衡边界与主视角可观性上限分析 |

### 独立研究边界与主题区隔说明
1. **完全独立自主立意与基准隔离**：Paper 2（`CL-VSSC` / `CL-VSSC-Anchor`）直接从已公开发表的经典 Stiefel 流形分离（Edelman et al., 1998; JIVE, 2013）与在线反馈优化 OFO（Hauswirth et al., *Annual Reviews in Control* 2024）文献出发，在 `UCI-HAR`/`UCI-mfeat`/`Caltech101-7`/`BBC4view`/`Prokaryotic`/`MSRC-v1`/`3Sources`/`Yale` 八个公开多视图基准（$N=8{,}201$）及 NeurIPS `GSE194122` 单细胞图谱上独立验证“多视图谱聚类在线扰动失稳与 $\mathcal{O}(n^3)$ 规模瓶颈”，零共享任何伴随稿件样本或评价表，**可作为独立长文直接投向 *IEEE TCYB* / *IEEE TNNLS***。
2. **明确的技术主题边界**：Paper 2 聚焦“无监督多视图聚类的双闭环 PI 加权与谱间隙调控”，不涉及伴随工作中的其他控制对象与观测器结构，天然错开审稿池与研究主题。

---

## 三、高频审稿质疑预判与直接回复口径

1. **Q：你们和传统图聚类（`CLR`、`MVGL`、`MCGC`）或深度融合（`Attention-MOAE`、`Subtype-GAN`）的本质理论区别是什么？**  
   - *口径*：`CLR`/`MVGL`/`MCGC` 仅用开环逆图差异 heuristic 加权、缺少积分记忆与特征间隙闭环调控，且需 $\mathcal{O}(n^3)$ 稠密分解；深度编码器在干净单细胞表现更优，但在多视图重扰下易大幅失真（如 `Subtype-GAN` 在 ADT 故障跌 `-60.8%`、四基准重故障 GT ARI 跌至 `0.247`，`Attention-MOAE` 在四基准重故障遗留 `0.247` 权重、scRNA 故障遗留 `0.331` 权重；对比基线均采用同运行时 PyTorch 统一适配实现）。本工作从 Stiefel 流形优化与 OFO 视角出发，首次统一“正交植物 + 对偶 Ky Fan 间隙执行器 + 抗饱和阻尼 PI 单纯形控制 + 无近似 $m\times m$ 二分图 Gram 等价”，并提供严格 BIBO、局部 ISS 与 Davis–Kahan 界。
2. **Q：你们在 `BMMC` 干净单细胞与 ADT 故障绝对 ARI（`0.169`）为何低于尺度修正后的 `Attention-MOAE`（`0.223`）和 `Subtype-GAN` 干净基线，如何自圆其说？**  
   - *口径*：这是正交线性 Stiefel 约束带来的“标称非线性自由度 vs. 双向闭环可控性”帕累托权衡（已在第 V-C 与第 VI 节直面讨论）。尺度归一化后的 `Attention-MOAE` 干净基准高（`0.65–0.70 NMI`）且在 ADT 故障时也能衰减到 `w_ADT=0.198` 保持 `0.223 ARI`；但在反方向 scRNA 故障下 `Attention-MOAE` 仍留给故障通道 `0.331` 权重，而 `CL-VSSC-Anchor` 双向精准压紧至 `0.060–0.069` 并把 ADT 故障相对跌幅限制在仅 `-13.2%`（显著优于 `DZ-PI` 和 `w/o FB` 的 `0.500 / 0.123` 锁死，后者 $q=3.26\times 10^{-4}$），且具有线性内存与可计算界。
3. **Q：多视图重故障测试中 `Null-SNR PI`、`Smooth PI` 与 `DZ-PI` 为何呈现分工？如何解释 `Prokaryotic`（$d_2=3$）与可观性边界？**  
   - *口径*：在 `BBC4view`、`MSRC-v1`、`3Sources`、`Yale` 的 `1,560` 次跨视图压测中，`Null-SNR PI` 与 `Smooth PI` 将损坏通道权重分别压到 **`0.009` 与 `0.020`**（`36/36` 全胜，BH-FDR $q=1.46\times 10^{-11}$），而 `DZ-PI`（$\delta_{\mathrm{dz}}=0.14$）在 3–5 视图温和失衡下保留互补从属信息，取得全部 10 组配置最高外部 **GT ARI `0.544`**（全胜 9/9 基线，$q \le 0.012$）。反之，在双视图 $N=200\text{k}$ CITE-seq 阶跃故障下，`DZ-PI` 因误差落入死区卡死在 `0.500`，零死区控制则在 7 步完成自愈；而 `Prokaryotic` 第二视角（Genome $d_2=3 < r_v=6$）触及私有子空间秩饱和边界（$U^{(v)}Q^{(v)}$ 张满整视角的低维空间），已在第 VI 节如实披露。
4. **Q：为什么 `GSE194122-Expanded`（`150k–300k`）采用了扩展抽样？**  
   - *口径*：已如实标注 `90,261` 为实测真实全量细胞，超出 `90.3k` 的部分在正文和 `Fig. 6(c)` 用虚线明确标为 `Expanded 150k–300k`（基于均匀有放回自举重采样叠加特征维 $\mathcal{N}(0, 0.05\sigma_j)$ 扰动，仅用于验证硬件 $\mathcal{O}(N^{0.996})$ 显存线性扩展与 $N=200\text{k}$ 中途阶跃故障自愈收敛速度，不把扩增样本当作生物学准确度结论）。
5. **Q：Propositions 1–3 的理论上界在有限样本下是否流于空泛（vacuous），单细胞多模态容错增益是否具备严格配对统计显著性？**  
   - *口径*：已在补充材料 Section S2-D（Fig. S1 & Table S-V）补齐可复现数值紧致性审计与完整 Wilcoxon/BH-FDR 检验：`96` 组 bipartite 图审计确认 `FP64` 下 Prop. 1 最大特征值误差仅 `2.86×10^-15`；`175` 组 $c=4$ 多扰动轨迹全部满足非空洞经验 Davis–Kahan 上界（$B_{\mathrm{DK,proj}}, B_{\mathrm{DK},2} < \sqrt{c}=2.0$，`Smooth PI` 稳态对数权重比拟合 `MAE=0.0017`，`σ=4.0` 下 $\|\sin\Theta\|_F=0.0282 \le B_{\mathrm{DK,proj}}=0.0629 \le B_{\mathrm{DK},2}=1.030 \le B_{\mathrm{Prop3,CF}}=1.0486$），采用精确单纯形身份界 $w_b^*\le r_b/(1+r_b)$ 后，保守闭式 Eq. (7) 在 `160/175` 轨迹（四大闭环控制器全 $\sigma\in[0,4]$ 共 `140/140` 轨迹）严格小于 `2.0`（无反馈在 $\sigma\ge 2$ 转为 `2.190–4.756` 空泛）。单细胞方面，`BMMC-10k` 双向故障在 `12/12` 次配对显著压低 `Seurat-WNN`/`DZ-PI`/`w/o FB` 故障权重（BH-FDR `q=3.26×10^-4`；对同尺度 `Attention-MOAE` `6/12`, `q=0.088`），池化 `10k+200k` `8` 组 ADT 故障 `8/8` 全胜（`p=3.91×10^-3`），独立 `10` 种子 `NVIDIA L4` $N=200{,}000$ 审计全 `24` 组配对均 `10/10` 全胜（`p=q=9.77×10^-4`，实测在 `10/10` 种子压低 $\|L-L^*\|_2$ 与 $\|\sin\Theta_{45}\|_F$；并诚实说明 $c=45$ 下 $\Delta\lambda_{45}^*\approx 0.0023 \ll \Delta_2 \approx 0.63$ 导致经典 Weyl 先验间隙条件 `0/50` 不成立，因此 `200k` 验证经验子空间收敛、严格 Weyl 紧致性由 $c=4$ 基准承担）。
