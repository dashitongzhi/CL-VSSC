# Paper 2 — CL-VSSC: Closed-Loop Proportional–Integral Feedback & Linear-Time Bipartite Spectral Control

Standalone 9-page IEEE Transactions manuscript (100% self-contained control-theoretic & systems paper), complete A100 v2 + L4 v3 + A100-80GB v4 experimental bundles, Colab benchmark notebook, figure/table generator, and Chinese mastery / SJTU 816 defense guide.

- **Target Venues**: *IEEE Transactions on Cybernetics (TCYB)*, *IEEE Transactions on Neural Networks and Learning Systems (TNNLS)*, *IEEE TSMC: Systems*, or *Information Fusion*
- **Public GitHub Repository**: [https://github.com/dashitongzhi/CL-VSSC](https://github.com/dashitongzhi/CL-VSSC)
- **Compiled Manuscript (9 pages) & Supplementary (6 pages)**: [CL-VSSC_ClosedLoop_Control_IEEE.pdf](CL-VSSC_ClosedLoop_Control_IEEE.pdf) (SHA-256 identical to [manuscript/main.pdf](manuscript/main.pdf)), [CL-VSSC_Supplementary_IEEE.pdf](CL-VSSC_Supplementary_IEEE.pdf) (6 pages: Fig. S1, Tables S-I–S-V, and expanded proofs; SHA-256 identical to [manuscript/supplementary.pdf](manuscript/supplementary.pdf))
- **TeX Source & References (30 verified entries)**: [manuscript/main.tex](manuscript/main.tex), [manuscript/supplementary.tex](manuscript/supplementary.tex), [manuscript/references.bib](manuscript/references.bib)
- **Turnkey Submission Kit**: [SUBMISSION_GUIDE.md](SUBMISSION_GUIDE.md), Graphical Abstract ([PDF](submission/Graphical_Abstract.pdf) / [PNG](submission/Graphical_Abstract.png)), PDF Cover Letters ([IEEE TCYB](submission/Cover_Letter_IEEE_TCYB.pdf), [IEEE TNNLS](submission/Cover_Letter_IEEE_TNNLS.pdf), [Information Fusion](submission/Cover_Letter_Information_Fusion.pdf)), [Elsevier Highlights](submission/Highlights_Elsevier.pdf), [DECLARATIONS_AND_METADATA.md](submission/DECLARATIONS_AND_METADATA.md), and 1-command stamper [`src/apply_author_info.py`](src/apply_author_info.py)
- **Control & SJTU 816 Chinese Study Guide**: [STUDY_GUIDE_CN.md](STUDY_GUIDE_CN.md)

---

## Folder Contents

- `CL-VSSC_ClosedLoop_Control_IEEE.pdf`: Publication-ready 9-page `IEEEtran` manuscript (7 main display equations + 3 formal propositions with proofs in Appendix A, 6 figures, 3 tables).
- `manuscript/`: Self-contained zero-warning `IEEEtran` source (`main.tex`, `supplementary.tex`, `references.bib`, generated `figures/p2_fig1..6.pdf` + `p2_sfig1_iss_dk_tightness.pdf`, `tables/p2_tab1..3.tex` + `p2_stab1..5.tex`).
- `results_v2/`: `9` verified NVIDIA A100-SXM4-40GB CSV/JSON files (`tcga_benchmark_v2.csv`, `fault_tolerance_v2.csv`, `diagnostics_trajectories_v2.json`, `singlecell_benchmark_v2.csv`, `sc_fault_v2.csv`, `scalability_v2.csv`, etc.).
- `results_v3/`: `11` verified NVIDIA L4 CSV/JSON files (`tcga_null_snr_v3.csv`, `fault_null_snr_v3.csv`, `sc_local_pi_v3.csv`, `sc_fault_local_pi_v3.csv`, `sc_scale_local_pi_v3.csv`, `sensitivity_{pi_grid,mu,anchors}_v3.csv`, etc.).
- `results_v4/`: `12` verified CSV/JSON files (`pi_stability_phase_v4.csv`, `pi_phase_trajectories_v4.json`, `scale_200k_v4.csv`, `fault_self_healing_200k_v4.csv`, `fault_self_healing_200k_traj_v4.json`, `v4_env.json`, `prop_1_gram_exactness_v4.csv`, `prop_bound_tightness_v4.csv`, `prop_bound_summary_v4.json`, `sc_statistical_rigor_v4.csv`, `gpu_200k_multiseed_tightness_v5.csv`, `v5_l4_env.json`).
- `colab_cl_vssc_benchmark.ipynb`: Self-contained 7-cell Colab A100/L4 reproduction notebook (automatically mounts Google Drive in Colab and syncs `results_v2/`, `results_v3/`, `.npz` weights/embeddings, zip bundles, and run manifests into `MyDrive/Paper/Paper2_CL-VSSC_ClosedLoop_Control/`).
- `src/`: Closed-loop solvers (`cl_vssc.py`), baselines (`baselines.py`), TCGA/CITE-seq benchmark runners (`run_v2_tcga_suite.py`, `run_v2_singlecell_suite.py`, `run_v3_upgrades.py`, `run_v4_a100_control_upgrades.py`), Propositions 1–3 tightness & standalone 10-seed CUDA $N=200\text{k}$ L4 runners (`run_v5_rigor_diagnostics.py`, `run_v5_l4_200k_multiseed.py`), figure/table generator (`make_assets.py`), submission compiler (`build_submission_bundle.py`), and consistency checker (`verify_paper.py`).
- `tests/smoke_test.py`: Offline regression verification suite.

---

## Core Experimental Highlights (`results_v2/` + `results_v3/`)

1. **Nominal Controller Ablations & Surrogate-Energy Monitor (`Table I`, `Fig. 2`)**:
   - Establishing nominal clean-regime baselines prior to fault stress, `Smooth PI` ($\delta_{\mathrm{dz}}=0$) improves nominal stratification (`5/10` cohorts, median `1.248`, Silhouette `0.509`) and fault rejection (`0.012`) over `DZ-PI` (`4/10`, median `0.845`, `0.024`) and eliminates `P-only` steady-state offset (`BIC mRNA 0.011` vs `0.031`) and `w/o Feedback` leakage (`0.333`).
   - Surrogate energy $\mathcal{V}(t)$ achieves net descent ($\mathcal{V}(T) < \mathcal{V}(0)$) after warmup in `9/10` clean TCGA cohorts (`OV` flat at `+0.004`), and dual warmup release opens BIC eigengap `6.70x` (`0.0082 -> 0.0550`).
   - `Null-SNR PI` highlights the robustness-nominal Pareto trade-off: boosts clean Silhouette (`0.516`) and extreme fault rejection, at `3/10` clean survival significance (`0.882` median) due to attenuated low-dimensional miRNA weights.
2. **Three-Modality Sensor-Fault Tolerance (`1,560` Stress Runs, `Table II`, `Fig. 3`)**:
   - Under $\sigma=4.0$ ($60\%$ dropout), `Smooth PI` holds mean corrupted weight to **`0.012`** (vs `0.190` MCGC, `0.264` Seurat-WNN, `0.306` Attention-MOAE; `36/36` wins, one-sided paired Wilcoxon BH-FDR `q = 1.46e-11` vs. every weighted baseline). `Null-SNR PI` tightens suppression nearly `7x` to **`0.002`** (`0.001 / 0.003 / 0.001`) and lifts fault retention ARI `+0.103` (`0.484 -> 0.587`, leading all `10` configurations across $\sigma=2.0$ and $\sigma=4.0$; BH-FDR `q <= 0.0174` vs. all `9/9` baselines at $\sigma=4.0$, and `0.796` ARI / `q <= 6.19e-4` vs. all `9/9` competitors on mRNA+miRNA faults). All competing baselines (`Seurat-WNN`, `Attention-MOAE`, `Subtype-GAN`, `LMVSC`, SNF, NEMO, MCGC) use unified self-contained PyTorch adaptations for controlled single-runtime stress testing.
3. **90,261-Cell NeurIPS `GSE194122` CITE-seq & Linear Scaling (`Table III`, `Fig. 4`)**:
   - **Gram Equivalence (Prop. 1)**: Cuts 10k-cell A100 runtime **`20.3x`** (`4.60 s` vs `93.58 s` Dense) and VRAM **`13.3x`** (`603 MB` vs `8,002 MB`), processing all **`90,261` cells** in `16.57 s` (`5,295 MB`).
   - **Double-Centered Anchor-Local PI**: Eliminates global integral drift and boosts clean BMMC ARI in `9/12` paired runs (`p = 0.032` Wilcoxon; `BMMC-10k` ARI `0.201 -> 0.218`, ACC `0.308 -> 0.316`; `BMMC-30k` ARI `0.212 -> 0.222`) at `21.71 s` (`5,434 MB` L4 VRAM, `+2.6%` overhead).
   - **Bidirectional CITE-seq Fault Robustness**: At $\sigma=3.0$, `50%` dropout on `BMMC-10k` ADT, `CL-VSSC-Anchor` suppresses ADT weight (`0.317`; `Null-SNR 0.294`, `Local+Null 0.299`) and limits relative ARI drop to `-13.2%` (`0.195 -> 0.169`, above `LMVSC 0.162`, `Seurat-WNN 0.155`, and `DZ-PI`/`w/o FB 0.123` where dead-zone stalls at `w_ADT=0.500`), whereas `Subtype-GAN` drops `-60.8%` (`0.457 -> 0.179`) and equal-norm `Attention-MOAE` retains `0.223` (`-21.5%`, `w_ADT=0.198`). Under reverse `scRNA` $\sigma=3.0$ corruption, `CL-VSSC-Anchor` (`w_RNA=0.069`, `ARI=0.213`) and `Null-SNR` (`0.060`, `0.208`) reject RNA ~`5x` harder than `Attention-MOAE` (`0.331`, `0.267`).
4. **Control-Gain Pareto Sweeps (`Fig. 5`)**: Verifies Proposition 2–3 across $(\kappa_I \times \tau)$ (`fault ARI` up to `0.597` BIC / `0.990` KIRC), monotonic Silhouette (`BIC 0.4386->0.4765`) across $\mu_{\max}\in[0,0.24]$, and linear scaling across $m\in[128,768]$.
5. **A100-80GB PI Stability Phase Diagram & 200k–300k Fault Self-Healing (`results_v4/`, `Fig. 6`)**:
   - **536-Point $(K_p, K_i, \delta_{\mathrm{dz}})$ Phase Map**: Separates `Under-Actuated`, `Convergent` (`30/121` BIC, `15/121` KIRC; default $K_p=1.5,\kappa_I=0.35$ settles in `4–5` steps), `Oscillatory`, and `Collapse / Unstable` ($\Delta\mathcal{V}>0$ or single-view lock-in), showing $\delta_{\mathrm{dz}} \in [0, 0.25]$ shrinks Collapse (`56 -> 31 -> 1 -> 0` over the common 98-point grid) while widening Under-Actuated stalling (`13 -> 21`).
   - **10k–300k Linear Scaling & $N=200\text{k}$ Step-Fault Self-Healing**: Scales from real `GSE194122` (`90,261`) to `GSE194122-Expanded` (`300,000` cells via uniform bootstrap resampling with replacement plus feature-wise $\mathcal{N}(0, 0.05\sigma_j)$ jitter, `53.56 s` Smooth PI / `52.98 s` Local PI, `17.55–18.04 GB` VRAM, $\mathcal{O}(N^{0.9955})$ VRAM); at $N=200,000$, recovers $90\%$ from a mid-stream $t=10$ ADT step fault within `7` iterations (`3.82 s` Smooth PI, `5.20 s` Null-SNR ARI `0.195`, `6.03 s` Local PI ARI `0.203`), while `DZ-PI` stalls at `0.500` (`0.136` ARI).

6. **Propositions 1–3 Numerical Tightness & Multi-Scale CITE-seq Significance (`results_v4/`, `Fig. S1`, `Table S-V`)**:
   - **Prop. 1 Exact Gram Check (`prop_1_gram_exactness_v4.csv`)**: Across `96` bipartite graphs ($n\in[500,4000], m\in[64,384]$), `FP64` max eigenvalue error is `2.86e-15` (`\|\sin\Theta\|_F <= 4.14e-13`, cut identity err `<= 9.77e-15`).
   - **Props. 2–3 ISS & Davis–Kahan Hierarchy (`prop_bound_tightness_v4.csv`)**: Across `175` trajectories ($\Delta\lambda_c^*=0.707$, $\sqrt{c}=2.0$), `Smooth PI` matches Prop. 2's exponential law to `0.0017` MAE ($\sigma\ge 1$), `175/175` runs satisfy non-vacuous empirical Davis–Kahan bounds ($B_{\mathrm{DK,proj}}, B_{\mathrm{DK},2} < 2.0$), and with the exact simplex identity $w_b^* \le r_b/(1+r_b)$, conservative closed-form Eq. (7) $B_{\mathrm{Prop3,CF}} < 2.0$ holds in `160/175` runs (`140/140` across all 4 feedback controllers across $\sigma \in [0, 4]$ vs. `20/35` for `w/o Feedback`; at $\sigma=4.0$, `Smooth PI` $\|\sin\Theta(F^*,F)\|_F=0.0282 \le B_{\mathrm{DK,proj}}=0.0629 \le B_{\mathrm{DK},2}=1.030 \le B_{\mathrm{Prop3,CF}}=1.0486$, whereas `w/o Feedback` turns vacuous at `4.756`).
   - **CITE-seq Paired Wilcoxon Ledger (`sc_statistical_rigor_v4.csv` + `gpu_200k_multiseed_tightness_v5.csv`)**: On `BMMC-10k` bidirectional faults ($n=12$), `CL-VSSC-Anchor` suppresses corrupted weights below `Seurat-WNN`, `DZ-PI`, and `w/o FB` (`12/12` wins, BH-FDR `q = 3.26e-4`; `6/12` vs `Attention-MOAE`, `q = 0.0881`), outperforms `DZ-PI`/`w/o FB` on worst-case modality ARI (`0.167 +- 0.010`, `6/6` wins, `p = 0.0156`; vs `0/6` against nonlinear `Attention-MOAE`/`Subtype-GAN`), and wins `8/8` pooled `10k+200k` ADT fault runs (`p = q = 3.91e-3`). Standalone `10`-seed `NVIDIA L4` (`torch 2.14.1+cu130`, `<= 10.91 GB` VRAM) $N=200\text{k}$ step-fault verification confirms `7`-iteration (`3.54–3.72 s`) recovery across all `10/10` seeds (`Smooth PI` ARI `0.188 +- 0.009`, `Null-SNR PI` `w_ADT = 0.255 +- 0.007` & `dL_2 = 0.630`, `Local PI` $\|\sin\Theta_{45}\|_F = 5.853`), winning `10/10` across all `24` paired Wilcoxon tests ($p = q = 9.77\times 10^{-4}$); at $c=45$ ($\Delta\lambda_{45}^*\approx 0.0023 \ll \Delta_2 \approx 0.63$), classical a-priori Weyl bounds are not met (`0/50`), so `200k` validates empirical subspace containment while non-vacuous Weyl tightness is verified at $c=4$.

---

## Local Build & Verification

Run inside this folder with Python 3.12 (`numpy`, `pandas`, `scipy`, `torch`, `scikit-learn`, `lifelines`, `matplotlib`, `pypdf`, plus `tectonic`; `build_submission_bundle.py` configures Homebrew `DYLD_LIBRARY_PATH` and compiles `main.tex`, `supplementary.tex`, all 5 `submission/*.tex` files, root PDFs, and `IEEE_LaTeX_Source_Submission.zip` with zero warnings):

```sh
python3 -B src/make_assets.py
python3 -B src/build_submission_bundle.py
python3 -B tests/smoke_test.py
python3 -B src/verify_paper.py
```

---

## Publication Ethics & Standalone Originality

- **100% Standalone Formulation**: Derived directly from Stiefel-manifold orthogonal variable separation and Online Feedback Optimization (OFO) for online multi-view disturbance rejection and large-scale spectral stability, with zero reliance on unpublished manuscripts.
- **No Simultaneous or Duplicate Submission**: Never duplicate figures, tables, or overlapping formulations across other submissions; all reported results strictly trace back to `results_v2/`, `results_v3/`, and `results_v4/`.
