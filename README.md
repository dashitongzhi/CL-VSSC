# Paper 2 — CL-VSSC: Closed-Loop Proportional–Integral Feedback & Linear-Time Bipartite Spectral Control

Standalone 9-page IEEE Transactions manuscript (100% self-contained control-theoretic & systems paper), complete Apple M1 Pro multi-view + NVIDIA A100/L4 CITE-seq v2--v4 experimental bundles, Colab benchmark notebook, figure/table generator, and Chinese mastery / SJTU 816 defense guide.

- **Target Venues**: *IEEE Transactions on Cybernetics (TCYB)*, *IEEE Transactions on Neural Networks and Learning Systems (TNNLS)*, *IEEE TSMC: Systems*, or *Information Fusion*
- **Public GitHub Repository**: [https://github.com/dashitongzhi/CL-VSSC](https://github.com/dashitongzhi/CL-VSSC)
- **Compiled Manuscript (9 pages) & Supplementary (6 pages)**: [CL-VSSC_ClosedLoop_Control_IEEE.pdf](CL-VSSC_ClosedLoop_Control_IEEE.pdf) (SHA-256 identical to [manuscript/main.pdf](manuscript/main.pdf)), [CL-VSSC_Supplementary_IEEE.pdf](CL-VSSC_Supplementary_IEEE.pdf) (6 pages: Fig. S1, Tables S-I–S-V, and expanded proofs; SHA-256 identical to [manuscript/supplementary.pdf](manuscript/supplementary.pdf))
- **TeX Source & References (36 verified entries)**: [manuscript/main.tex](manuscript/main.tex), [manuscript/supplementary.tex](manuscript/supplementary.tex), [manuscript/references.bib](manuscript/references.bib)
- **Turnkey Submission Kit**: [SUBMISSION_GUIDE.md](SUBMISSION_GUIDE.md), Graphical Abstract ([PDF](submission/Graphical_Abstract.pdf) / [PNG](submission/Graphical_Abstract.png)), PDF Cover Letters ([IEEE TCYB](submission/Cover_Letter_IEEE_TCYB.pdf), [IEEE TNNLS](submission/Cover_Letter_IEEE_TNNLS.pdf), [Information Fusion](submission/Cover_Letter_Information_Fusion.pdf)), [Elsevier Highlights](submission/Highlights_Elsevier.pdf), [DECLARATIONS_AND_METADATA.md](submission/DECLARATIONS_AND_METADATA.md), and 1-command stamper [`src/apply_author_info.py`](src/apply_author_info.py)
- **Control & SJTU 816 Chinese Study Guide**: [STUDY_GUIDE_CN.md](STUDY_GUIDE_CN.md)

---

## Folder Contents

- `CL-VSSC_ClosedLoop_Control_IEEE.pdf`: Publication-ready 9-page `IEEEtran` manuscript (7 main display equations + 3 formal propositions with proofs in Appendix A, 6 figures, 3 tables).
- `manuscript/`: Self-contained zero-warning `IEEEtran` source (`main.tex`, `supplementary.tex`, `references.bib`, generated `figures/p2_fig1..6.pdf` + `p2_sfig1_iss_dk_tightness.pdf`, `tables/p2_tab1..3.tex` + `p2_stab1..5.tex`).
- `results_v2/`: `9` verified CSV/JSON files (multi-view Pillar A on Apple M1 Pro CPU + CITE-seq Pillar B on NVIDIA A100-SXM4-40GB: `dataset_summary_v2.csv`, `multiview_benchmark_v2.csv`, `k_sensitivity_v2.csv`, `fault_tolerance_v2.csv`, `diagnostics_trajectories_v2.json`, `singlecell_benchmark_v2.csv`, `sc_fault_v2.csv`, `scalability_v2.csv`, `environment_v2.json`).
- `results_v3/`: `11` verified CSV/JSON files (`multiview_null_snr_v3.csv`, `fault_null_snr_v3.csv`, `traj_null_snr_v3.json`, `k_sens_null_snr_v3.csv`, `sc_local_pi_v3.csv`, `sc_fault_local_pi_v3.csv`, `sc_scale_local_pi_v3.csv`, `sensitivity_{pi_grid,mu,anchors}_v3.csv`, `v3_env.json`).
- `results_v4/`: `12` verified CSV/JSON files (`pi_stability_phase_v4.csv`, `pi_phase_trajectories_v4.json`, `scale_200k_v4.csv`, `fault_self_healing_200k_v4.csv`, `fault_self_healing_200k_traj_v4.json`, `v4_env.json`, `prop_1_gram_exactness_v4.csv`, `prop_bound_tightness_v4.csv`, `prop_bound_summary_v4.json`, `sc_statistical_rigor_v4.csv`, `gpu_200k_multiseed_tightness_v5.csv`, `v5_l4_env.json`).
- `colab_cl_vssc_benchmark.ipynb`: Self-contained 7-cell reproduction notebook mirroring `src/cl_vssc.py`, `src/baselines.py`, and `src/multiview_loader.py`.
- `src/`: Closed-loop solvers (`cl_vssc.py`), baselines (`baselines.py`), multi-view & CITE-seq data/benchmark runners (`multiview_loader.py`, `run_v2_multiview_suite.py`, `run_v2_singlecell_suite.py`, `run_v3_upgrades.py`, `run_v4_a100_control_upgrades.py`), Propositions 1–3 tightness & standalone 10-seed CUDA $N=200\text{k}$ L4 runners (`run_v5_rigor_diagnostics.py`, `run_v5_l4_200k_multiseed.py`), figure/table generator (`make_assets.py`), submission compiler (`build_submission_bundle.py`), and consistency checker (`verify_paper.py`).
- `tests/smoke_test.py`: Offline regression verification suite.
- `.github/workflows/ci.yml`: Automated GitHub Actions CI (`ubuntu-latest`, Python 3.12, CPU PyTorch wheel) running `tests/smoke_test.py` and `src/verify_paper.py` on every push and pull request to `main`.

---

## Core Experimental Highlights (`results_v2/` + `results_v3/`)

1. **Nominal Controller Ablations & Surrogate-Energy Monitor (`Table I`, `Fig. 2`)**:
   - Across `8` public multi-view benchmarks (`N = 8,201`: `UCI-HAR`, `UCI-mfeat`, `Caltech101-7`, `BBC4view`, `Prokaryotic`, `MSRC-v1`, `3Sources`, `Yale`), `CL-VSSC (DZ-PI)` achieves top clean NMI (**`0.609`**, `0.494` ARI, `0.659` ACC, `0.573` Silhouette), closely trailing open-loop `NEMO` on ARI/ACC (`0.502` / `0.673`, `1.29 s`); dual spectral control widens Silhouette from `0.529` (`w/o SpecCtrl`) to `0.559–0.573`.
   - Surrogate energy $\mathcal{V}(t)/\mathcal{V}(0)$ achieves net reduction in `6/8` clean benchmarks and monotonic decay after $t=15$ warmup in all `8/8` datasets, while dual warmup release expands the `UCI-mfeat` eigengap **`5.82x`** (`0.0135 -> 0.0784`).
   - Under `BBC4view` View 1 corruption ($\sigma=4.0$), `Null-SNR PI` (`0.005`) and `Smooth PI` (`0.025`) eliminate `P-only` offset (`0.048`), `DZ-PI` stalling (`0.060`), and open-loop leakage (`0.250`); in clean regimes, `Null-SNR PI` trades slight clean ARI (`0.470` vs `0.484` Smooth PI / `0.494` DZ-PI) for extreme fault rejection.
2. **Cross-View Sensor-Fault Tolerance (`1,560` Stress Runs, `Table II`, `Fig. 3`)**:
   - Across `BBC4view`, `MSRC-v1`, `3Sources`, and `Yale` at $\sigma=4.0$ ($60\%$ dropout, `n=36`), `Null-SNR PI` crushes faulty weights to **`0.009`** and `Smooth PI` holds **`0.020`** (`36/36` paired wins, `9.7x–30.3x` tighter than `MCGC 0.195`, `Seurat-WNN 0.236`, `Attention-MOAE 0.247`, and `w/o Feedback 0.279`; one-sided paired Wilcoxon BH-FDR `q = 1.46e-11`).
   - On external ground-truth accuracy, `CL-VSSC (DZ-PI)` leads `GT ARI` across every stress level (**`0.544`** at $\sigma=4.0$, `0.539` at $\sigma=2.0$, `0.543` pooled $\sigma>0$), statistically outperforming all `9/9` competitors (`q <= 0.012` at $\sigma=4.0$; `q <= 2.31e-4` at $\sigma \in \{2,4\}$). On self-retention ARI (`clean_retention_ari`), `Null-SNR PI` (`0.806`) beats `7/9` baselines (`q <= 8.95e-3`), while `MCGC` (`0.842`) exhibits view-collapse bias with lower ground-truth fidelity (`0.490` GT ARI). All competing baselines (`Seurat-WNN`, `Attention-MOAE`, `Subtype-GAN`, `LMVSC`, SNF, NEMO, MCGC) use unified self-contained PyTorch adaptations.
3. **90,261-Cell NeurIPS `GSE194122` CITE-seq & Linear Scaling (`Table III`, `Fig. 4`)**:
   - **Gram Equivalence (Prop. 1)**: Cuts 10k-cell A100 runtime **`20.3x`** (`4.60 s` vs `93.58 s` Dense) and VRAM **`13.3x`** (`603 MB` vs `8,002 MB`), processing all **`90,261` cells** in `16.57 s` (`5,295 MB`).
   - **Double-Centered Anchor-Local PI**: Eliminates global integral drift and boosts clean BMMC ARI in `9/12` paired runs (`p = 0.032` Wilcoxon; `BMMC-10k` ARI `0.201 -> 0.218`, ACC `0.308 -> 0.316`; `BMMC-30k` ARI `0.212 -> 0.222`) at `21.71 s` (`5,434 MB` L4 VRAM, `+2.6%` overhead).
   - **Bidirectional CITE-seq Fault Robustness**: At $\sigma=3.0$, `50%` dropout on `BMMC-10k` ADT, `CL-VSSC-Anchor` suppresses ADT weight (`0.317`; `Null-SNR 0.294`, `Local+Null 0.299`) and limits relative ARI drop to `-13.2%` (`0.195 -> 0.169`, above `LMVSC 0.162`, `Seurat-WNN 0.155`, and `DZ-PI`/`w/o FB 0.123` where dead-zone stalls at `w_ADT=0.500`), whereas `Subtype-GAN` drops `-60.8%` (`0.457 -> 0.179`) and equal-norm `Attention-MOAE` retains `0.223` (`-21.5%`, `w_ADT=0.198`). Under reverse `scRNA` $\sigma=3.0$ corruption, `CL-VSSC-Anchor` (`w_RNA=0.069`, `ARI=0.213`) and `Null-SNR` (`0.060`, `0.208`) reject RNA ~`5x` harder than `Attention-MOAE` (`0.331`, `0.267`).
4. **Control-Gain Pareto Sweeps (`Fig. 5`)**: Verifies Proposition 2–3 across $(\kappa_I \times \tau)$ (`fault retention ARI` `0.831–0.865` on `BBC4view`, `0.686–0.916` on `MSRC-v1`), monotonic Silhouette (`BBC4view 0.4903 -> 0.5239`, `MSRC-v1 0.4485 -> 0.4819`) across $\mu_{\max}\in[0,0.24]$, and monotonic accuracy scaling across $m\in[128,768]$.
5. **PI Stability Phase Diagram & 200k–300k Fault Self-Healing (`results_v4/`, `Fig. 6`)**:
   - **536-Point $(K_p, K_i, \delta_{\mathrm{dz}})$ Phase Map (`BBC4view` & `MSRC-v1`)**: Separates `Under-Actuated`, `Convergent` (`27/121` `BBC4view`, `51/121` `MSRC-v1`; default $K_p=1.5,\kappa_I=0.35$ settles in `4–5` steps), `Oscillatory`, and `Collapse / Unstable` lock-in, showing $\delta_{\mathrm{dz}} \in [0, 0.25]$ eliminates Collapse (`41 -> 0 -> 0 -> 0` over the common 98-point grid) while widening Under-Actuated stalling (`10 -> 11 -> 15 -> 24`).
   - **10k–300k Linear Scaling & $N=200\text{k}$ Step-Fault Self-Healing**: Scales from real `GSE194122` (`90,261`) to `GSE194122-Expanded` (`300,000` cells via uniform bootstrap resampling with replacement plus feature-wise $\mathcal{N}(0, 0.05\sigma_j)$ jitter, `53.56 s` Smooth PI / `52.98 s` Local PI, `17.55–18.04 GB` VRAM, $\mathcal{O}(N^{0.9955})$ VRAM); at $N=200,000$, recovers $90\%$ from a mid-stream $t=10$ ADT step fault within `7` iterations (`3.82 s` Smooth PI, `5.20 s` Null-SNR ARI `0.195`, `6.03 s` Local PI ARI `0.203`), while `DZ-PI` stalls at `0.500` (`0.136` ARI).

6. **Propositions 1–3 Numerical Tightness & Multi-Scale CITE-seq Significance (`results_v4/`, `Fig. S1`, `Table S-V`)**:
   - **Prop. 1 Exact Gram Check (`prop_1_gram_exactness_v4.csv`)**: Across `96` bipartite graphs ($n\in[500,4000], m\in[64,384]$), `FP64` max eigenvalue error is `2.86e-15` (`\|\sin\Theta\|_F <= 4.14e-13`, cut identity err `<= 9.77e-15`).
   - **Props. 2–3 ISS & Davis–Kahan Hierarchy (`prop_bound_tightness_v4.csv`)**: Across `175` trajectories ($\Delta\lambda_c^*=0.707$, $\sqrt{c}=2.0$), `Smooth PI` matches Prop. 2's exponential law to `0.0017` MAE ($\sigma\ge 1$), `175/175` runs satisfy non-vacuous empirical Davis–Kahan bounds ($B_{\mathrm{DK,proj}}, B_{\mathrm{DK},2} < 2.0$), and with the exact simplex identity $w_b^* \le r_b/(1+r_b)$, conservative closed-form Eq. (7) $B_{\mathrm{Prop3,CF}} < 2.0$ holds in `160/175` runs (`140/140` across all 4 feedback controllers across $\sigma \in [0, 4]$ vs. `20/35` for `w/o Feedback`; at $\sigma=4.0$, `Smooth PI` $\|\sin\Theta(F^*,F)\|_F=0.0282 \le B_{\mathrm{DK,proj}}=0.0629 \le B_{\mathrm{DK},2}=1.030 \le B_{\mathrm{Prop3,CF}}=1.0486$, whereas `w/o Feedback` turns vacuous at `4.756`).
   - **CITE-seq Paired Wilcoxon Ledger (`sc_statistical_rigor_v4.csv` + `gpu_200k_multiseed_tightness_v5.csv`)**: On `BMMC-10k` bidirectional faults ($n=12$), `CL-VSSC-Anchor` suppresses corrupted weights below `Seurat-WNN`, `DZ-PI`, and `w/o FB` (`12/12` wins, BH-FDR `q = 3.26e-4`; `6/12` vs `Attention-MOAE`, `q = 0.0881`), outperforms `DZ-PI`/`w/o FB` on worst-case modality ARI (`0.167 +- 0.010`, `6/6` wins, `p = 0.0156`; vs `0/6` against nonlinear `Attention-MOAE`/`Subtype-GAN`), and wins `8/8` pooled `10k+200k` ADT fault runs (`p = q = 3.91e-3`). Standalone `10`-seed `NVIDIA L4` (`torch 2.14.1+cu130`, `<= 10.91 GB` VRAM) $N=200\text{k}$ step-fault verification confirms `7`-iteration (`3.54–3.72 s`) recovery across all `10/10` seeds (`Smooth PI` ARI `0.188 +- 0.009`, `Null-SNR PI` `w_ADT = 0.255 +- 0.007` & `dL_2 = 0.630`, `Local PI` $\|\sin\Theta_{45}\|_F = 5.853`), winning `10/10` across all `24` paired Wilcoxon tests ($p = q = 9.77\times 10^{-4}$); at $c=45$ ($\Delta\lambda_{45}^*\approx 0.0023 \ll \Delta_2 \approx 0.63$), classical a-priori Weyl bounds are not met (`0/50`), so `200k` validates empirical subspace containment while non-vacuous Weyl tightness is verified at $c=4$.

---

## Local Build & Verification

Run inside this folder with Python 3.12 (`numpy`, `pandas`, `scipy`, `torch`, `scikit-learn`, `matplotlib`, `pypdf`, plus `tectonic`; `build_submission_bundle.py` configures Homebrew `DYLD_LIBRARY_PATH` and compiles `main.tex`, `supplementary.tex`, all 5 `submission/*.tex` files, root PDFs, and `IEEE_LaTeX_Source_Submission.zip` with zero warnings):

```sh
python3 -B src/make_assets.py
python3 -B src/build_submission_bundle.py
python3 -B tests/smoke_test.py
python3 -B src/verify_paper.py
```

- **Automated GitHub Actions CI (`.github/workflows/ci.yml`) & CI-Safe `verify_paper.py`**: Every push or pull request to `main` installs CPU dependencies and runs `python -B tests/smoke_test.py` followed by `python -B src/verify_paper.py`. On fresh repository clones where gitignored LaTeX `.log` and `.zip` build artifacts are absent, `src/verify_paper.py` still enforces PDF SHA-256 identity and exact page counts (`9` main pages + `6` supplementary pages), CSV/metric consistency, and standalone cleanliness checks; whenever local `manuscript/*.log` or `submission/*.log` files exist on disk, it also strictly enforces zero warnings/errors.
- **Pre-Submission Source Archive Check**: Always run `python3 -B src/build_submission_bundle.py && python3 -B src/verify_paper.py` locally before uploading to ScholarOne / Editorial Manager. When `submission/IEEE_LaTeX_Source_Submission.zip` exists on disk, `verify_paper.py` inspects the archive to confirm required LaTeX sources (`main.tex`, `supplementary.tex`, `references.bib`, `tables/p2_stab2_multiview_datasets.tex`), exact byte-for-byte parity with `manuscript/main.tex` and `manuscript/supplementary.tex`, and zero legacy/excluded benchmark artifacts.

---

## Publication Ethics & Standalone Originality

- **100% Standalone Formulation**: Derived directly from Stiefel-manifold orthogonal variable separation and Online Feedback Optimization (OFO) for online multi-view disturbance rejection and large-scale spectral stability, with zero reliance on unpublished manuscripts.
- **No Simultaneous or Duplicate Submission**: Never duplicate figures, tables, or overlapping formulations across other submissions; all reported results strictly trace back to `results_v2/`, `results_v3/`, and `results_v4/`.
