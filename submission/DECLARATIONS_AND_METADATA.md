# ScholarOne / Editorial Manager Metadata & Declarations (Ready to Copy-Paste)

---

## 1. Manuscript Metadata

- **Full Title**:
  `Closed-Loop Proportional–Integral Feedback and Linear-Time Bipartite Spectral Control for Fault-Tolerant Multi-Modal Clustering`
- **Short Running Title** (`<= 50` characters):
  `Closed-Loop PI & Bipartite Spectral Control` *(43 chars)*
- **Article Type**: Regular Paper (or Original Research Article)
- **Target Primary Venue**: *IEEE Transactions on Cybernetics*
- **Alternative Venues**: *IEEE Transactions on Neural Networks and Learning Systems*, *IEEE Transactions on Systems, Man, and Cybernetics: Systems*, *Information Fusion*
- **Manuscript Length**: 9 double-column `IEEEtran` pages (within standard 10–12 page regular-paper budget without over-length charges)
- **GitHub Public Repository**: `https://github.com/dashitongzhi/CL-VSSC`

---

## 2. Plain-Text Abstract (ScholarOne `<= 250` Words Compliant)

> Copy-paste verbatim into the submission portal Abstract box (`<= 250` words):

Multi-view representation learning separates shared structure from nuisance variance before spectral clustering. Existing consensus graphs and deep encoders mostly run in open loop: view weights lack partition feedback, eigengaps stay unregulated, and O(n^3) eigendecompositions fail on 10^5-sample cohorts. We formulate multi-view clustering as a discrete-time closed-loop feedback system (CL-VSSC) paired with a linear-time bipartite landmark controller (CL-VSSC-Anchor, O(nm^2+ndr)). An orthogonal Stiefel plant couples with a dual Ky Fan eigengap controller and a damped simplex proportional-integral (PI) controller (Smooth PI, Null-SNR, DZ-PI, and double-centered Anchor-Local PI) under local Input-to-State Stability (ISS) and Davis-Kahan bounds. Across 8 public benchmarks (8,201 samples), DZ-PI leads clean NMI (0.609; 0.494 ARI), and across 1,560 cross-view stress runs (sigma <= 4.0, up to 60% dropout), Null-SNR PI (0.009) and Smooth PI (0.020) cut faulty weights 9.7x-30.3x below baselines (0.195 MCGC, 0.236 Seurat-WNN, 0.247 Attention-MOAE; BH-FDR q=1.46e-11), while DZ-PI tops external GT ARI (0.544 at sigma=4.0, q<=0.012; q<=2.31e-4 pooled vs. 9/9 competitors). On the NeurIPS GSE194122 CITE-seq atlas (90,261 cells, 45 types), CL-VSSC-Anchor speeds 10,000-cell A100 runtime 20.3x (4.60 vs. 93.58 s), cuts VRAM 13.3x (603 vs. 8,002 MB), handles 90,261 cells in 16.57 s (5,295 MB; 21.71 s Local PI on L4), limits Protein-ADT loss to -13.2% (0.169 vs. -60.8% Subtype-GAN), and halves corrupted weights vs. Seurat-WNN (q=3.26e-4). Extended validation maps 536 (Kp, Ki, delta_dz) stability points, confirms O(N^0.996) VRAM scaling to 300,000 bootstrap-expanded cells (52.98-53.56 s), and achieves 7-iteration step-fault recovery on 200k expanded cells (3.82-6.03 s A100; 10/10 L4, p=9.77e-4).

---

## 3. Keywords (`IEEE Index Terms`)

`Closed-loop feedback control, PI mirror descent, input-to-state stability, bipartite spectral clustering, fault tolerance, multi-view learning, CITE-seq.`

---

## 4. Standard Compliance Declarations (Copy-Paste Ready)

- **Data and Code Availability Statement**:
  > All experiments rely exclusively on publicly available benchmark datasets: eight multi-view benchmarks (`UCI-HAR`, `UCI-mfeat`, `Caltech101-7`, `BBC4view`, `Prokaryotic`, `MSRC-v1`, `3Sources`, `Yale`) and the NeurIPS Multimodal Single-Cell CITE-seq bone marrow atlas (NCBI GEO accession `GSE194122`; Luecken et al., *NeurIPS Datasets and Benchmarks*, 2021). Complete Python/PyTorch solver code, Colab reproduction notebooks, figure/table generators, and verified experimental result archives are publicly available under the MIT license at `https://github.com/dashitongzhi/CL-VSSC`.
- **Declaration of Competing Interest**:
  > The authors declare that they have no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.
- **Ethics & Consent Statement**:
  > This study performs secondary methodological analysis exclusively on publicly available, de-identified machine-learning, microbial genomics (`Prokaryotic`), and single-cell sequencing (`GSE194122`) benchmarks. No new human participants, clinical trials, or animal experiments were conducted.
- **Funding Statement**:
  > `[TODO(PERSONAL_INFO): Insert grant agency and grant number, OR state "This research received no specific external grant from funding agencies in the public, commercial, or not-for-profit sectors."]`
- **CRediT Authorship Contribution Statement** *(for multi-author or Elsevier backup)*:
  > **[TODO(PERSONAL_INFO): Author 1 Name]**: Conceptualization, Methodology, Software, Validation, Formal analysis, Writing – original draft, Visualization. *(Add co-authors' Supervision / Funding acquisition / Writing – review & editing roles if applicable.)*

---

## 5. Elsevier *Information Fusion* Backup Kit (`Highlights <= 85` Characters Each)

1. Closed-loop PI and dual eigengap control regulates multi-view spectral clustering.
2. Damped PI mirror descent gives ISS and Davis-Kahan bounds without dead-zone stall.
3. Exact O(nm^2) bipartite Gram equivalence scales to 90k real / 300k expanded cells.
4. Smooth and Null-SNR PI cut severe-fault weights to 0.020 and 0.009 (q=1.46e-11).
5. 536-point phase map and 7-step recovery on 200k expanded cells verify margins.
