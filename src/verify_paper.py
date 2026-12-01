"""Standalone programmatic verification for Paper 2 (CL-VSSC & CL-VSSC-Anchor):
v2 + v3 CSVs, 5 vector figures, 3 LaTeX tables, notebook AST, clean log, zero MAVS isolation, and CSV claims."""
from __future__ import annotations

import ast
import hashlib
import json
import re
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon


ROOT = Path(__file__).resolve().parents[1]
RES2_DIR = ROOT / "results_v2"
RES3_DIR = ROOT / "results_v3"
RES4_DIR = ROOT / "results_v4"
MS_DIR = ROOT / "manuscript"
P1_TEX = ROOT.parent / "Paper1_MIVS-CL_Incomplete_MultiOmics" / "manuscript" / "main.tex"


def sha256(path: Path) -> str:
    """Return lowercase hexadecimal SHA-256 digest of a binary file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    req_v2 = [
        "dataset_summary_v2.csv",
        "multiview_benchmark_v2.csv",
        "k_sensitivity_v2.csv",
        "fault_tolerance_v2.csv",
        "diagnostics_trajectories_v2.json",
        "singlecell_benchmark_v2.csv",
        "sc_fault_v2.csv",
        "scalability_v2.csv",
        "environment_v2.json",
    ]
    for fn in req_v2:
        p = RES2_DIR / fn
        assert p.is_file() and p.stat().st_size > 0, f"Missing/empty v2 result: {p}"

    req_v3 = [
        "multiview_null_snr_v3.csv",
        "traj_null_snr_v3.json",
        "k_sens_null_snr_v3.csv",
        "fault_null_snr_v3.csv",
        "sc_local_pi_v3.csv",
        "sc_fault_local_pi_v3.csv",
        "sc_scale_local_pi_v3.csv",
        "sensitivity_pi_grid_v3.csv",
        "sensitivity_mu_v3.csv",
        "sensitivity_anchors_v3.csv",
        "v3_env.json",
    ]
    for fn in req_v3:
        p = RES3_DIR / fn
        assert p.is_file() and p.stat().st_size > 0, f"Missing/empty v3 result: {p}"

    req_figs = [
        "p2_fig1_control_loop.pdf",
        "p2_fig2_dynamics.pdf",
        "p2_fig3_fault_tolerance.pdf",
        "p2_fig4_singlecell_scale.pdf",
        "p2_fig5_sensitivity.pdf",
        "p2_fig6_stability_phase_200k.pdf",
        "p2_sfig1_iss_dk_tightness.pdf",
    ]
    for fn in req_figs:
        p = MS_DIR / "figures" / fn
        assert p.is_file() and p.stat().st_size > 1000, f"Missing/empty figure: {p}"

    req_v4 = [
        "pi_stability_phase_v4.csv",
        "pi_phase_trajectories_v4.json",
        "scale_200k_v4.csv",
        "fault_self_healing_200k_v4.csv",
        "fault_self_healing_200k_traj_v4.json",
        "v4_env.json",
        "prop_1_gram_exactness_v4.csv",
        "prop_bound_tightness_v4.csv",
        "prop_bound_summary_v4.json",
        "sc_statistical_rigor_v4.csv",
        "gpu_200k_multiseed_tightness_v5.csv",
        "v5_l4_env.json",
    ]
    for fn in req_v4:
        p = RES4_DIR / fn
        assert p.is_file() and p.stat().st_size > 0, f"Missing/empty v4 result: {p}"

    req_tabs = [
        "p2_tab1_controller_ablation.tex",
        "p2_tab2_fault_stress.tex",
        "p2_tab3_singlecell.tex",
        "p2_stab1_notation_complexity.tex",
        "p2_stab2_multiview_datasets.tex",
        "p2_stab3_wilcoxon_ledger.tex",
        "p2_stab4_cite_bidirectional.tex",
        "p2_stab5_tightness_sc_stats.tex",
    ]
    for fn in req_tabs:
        p = MS_DIR / "tables" / fn
        assert p.is_file() and p.stat().st_size > 100, f"Missing/empty table: {p}"

    for doc_name, min_bytes in [
        ("README.md", 800),
        ("STUDY_GUIDE_CN.md", 3000),
        ("SUBMISSION_GUIDE.md", 1500),
        (".gitignore", 100),
        (".github/workflows/ci.yml", 150),
        ("LICENSE", 500),
        ("requirements.txt", 40),
        ("CITATION.cff", 200),
        ("src/apply_author_info.py", 1000),
        ("src/build_submission_bundle.py", 1000),
        ("submission/author_profile.template.json", 200),
        ("submission/COVER_LETTER_IEEE.md", 1500),
        ("submission/DECLARATIONS_AND_METADATA.md", 1500),
        ("submission/Graphical_Abstract.pdf", 5000),
        ("submission/Graphical_Abstract.png", 10000),
        ("submission/Cover_Letter_IEEE_TCYB.pdf", 5000),
        ("submission/Cover_Letter_IEEE_TNNLS.pdf", 5000),
        ("submission/Cover_Letter_Information_Fusion.pdf", 5000),
        ("submission/Highlights_Elsevier.pdf", 3000),
        ("submission/Declaration_of_Interest_Elsevier.pdf", 3000),
    ]:
        doc_path = ROOT / doc_name
        assert doc_path.is_file() and doc_path.stat().st_size > min_bytes, f"Missing/short {doc_name}"

    supp_pdf = MS_DIR / "supplementary.pdf"
    root_supp_pdf = ROOT / "CL-VSSC_Supplementary_IEEE.pdf"
    assert supp_pdf.is_file() and root_supp_pdf.is_file(), "Missing compiled Supplementary PDF"
    assert sha256(supp_pdf) == sha256(root_supp_pdf), "Supplementary PDF hash mismatch"

    nb = json.loads((ROOT / "colab_cl_vssc_benchmark.ipynb").read_text())
    code_cells = [c for c in nb["cells"] if c["cell_type"] == "code"]
    assert len(code_cells) == 7, f"Expected 7 code cells, got {len(code_cells)}"
    for c in code_cells:
        ast.parse("".join(c["source"]))

    main_pdf = MS_DIR / "main.pdf"
    root_pdf = ROOT / "CL-VSSC_ClosedLoop_Control_IEEE.pdf"
    assert main_pdf.is_file() and root_pdf.is_file(), "Missing compiled Paper 2 PDF"
    h1, h2 = sha256(main_pdf), sha256(root_pdf)
    assert h1 == h2, f"PDF hash mismatch: {h1} vs {h2}"
    from pypdf import PdfReader
    main_pages = len(PdfReader(str(main_pdf)).pages)
    supp_pages = len(PdfReader(str(supp_pdf)).pages)
    assert main_pages == 9, f"Expected 9-page main.pdf, got {main_pages}"
    assert supp_pages == 6, f"Expected 6-page supplementary.pdf, got {supp_pages}"

    ms_log_candidates = sorted({MS_DIR / "main.log", MS_DIR / "supplementary.log", *MS_DIR.glob("*.log")})
    checked_ms_logs = 0
    for log_path in ms_log_candidates:
        if not log_path.is_file():
            continue
        checked_ms_logs += 1
        log_text = log_path.read_text(errors="ignore")
        for bad in [
            "Undefined control sequence",
            "Reference `",
            "Citation `",
            "Overfull \\hbox",
            "Underfull \\hbox",
            "Underfull \\vbox",
            "LaTeX Font Warning",
            "Package microtype Warning",
            "Package hyperref Warning",
            "bookmark level for unknown",
            "! Emergency stop",
            "! LaTeX Error",
        ]:
            assert bad not in log_text, f"Found {bad!r} in manuscript/{log_path.name}"

    checked_sub_logs = 0
    for sub_log in sorted((ROOT / "submission").glob("*.log")):
        if not sub_log.is_file():
            continue
        checked_sub_logs += 1
        slog = sub_log.read_text(errors="ignore")
        for bad in [
            "Undefined control sequence",
            "Overfull \\hbox",
            "Underfull \\hbox",
            "Underfull \\vbox",
            "LaTeX Font Warning",
            "Package hyperref Warning",
            "! Emergency stop",
            "! LaTeX Error",
        ]:
            assert bad not in slog, f"Found {bad!r} in {sub_log}"

    zip_path = ROOT / "submission" / "IEEE_LaTeX_Source_Submission.zip"
    checked_zip = False
    if zip_path.is_file():
        checked_zip = True
        with zipfile.ZipFile(zip_path, "r") as zf:
            zip_names = set(zf.namelist())
            req_zip_entries = {
                "main.tex",
                "supplementary.tex",
                "references.bib",
                "tables/p2_stab2_multiview_datasets.tex",
            }
            missing_zip = sorted(req_zip_entries - zip_names)
            assert not missing_zip, f"Missing required entries in {zip_path.name}: {missing_zip}"
            for entry_name in sorted(zip_names):
                low_name = entry_name.lower()
                assert "tcga" not in low_name and "p2_stab2_tcga_cohorts" not in low_name, (
                    f"Forbidden TCGA entry name in {zip_path.name}: {entry_name}"
                )
                if not entry_name.endswith("/") and not low_name.endswith((".pdf", ".png", ".jpg", ".jpeg")):
                    entry_text = zf.read(entry_name).decode("utf-8", errors="ignore").lower()
                    assert "tcga" not in entry_text and "p2_stab2_tcga_cohorts" not in entry_text, (
                        f"Forbidden TCGA content in {zip_path.name}:{entry_name}"
                    )
            assert zf.read("main.tex") == (MS_DIR / "main.tex").read_bytes(), (
                f"{zip_path.name}:main.tex differs from manuscript/main.tex"
            )
            assert zf.read("supplementary.tex") == (MS_DIR / "supplementary.tex").read_bytes(), (
                f"{zip_path.name}:supplementary.tex differs from manuscript/supplementary.tex"
            )

    summary = pd.read_csv(RES2_DIR / "dataset_summary_v2.csv")
    bench = pd.read_csv(RES2_DIR / "multiview_benchmark_v2.csv")
    stress = pd.read_csv(RES2_DIR / "fault_tolerance_v2.csv")
    sc_fault = pd.read_csv(RES2_DIR / "sc_fault_v2.csv")
    scale = pd.read_csv(RES2_DIR / "scalability_v2.csv")

    bm3 = pd.read_csv(RES3_DIR / "multiview_null_snr_v3.csv")
    f3 = pd.read_csv(RES3_DIR / "fault_null_snr_v3.csv")
    sc3 = pd.read_csv(RES3_DIR / "sc_local_pi_v3.csv")
    sc3_scale = pd.read_csv(RES3_DIR / "sc_scale_local_pi_v3.csv")
    sens_pi = pd.read_csv(RES3_DIR / "sensitivity_pi_grid_v3.csv")
    sens_mu = pd.read_csv(RES3_DIR / "sensitivity_mu_v3.csv")

    phase4 = pd.read_csv(RES4_DIR / "pi_stability_phase_v4.csv")
    scale4 = pd.read_csv(RES4_DIR / "scale_200k_v4.csv")
    heal4 = pd.read_csv(RES4_DIR / "fault_self_healing_200k_v4.csv")
    env4 = json.loads((RES4_DIR / "v4_env.json").read_text())

    assert len(summary) == 8, f"Expected 8 multi-view datasets, got {len(summary)}"
    assert f"{int(summary['n_samples'].sum()):,}" == "8,201"

    comb_fault = pd.concat([stress, f3], ignore_index=True)
    assert f"{len(comb_fault):,}" == "1,560"
    assert not any(str(m).startswith("OpenLoop_") for m in comb_fault["method"].unique())

    comb_clean = pd.concat([bench, bm3], ignore_index=True).groupby("method")[["ari", "nmi", "acc", "silhouette"]].mean()
    assert f"{comb_clean.loc['CL-VSSC (DZ-PI)', 'ari']:.3f}" == "0.494"
    assert f"{comb_clean.loc['CL-VSSC (DZ-PI)', 'nmi']:.3f}" == "0.609"
    assert f"{comb_clean.loc['CL-VSSC (DZ-PI)', 'silhouette']:.3f}" == "0.573"
    assert f"{comb_clean.loc['CL-VSSC (Smooth PI)', 'ari']:.3f}" == "0.484"
    assert f"{comb_clean.loc['CL-VSSC (Smooth PI)', 'silhouette']:.3f}" == "0.559"
    assert f"{comb_clean.loc['CL-VSSC (Null-SNR PI)', 'ari']:.3f}" == "0.470"
    assert f"{comb_clean.loc['NEMO', 'ari']:.3f}" == "0.502"
    assert f"{comb_clean.loc['NEMO', 'acc']:.3f}" == "0.673"
    assert f"{comb_clean.loc['CL-VSSC (w/o SpecCtrl)', 'silhouette']:.3f}" == "0.529"

    s4 = comb_fault[comb_fault["noise_sigma"] == 4.0].groupby("method")[["clean_retention_ari", "gt_ari", "w_corrupted"]].mean()
    assert f"{s4.loc['CL-VSSC (Smooth PI)', 'w_corrupted']:.3f}" == "0.020"
    assert f"{s4.loc['CL-VSSC (Null-SNR PI)', 'w_corrupted']:.3f}" == "0.009"
    assert f"{s4.loc['CL-VSSC (DZ-PI)', 'w_corrupted']:.3f}" == "0.044"
    assert f"{s4.loc['CL-VSSC (DZ-PI)', 'gt_ari']:.3f}" == "0.544"
    assert f"{s4.loc['CL-VSSC (Null-SNR PI)', 'clean_retention_ari']:.3f}" == "0.806"
    assert f"{s4.loc['MCGC', 'w_corrupted']:.3f}" == "0.195"
    assert f"{s4.loc['MCGC', 'clean_retention_ari']:.3f}" == "0.842"
    assert f"{s4.loc['MCGC', 'gt_ari']:.3f}" == "0.490"
    assert f"{s4.loc['Seurat-WNN', 'w_corrupted']:.3f}" == "0.236"
    assert f"{s4.loc['Attention-MOAE', 'w_corrupted']:.3f}" == "0.247"
    assert f"{s4.loc['CL-VSSC (w/o Feedback)', 'w_corrupted']:.3f}" == "0.279"

    def _bh_max(pvals):
        arr = np.asarray(pvals, dtype=float)
        ord_idx = np.argsort(arr)
        q = np.empty(len(arr))
        prev = 1.0
        for r_i in range(len(arr) - 1, -1, -1):
            idx = int(ord_idx[r_i])
            prev = min(prev, arr[idx] * len(arr) / (r_i + 1))
            q[idx] = prev
        return float(q.max())

    # Paired Wilcoxon + BH-FDR verification (n=36 at sigma=4.0; n=72 at sigma in {2,4})
    s4_all = comb_fault[comb_fault["noise_sigma"] == 4.0]
    piv_w4 = s4_all.pivot_table(index=["dataset", "slot", "seed"], columns="method", values="w_corrupted")
    for w_ref in ("CL-VSSC (Smooth PI)", "CL-VSSC (Null-SNR PI)"):
        w_others = [m for m in ("CL-VSSC (DZ-PI)", "CL-VSSC (w/o Feedback)", "MCGC", "Seurat-WNN", "Attention-MOAE") if m != w_ref]
        pw = [float(wilcoxon((piv_w4[m] - piv_w4[w_ref]).dropna(), alternative="greater")[1]) for m in w_others]
        assert all(p < 2e-11 for p in pw), f"Expected q=1.46e-11 weight suppression, got {pw}"

    piv_gt4 = s4_all.pivot_table(index=["dataset", "slot", "seed"], columns="method", values="gt_ari")
    p_gt4 = [float(wilcoxon((piv_gt4["CL-VSSC (DZ-PI)"] - piv_gt4[m]).dropna(), alternative="greater")[1]) for m in piv_gt4.columns if m != "CL-VSSC (DZ-PI)"]
    assert _bh_max(p_gt4) <= 0.015, f"Expected DZ-PI GT ARI sigma=4 q<=0.015, got {_bh_max(p_gt4)}"

    s24_all = comb_fault[comb_fault["noise_sigma"].isin([2.0, 4.0])]
    piv_gt24 = s24_all.pivot_table(index=["dataset", "slot", "noise_sigma", "seed"], columns="method", values="gt_ari")
    p_gt24 = [float(wilcoxon((piv_gt24["CL-VSSC (DZ-PI)"] - piv_gt24[m]).dropna(), alternative="greater")[1]) for m in piv_gt24.columns if m != "CL-VSSC (DZ-PI)"]
    assert _bh_max(p_gt24) <= 2.5e-4, f"Expected DZ-PI GT ARI pooled sigma in {{2,4}} q<=2.5e-4, got {_bh_max(p_gt24)}"

    sc_bench2 = pd.read_csv(RES2_DIR / "singlecell_benchmark_v2.csv")
    sc_comb = pd.concat([sc_bench2, sc3], ignore_index=True)
    piv_loc = sc_comb.pivot_table(index=["dataset", "seed"], columns="method", values="ari")
    _, p_loc = wilcoxon((piv_loc["CL-VSSC-Anchor (Local+Null)"] - piv_loc["CL-VSSC-Anchor"]).dropna(), alternative="greater")
    assert 0.025 < p_loc < 0.04, f"Expected Local+Null ARI p~0.032, got {p_loc}"

    adt3 = sc_fault[(sc_fault["corrupted_modality"] == "Protein_ADT") & (sc_fault["noise_sigma"] == 3.0)].groupby("method")[["gt_ari", "gt_acc", "w_corrupted"]].mean()
    assert f"{adt3.loc['CL-VSSC-Anchor', 'gt_ari']:.3f}" == "0.169"
    assert f"{adt3.loc['Attention-MOAE', 'gt_ari']:.3f}" == "0.223"
    assert f"{adt3.loc['Attention-MOAE', 'w_corrupted']:.3f}" == "0.198"
    assert f"{adt3.loc['Subtype-GAN', 'gt_ari']:.3f}" == "0.179"

    sc_fault3 = pd.read_csv(RES3_DIR / "sc_fault_local_pi_v3.csv")
    rna3 = pd.concat([sc_fault, sc_fault3], ignore_index=True)
    rna3_g = rna3[(rna3["corrupted_modality"] == "scRNA") & (rna3["noise_sigma"] == 3.0)].groupby("method")[["gt_ari", "w_corrupted"]].mean()
    assert f"{rna3_g.loc['CL-VSSC-Anchor', 'w_corrupted']:.3f}" == "0.069"
    assert f"{rna3_g.loc['CL-VSSC-Anchor (Null-SNR)', 'w_corrupted']:.3f}" == "0.060"
    assert f"{rna3_g.loc['CL-VSSC-Anchor', 'gt_ari']:.3f}" == "0.213"
    assert f"{rna3_g.loc['Attention-MOAE', 'w_corrupted']:.3f}" == "0.331"

    anc_90 = scale[(scale["n_cells"] == 90261) & (scale["method"] == "CL-VSSC-Anchor")].iloc[0]
    assert f"{anc_90['runtime_sec']:.2f}" == "16.57"

    sc3_m = sc3.groupby(["dataset", "method"])["ari"].mean()
    assert f"{sc3_m.loc[('BMMC-10k', 'CL-VSSC-Anchor (Local+Null)')]:.3f}" == "0.218"
    assert f"{sc3_m.loc[('BMMC-30k', 'CL-VSSC-Anchor (Local+Null)')]:.3f}" == "0.222"
    loc90 = sc3_scale[(sc3_scale["n_cells"] == 90261) & (sc3_scale["method"] == "CL-VSSC-Anchor (Local PI)")].iloc[0]
    assert f"{loc90['runtime_sec']:.2f}" == "21.71"

    bbc_mu0, bbc_mu24 = sens_mu[(sens_mu["dataset"] == "BBC4view") & (sens_mu["mu_max"].isin([0.0, 0.24]))].sort_values("mu_max")["silhouette"].to_numpy()
    assert f"{bbc_mu0:.4f}" == "0.4903" and f"{bbc_mu24:.4f}" == "0.5239"
    msrc_mu0, msrc_mu24 = sens_mu[(sens_mu["dataset"] == "MSRC-v1") & (sens_mu["mu_max"].isin([0.0, 0.24]))].sort_values("mu_max")["silhouette"].to_numpy()
    assert f"{msrc_mu0:.4f}" == "0.4485" and f"{msrc_mu24:.4f}" == "0.4819"
    assert f"{sens_pi[sens_pi['dataset'] == 'BBC4view']['fault_retention_ari'].max():.3f}" == "0.865"
    assert f"{sens_pi[sens_pi['dataset'] == 'MSRC-v1']['fault_retention_ari'].max():.3f}" == "0.916"

    assert len(phase4) == 536, f"Expected 536 phase points, got {len(phase4)}"
    assert f"{env4['v42_summary']['scale_summary']['CL-VSSC-Anchor (Smooth PI)']['vram_power_alpha']:.4f}" == "0.9955"
    s300 = scale4[scale4["n_cells"] == 300000].set_index("method")
    assert f"{s300.loc['CL-VSSC-Anchor (Smooth PI)', 'runtime_sec']:.2f}" == "53.56"
    assert f"{s300.loc['CL-VSSC-Anchor (Local PI)', 'runtime_sec']:.2f}" == "52.98"
    h_step = heal4[heal4["scenario"] == "StepFault_t10"].set_index("method")
    assert int(h_step.loc["CL-VSSC-Anchor (Smooth PI)", "heal_iters_90"]) == 7
    assert f"{h_step.loc['CL-VSSC-Anchor (Smooth PI)', 'heal_wall_sec_90']:.2f}" == "3.82"
    assert f"{h_step.loc['CL-VSSC-Anchor (Null-SNR PI)', 'heal_wall_sec_90']:.2f}" == "5.20"
    assert f"{h_step.loc['CL-VSSC-Anchor (Local PI)', 'heal_wall_sec_90']:.2f}" == "6.03"
    assert f"{h_step.loc['CL-VSSC-Anchor (Null-SNR PI)', 'gt_ari']:.3f}" == "0.195"
    assert f"{h_step.loc['CL-VSSC-Anchor (Local PI)', 'gt_ari']:.3f}" == "0.203"
    assert f"{h_step.loc['CL-VSSC-Anchor (DZ-PI)', 'w_adt_final']:.3f}" == "0.500"
    assert f"{h_step.loc['CL-VSSC-Anchor (DZ-PI)', 'gt_ari']:.3f}" == "0.136"

    tex = (MS_DIR / "main.tex").read_text()
    expected_tokens = [
        "8{,}201",
        "1{,}560",
        "0.609",
        "0.494",
        "0.573",
        "0.502",
        "0.673",
        "0.559",
        "0.529",
        "5.82\\times",
        "0.009",
        "0.020",
        "0.195",
        "0.236",
        "0.247",
        "0.279",
        "0.544",
        "0.539",
        "0.543",
        "0.842",
        "0.810",
        "0.806",
        "1.46\\times 10^{-11}",
        "2.31\\times 10^{-4}",
        "5.73\\times 10^{-4}",
        "8.95\\times 10^{-3}",
        "90{,}261",
        "16.57",
        "21.71",
        "0.218",
        "0.222",
        "0.169",
        "0.223",
        "0.4903",
        "0.5239",
        "0.4485",
        "0.4819",
        "0.865",
        "0.916",
        "536",
        "0.9955",
        "300{,}000",
        "53.56",
        "52.98",
        "200{,}000",
        "3.82",
        "5.20",
        "6.03",
        "0.195",
        "0.203",
        "0.136",
        "fig:p2_phase_200k",
        "0.032",
        "0.069",
        "0.060",
        "0.331",
        "3.26 \\times 10^{-4}",
        "0.088",
        "bootstrap-expanded",
        "\\frac{r_b}{1 + r_b}",
        "2{,}141",
    ]
    for tok in expected_tokens:
        assert tok in tex, f"Verified metric token {tok!r} missing from manuscript/main.tex"

    p_sum = json.loads((RES4_DIR / "prop_bound_summary_v4.json").read_text())
    assert p_sum["prop1"]["n_configs"] == 96, p_sum["prop1"]
    assert p_sum["prop1"]["fp64_max_eig_err"] < 1e-13, p_sum["prop1"]
    assert p_sum["prop2_prop3"]["all_bounds_satisfied"] is True, p_sum["prop2_prop3"]
    assert p_sum["prop2_prop3"]["non_vacuous_dk2_count"] == 175, p_sum["prop2_prop3"]
    assert p_sum["prop2_prop3"]["non_vacuous_prop3_cf_count"] == 160, p_sum["prop2_prop3"]
    assert p_sum["prop2_prop3"]["sigma4_means"]["Smooth PI"]["b_prop3_cf"] < 2.0, p_sum["prop2_prop3"]
    assert p_sum["prop2_prop3"]["sigma4_means"]["w/o Feedback"]["b_prop3_cf"] > 2.0, p_sum["prop2_prop3"]
    assert abs(p_sum["prop2_prop3"]["smooth_pi_prop2_mae_sig_ge_1"] - 0.0017) < 5e-4, p_sum["prop2_prop3"]
    assert p_sum["sc_statistical_rigor"]["bidirectional_10k_w_supp_max_q"] < 0.10, p_sum["sc_statistical_rigor"]
    sc_stat = pd.read_csv(RES4_DIR / "sc_statistical_rigor_v4.csv")
    assert len(sc_stat) == 57, f"Expected 57 CITE-seq stat rows, got {len(sc_stat)}"
    bidir_ctrl = sc_stat[
        (sc_stat["suite"] == "Bidirectional_10k_Weight_Suppression")
        & (sc_stat["comparator"].isin(["Seurat-WNN", "CL-VSSC-Anchor (DZ-PI)", "CL-VSSC-Anchor (w/o FB)"]))
    ]
    assert float(bidir_ctrl["bh_fdr_q"].max()) < 4e-4, bidir_ctrl

    v5_env = json.loads((RES4_DIR / "v5_l4_env.json").read_text())
    v5_df = pd.read_csv(RES4_DIR / "gpu_200k_multiseed_tightness_v5.csv")
    assert v5_env["gpu_name"] == "NVIDIA L4", v5_env["gpu_name"]
    assert "2.14.1+cu130" in v5_env["torch_version"], v5_env["torch_version"]
    assert v5_env["n_seeds"] == 10 and v5_env["n_cells"] == 200000 and len(v5_df) == 60
    assert v5_env["dk_lin_satisfied_total"] == 50 and v5_env["dk_lin_total_runs"] == 50
    assert max(float(r["wilcoxon_p"]) for r in v5_env["standalone_wilcoxon_stats"]) <= 2e-3

    supp_tex = (MS_DIR / "supplementary.tex").read_text()
    assert "\\max(0.15," in tex and "\\max(0.15," in supp_tex, "Null-SNR floor must be max(0.15, ...)"
    assert "\\max(0.05," not in tex and "\\max(0.05," not in supp_tex, "Stale max(0.05, ...) floor present"
    assert "9.77" in tex and "9.77\\times 10^{-4}" in supp_tex, "Missing standalone 10-seed L4 Wilcoxon p-value"
    for stok in [
        "2.86\\times 10^{-15}",
        "0.0017",
        "175/175",
        "160/175",
        "140/140",
        "1.0486",
        "2.44\\times 10^{-4}",
        "3.26\\times 10^{-4}",
        "0.0881",
        "3.91\\times 10^{-3}",
        "9.77\\times 10^{-4}",
        "p2_sfig1_iss_dk_tightness.pdf",
        "p2_stab5_tightness_sc_stats.tex",
        "p2_stab2_multiview_datasets.tex",
    ]:
        assert stok in supp_tex, f"Verified rigor token {stok!r} missing from manuscript/supplementary.tex"

    repo_url = "https://github.com/dashitongzhi/CL-VSSC"
    for fp in [MS_DIR / "main.tex", ROOT / "README.md", ROOT / "submission" / "COVER_LETTER_IEEE.md"]:
        assert repo_url in fp.read_text(), f"Missing GitHub repo URL {repo_url} in {fp}"

    decl_text = (ROOT / "submission" / "DECLARATIONS_AND_METADATA.md").read_text()
    abs_match = re.search(
        r"## 2\. Plain-Text Abstract.*?\n\n>.*?\n\n([^\n]+)\n",
        decl_text,
        re.DOTALL,
    )
    assert abs_match, "Missing Plain-Text Abstract block in submission/DECLARATIONS_AND_METADATA.md"
    abs_words = len(abs_match.group(1).split())
    assert 150 <= abs_words <= 250, f"Plain-text Abstract must be 150..250 words for ScholarOne, got {abs_words}"

    hl_section = decl_text.split("## 5. Elsevier")[1]
    hl_lines = re.findall(r"^\d+\.\s+(.+)$", hl_section, re.MULTILINE)
    assert len(hl_lines) == 5, f"Expected 5 Elsevier Highlights, found {len(hl_lines)}"
    for hl in hl_lines:
        assert len(hl.strip()) <= 85, f"Highlight exceeds 85-char limit ({len(hl.strip())}): {hl}"

    # Standalone bibliography & independence audit (no unpublished companion dependency)
    bib_text = (MS_DIR / "references.bib").read_text()
    bib_keys = set(re.findall(r"@\w+\{([^,]+),", bib_text))
    cited = {k.strip() for m in re.findall(r"\\cite\{([^}]+)\}", tex) for k in m.split(",")}
    assert "cao2026mivscl" not in bib_keys and "cao2026mivscl" not in cited, "Unpublished companion entry cao2026mivscl must be removed"
    assert not (bib_keys - cited), f"Uncited BibTeX keys in Paper 2: {bib_keys - cited}"
    assert not (cited - bib_keys), f"Missing BibTeX keys in Paper 2: {cited - bib_keys}"

    if P1_TEX.is_file():
        p1_tex = P1_TEX.read_text()
        def _clean_words(s: str):
            s = re.sub(r"%.*", "", s)
            s = re.sub(r"\\[a-zA-Z]+\*?(?:\[[^\]]*\])?(?:\{[^}]*\})?", " ", s)
            return re.findall(r"[a-z0-9]+", s.lower())
        w1, w2 = _clean_words(p1_tex), _clean_words(tex)
        ng1 = {tuple(w1[i:i + 10]) for i in range(max(0, len(w1) - 9))}
        ng2 = [tuple(w2[i:i + 10]) for i in range(max(0, len(w2) - 9))]
        overlap_rate = sum(1 for g in ng2 if g in ng1) / max(1, len(ng2))
        assert overlap_rate < 0.01, f"10-gram overlap with Paper 1 too high: {overlap_rate:.4%}"
        p1_figs = set(re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", p1_tex))
        p2_figs = set(re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex))
        assert not (p1_figs & p2_figs), f"Duplicate figures with Paper 1: {p1_figs & p2_figs}"
        p1_caps = set(re.findall(r"\\caption\{([^}]+)\}", p1_tex))
        p2_caps = set(re.findall(r"\\caption\{([^}]+)\}", tex))
        assert not (p1_caps & p2_caps), f"Duplicate captions with Paper 1: {p1_caps & p2_caps}"

    leakage_guard_files = [
        MS_DIR / "main.tex",
        MS_DIR / "supplementary.tex",
        MS_DIR / "references.bib",
        *(MS_DIR / "tables").glob("*.tex"),
        *(p for p in (ROOT / "src").glob("*.py") if p.name != "verify_paper.py"),
        ROOT / "tests" / "smoke_test.py",
        ROOT / "colab_cl_vssc_benchmark.ipynb",
        *RES2_DIR.glob("*.csv"),
        *RES2_DIR.glob("*.json"),
        *RES3_DIR.glob("*.csv"),
        *RES3_DIR.glob("*.json"),
        *RES4_DIR.glob("*.csv"),
        *RES4_DIR.glob("*.json"),
        ROOT / "README.md",
        ROOT / "STUDY_GUIDE_CN.md",
        ROOT / "SUBMISSION_GUIDE.md",
        ROOT / "CITATION.cff",
        ROOT / "submission" / "COVER_LETTER_IEEE.md",
        ROOT / "submission" / "DECLARATIONS_AND_METADATA.md",
        *(ROOT / "submission").glob("*.tex"),
    ]
    forbidden_tokens = (
        "cao2026mivscl",
        "mivs",
        "companion paper",
        "companion manuscript",
        "starting from that stiefel core",
        "tcga",
        "lifelines",
        "log-rank",
        "logrank",
        "survival",
        "tcga_loader",
        "p2_stab2_tcga_cohorts",
        "rappoport2018multi",
        "davidsonpilon2019lifelines",
    )
    cohort_re = re.compile(r"\b(AML|BIC|COAD|GBM|KIRC|LIHC|LUSC|OV|SARC|SKCM)\b")
    for fp in leakage_guard_files:
        raw_txt = fp.read_text(errors="replace")
        low = raw_txt.lower().replace("mavs-reliability-2026-11-05", "")
        assert "mavs" not in low and "liang2026" not in low, f"Unexpected MAVS reference in {fp}"
        for tok in forbidden_tokens:
            assert tok not in low, f"Unexpected TCGA/companion token {tok!r} in {fp}"
        assert not cohort_re.search(raw_txt), f"Unexpected TCGA cohort acronym in {fp}: {cohort_re.search(raw_txt).group(0)}"

    # Regression guards against resolved P0/P1 issues
    for rev_fp in [MS_DIR / "main.tex", MS_DIR / "supplementary.tex", ROOT / "README.md", ROOT / "SUBMISSION_GUIDE.md", ROOT / "STUDY_GUIDE_CN.md"]:
        rev_low = rev_fp.read_text().lower()
        assert "50/50 davis" not in rev_low and "50/50 exact" not in rev_low, f"Misleading 50/50 Davis-Kahan claim in {rev_fp}"
        assert "stratified sampling" not in rev_low, f"Inaccurate stratified sampling claim in {rev_fp}"
    assert "2\\sqrt{c}" not in tex and "2\\sqrt{c}" not in supp_tex, "Spurious 2*sqrt(c) factor still present"
    bad_local_prefixes = ("/" + "Users/", "Documents" + "/Research")
    for doc_fp in [ROOT / "README.md", ROOT / "SUBMISSION_GUIDE.md", *(ROOT / "src").glob("*.py"), MS_DIR / "main.tex", MS_DIR / "supplementary.tex"]:
        doc_txt = doc_fp.read_text()
        assert not any(tok in doc_txt for tok in bad_local_prefixes), f"Hardcoded local path in {doc_fp}"

    log_desc = (
        f"{checked_ms_logs} manuscript + {checked_sub_logs} submission zero-warning logs"
        if (checked_ms_logs or checked_sub_logs)
        else "CI-clone mode (no local .log files)"
    )
    zip_desc = "source zip verified" if checked_zip else "source zip not present"
    print(
        f"PAPER2_VERIFICATION_PASSED | PDF SHA-256={h1[:16]}... | "
        f"9 v2 + 11 v3 + 12 v4 files, 7 figs, 8 tabs, notebook AST, {log_desc}, {zip_desc}, "
        "docs, standalone guard, zero-TCGA & zero-MAVS check, and CSV claims verified."
    )


if __name__ == "__main__":
    main()
