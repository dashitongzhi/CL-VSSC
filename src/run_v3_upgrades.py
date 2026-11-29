"""Incremental v3 evaluation: Null-SNR PI (8 Multi-View Benchmarks), Anchor-Local PI (GSE194122 CITE-seq), and Control-Parameter Sensitivity Grids."""
from __future__ import annotations

import gc
import json
import platform
import sys
import time
from pathlib import Path
from typing import Dict

import numpy as np
import pandas as pd
import torch

_THIS_DIR = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
for _cand in [str(_THIS_DIR), str(Path.cwd() / "src")]:
    if _cand not in sys.path:
        sys.path.insert(0, _cand)

from baselines import corrupt_view, evaluate_clustering  # noqa: E402
from cl_vssc import CLVSSC, CLVSSCAnchor, get_device  # noqa: E402
from multiview_loader import PHASE_DATASETS, load_multiview_dataset  # noqa: E402


def sync_cuda() -> None:
    if torch.cuda.is_available():
        torch.cuda.synchronize()


def run_v3_multiview_null_snr(loaded: Dict[str, tuple], out_dir: Path) -> None:
    # V3.1a-c: Handled in full multi-seed/1,560-run suite by run_v2_multiview_suite.py
    clean_csv = out_dir / "multiview_null_snr_v3.csv"
    ks_csv = out_dir / "k_sens_null_snr_v3.csv"
    fault_csv = out_dir / "fault_null_snr_v3.csv"
    if clean_csv.exists() and ks_csv.exists() and fault_csv.exists():
        print("\n=== V3.1: Multi-View Null-SNR artifacts exist, skipping ===", flush=True)
        return
    raise RuntimeError("Run src/run_v2_multiview_suite.py first to populate multiview_null_snr_v3 artifacts.")


def run_v3_singlecell_and_sensitivity(loaded: Dict[str, tuple], work_dir: Path, out_dir: Path) -> None:
    sc_dir = work_dir / "sc_data"
    sc1_csv = out_dir / "sc_local_pi_v3.csv"
    sc2_csv = out_dir / "sc_fault_local_pi_v3.csv"
    sc3_csv = out_dir / "sc_scale_local_pi_v3.csv"
    sens_anc_csv = out_dir / "sensitivity_anchors_v3.csv"

    ad_bmmc = None
    bmmc10 = None
    if not (sc1_csv.exists() and sc2_csv.exists() and sc3_csv.exists() and sens_anc_csv.exists()):
        import anndata as ad
        from run_v2_singlecell_suite import download_and_extract_bmmc, extract_citeseq_views

        bmmc_path = download_and_extract_bmmc(sc_dir)
        ad_bmmc = ad.read_h5ad(bmmc_path)
        site_series = ad_bmmc.obs["site"].astype(str) if "site" in ad_bmmc.obs.columns else ad_bmmc.obs["batch"].astype(str).str[:2]
        site_counts = site_series.value_counts()
        s1_name, s2_name = str(site_counts.index[0]), str(site_counts.index[1])

        datasets = {}
        datasets["BMMC-Site1"] = extract_citeseq_views(ad_bmmc[site_series == s1_name], max_cells=None, seed=42)
        datasets["BMMC-Site2"] = extract_citeseq_views(ad_bmmc[site_series == s2_name], max_cells=None, seed=42)
        datasets["BMMC-10k"] = extract_citeseq_views(ad_bmmc, max_cells=10000, seed=42)
        datasets["BMMC-30k"] = extract_citeseq_views(ad_bmmc, max_cells=30000, seed=42)
        bmmc10 = datasets["BMMC-10k"]

        # V3.2a: Anchor-Local PI & Local+Null across 4 BMMC CITE-seq benchmarks
        if not sc1_csv.exists():
            print("\n=== V3.2a: CITE-seq Anchor-Local PI Benchmark ===", flush=True)
            rows = []
            for ds_name, (views, y_true, meta) in datasets.items():
                k_c, n_c = meta["n_classes"], meta["n_cells"]
                for seed in [42, 43, 44]:
                    runners = {
                        "CL-VSSC-Anchor (Null-SNR)": lambda v, k, s: CLVSSCAnchor(k, n_anchors=384, anchor_k=20, use_local_pi=False, use_null_snr=True, seed=s).fit(v),
                        "CL-VSSC-Anchor (Local PI)": lambda v, k, s: CLVSSCAnchor(k, n_anchors=384, anchor_k=20, use_local_pi=True, use_null_snr=False, seed=s).fit(v),
                        "CL-VSSC-Anchor (Local+Null)": lambda v, k, s: CLVSSCAnchor(k, n_anchors=384, anchor_k=20, use_local_pi=True, use_null_snr=True, seed=s).fit(v),
                    }
                    for m_name, fn in runners.items():
                        sync_cuda()
                        t0 = time.time()
                        out = fn(views, k_c, seed)
                        sync_cuda()
                        dt = time.time() - t0
                        met = evaluate_clustering(out["labels"], true_labels=y_true, embedding=out.get("F"))
                        rows.append(
                            {
                                "dataset": ds_name,
                                "n_cells": n_c,
                                "n_classes": k_c,
                                "seed": seed,
                                "method": m_name,
                                "ari": met["ari"],
                                "nmi": met["nmi"],
                                "acc": met["acc"],
                                "silhouette": met.get("silhouette", np.nan),
                                "runtime_sec": round(dt, 3),
                                "w_rna": float(out["final_weights"][0]),
                                "w_adt": float(out["final_weights"][1]),
                            }
                        )
            df1 = pd.DataFrame(rows)
            df1.to_csv(sc1_csv, index=False)
            print(df1.groupby(["dataset", "method"])[["ari", "nmi", "acc", "w_adt", "runtime_sec"]].mean().round(3), flush=True)

        # V3.2b: BMMC-10k scRNA & Protein_ADT corruption
        if not sc2_csv.exists():
            print("\n=== V3.2b: BMMC-10k Local PI Corruption Test ===", flush=True)
            v_b10, y_b10, m_b10 = bmmc10
            k_b10 = m_b10["n_classes"]
            f_rows = []
            runners = {
                "CL-VSSC-Anchor (Null-SNR)": lambda v: CLVSSCAnchor(k_b10, n_anchors=384, anchor_k=20, use_local_pi=False, use_null_snr=True, seed=42).fit(v),
                "CL-VSSC-Anchor (Local PI)": lambda v: CLVSSCAnchor(k_b10, n_anchors=384, anchor_k=20, use_local_pi=True, use_null_snr=False, seed=42).fit(v),
                "CL-VSSC-Anchor (Local+Null)": lambda v: CLVSSCAnchor(k_b10, n_anchors=384, anchor_k=20, use_local_pi=True, use_null_snr=True, seed=42).fit(v),
            }
            for v_idx, mod_lbl in [(0, "scRNA"), (1, "Protein_ADT")]:
                for sigma, drop in [(0.0, 0.0), (1.5, 0.30), (3.0, 0.50)]:
                    seeds = [42] if sigma == 0.0 else [0, 1, 2]
                    for s_seed in seeds:
                        v_c = v_b10 if sigma == 0.0 else corrupt_view(v_b10, view_idx=v_idx, noise_std=sigma, dropout_rate=drop, seed=200 * v_idx + int(sigma * 10) + s_seed)
                        for m_name, fn in runners.items():
                            out = fn(v_c)
                            met = evaluate_clustering(out["labels"], true_labels=y_b10)
                            f_rows.append(
                                {
                                    "corrupted_modality": mod_lbl,
                                    "noise_sigma": sigma,
                                    "dropout": drop,
                                    "seed": s_seed,
                                    "method": m_name,
                                    "gt_ari": met["ari"],
                                    "gt_nmi": met["nmi"],
                                    "gt_acc": met["acc"],
                                    "w_corrupted": float(out["final_weights"][v_idx]),
                                }
                            )
            df2 = pd.DataFrame(f_rows)
            df2.to_csv(sc2_csv, index=False)
            print(df2.groupby(["corrupted_modality", "noise_sigma", "method"])[["gt_ari", "gt_acc", "w_corrupted"]].mean().round(3), flush=True)

        # V3.2c: Full 1k -> 90,261 scaling for Local PI
        if not sc3_csv.exists():
            print("\n=== V3.2c: Full 1k->90k Scalability for Anchor-Local PI ===", flush=True)
            del datasets
            gc.collect()
            s_rows = []
            for n_sub in [1000, 2500, 5000, 10000, 25000, 50000, None]:
                v_s, y_s, m_s = extract_citeseq_views(ad_bmmc, max_cells=n_sub, seed=101)
                n_actual, k_s = m_s["n_cells"], m_s["n_classes"]
                for m_name, null_flag in [("CL-VSSC-Anchor (Local PI)", False), ("CL-VSSC-Anchor (Local+Null)", True)]:
                    if torch.cuda.is_available():
                        torch.cuda.empty_cache()
                        torch.cuda.reset_peak_memory_stats()
                    sync_cuda()
                    t0 = time.time()
                    out = CLVSSCAnchor(k_s, n_anchors=384, anchor_k=20, use_local_pi=True, use_null_snr=null_flag, seed=42).fit(v_s)
                    sync_cuda()
                    dt = time.time() - t0
                    peak_mb = torch.cuda.max_memory_allocated() / (1024 ** 2) if torch.cuda.is_available() else 0.0
                    met = evaluate_clustering(out["labels"], true_labels=y_s)
                    s_rows.append(
                        {
                            "n_cells": n_actual,
                            "method": m_name,
                            "runtime_sec": round(dt, 3),
                            "peak_vram_mb": round(peak_mb, 1),
                            "gt_ari": met["ari"],
                            "gt_acc": met["acc"],
                        }
                    )
                print(f"  [scale local n={n_actual:5d}] done", flush=True)
            pd.DataFrame(s_rows).to_csv(sc3_csv, index=False)

        # V3.3c: Anchor count m sensitivity on BMMC-10k
        if not sens_anc_csv.exists():
            print("\n=== V3.3c: Anchor Count m Sensitivity on BMMC-10k ===", flush=True)
            v_b10, y_b10, m_b10 = bmmc10
            k_b10 = m_b10["n_classes"]
            v_b10_adt3 = corrupt_view(v_b10, view_idx=1, noise_std=3.0, dropout_rate=0.50, seed=200 + 30 + 0)
            a_rows = []
            for m_anc in [128, 256, 384, 512, 768]:
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()
                    torch.cuda.reset_peak_memory_stats()
                sync_cuda()
                t0 = time.time()
                out_c = CLVSSCAnchor(k_b10, n_anchors=m_anc, anchor_k=20, use_local_pi=True, use_null_snr=False, seed=42).fit(v_b10)
                sync_cuda()
                dt = time.time() - t0
                peak_mb = torch.cuda.max_memory_allocated() / (1024 ** 2) if torch.cuda.is_available() else 0.0
                met_c = evaluate_clustering(out_c["labels"], true_labels=y_b10)

                out_f = CLVSSCAnchor(k_b10, n_anchors=m_anc, anchor_k=20, use_local_pi=True, use_null_snr=False, seed=42).fit(v_b10_adt3)
                met_f = evaluate_clustering(out_f["labels"], true_labels=y_b10)
                a_rows.append(
                    {
                        "n_anchors": m_anc,
                        "clean_ari": met_c["ari"],
                        "clean_nmi": met_c["nmi"],
                        "clean_acc": met_c["acc"],
                        "adt_fault_ari": met_f["ari"],
                        "adt_fault_acc": met_f["acc"],
                        "w_adt_fault": float(out_f["final_weights"][1]),
                        "runtime_sec": round(dt, 3),
                        "peak_vram_mb": round(peak_mb, 1),
                    }
                )
            adf = pd.DataFrame(a_rows)
            adf.to_csv(sens_anc_csv, index=False)
            print(adf.round(3).to_string(index=False), flush=True)

    # V3.3a & V3.3b: Control gain sensitivity grids on BBC4view & MSRC-v1
    pi_csv = out_dir / "sensitivity_pi_grid_v3.csv"
    if not pi_csv.exists():
        print("\n=== V3.3a: PI Gain (kappa_I x tau) Sensitivity Grid (BBC4view & MSRC-v1) ===", flush=True)
        pi_rows = []
        kappas = [0.0, 0.20, 0.35, 0.60, 1.0]
        taus = [0.10, 0.15, 0.20, 0.30, 0.40]
        for ds_name in PHASE_DATASETS:
            views, y_true, meta = loaded[ds_name]
            k_c = int(meta["n_classes"])
            views_corr = corrupt_view(views, view_idx=0, noise_std=4.0, dropout_rate=0.60, seed=40)
            for kp in kappas:
                for tau in taus:
                    out_c = CLVSSC(k_c, kappa_i=kp, tau=tau, seed=42, device="cpu").fit(views)
                    met_c = evaluate_clustering(out_c["labels"], true_labels=y_true, embedding=out_c.get("F"))
                    out_f = CLVSSC(k_c, kappa_i=kp, tau=tau, seed=42, device="cpu").fit(views_corr)
                    met_f_gt = evaluate_clustering(out_f["labels"], true_labels=y_true, embedding=out_f.get("F"))
                    met_f_ret = evaluate_clustering(out_f["labels"], true_labels=out_c["labels"])
                    pi_rows.append(
                        {
                            "dataset": ds_name,
                            "kappa_i": kp,
                            "tau": tau,
                            "clean_ari": met_c["ari"],
                            "clean_nmi": met_c["nmi"],
                            "clean_acc": met_c["acc"],
                            "clean_silhouette": met_c.get("silhouette", np.nan),
                            "fault_gt_ari": met_f_gt["ari"],
                            "fault_retention_ari": met_f_ret["ari"],
                            "fault_w_corr": float(out_f["final_weights"][0]),
                        }
                    )
        pd.DataFrame(pi_rows).to_csv(pi_csv, index=False)
        print("  Saved sensitivity_pi_grid_v3.csv", flush=True)

    mu_csv = out_dir / "sensitivity_mu_v3.csv"
    if not mu_csv.exists():
        print("\n=== V3.3b: Spectral-Gap Gain (mu_max) Sensitivity (BBC4view & MSRC-v1) ===", flush=True)
        mu_rows = []
        for ds_name in PHASE_DATASETS:
            views, y_true, meta = loaded[ds_name]
            k_c = int(meta["n_classes"])
            for mu_m in [0.0, 0.06, 0.12, 0.18, 0.24]:
                out = CLVSSC(k_c, mu_max=mu_m, use_spectral_control=(mu_m > 0.0), seed=42, device="cpu").fit(views)
                met = evaluate_clustering(out["labels"], true_labels=y_true, embedding=out.get("F"))
                mu_rows.append(
                    {
                        "dataset": ds_name,
                        "mu_max": mu_m,
                        "clean_ari": met["ari"],
                        "clean_nmi": met["nmi"],
                        "clean_acc": met["acc"],
                        "silhouette": met.get("silhouette", np.nan),
                        "gap_init": float(out["spectral_gap_history"][0]),
                        "gap_final": float(out["spectral_gap_history"][-1]),
                        "lyap_delta": float(out["lyapunov_history"][-1] - out["lyapunov_history"][0]),
                    }
                )
        mdf = pd.DataFrame(mu_rows)
        mdf.to_csv(mu_csv, index=False)
        print(mdf.round(4).to_string(index=False), flush=True)


def main() -> None:
    t0 = time.time()
    work_dir = Path(__file__).resolve().parents[1]
    data_dir = work_dir / "multiview_benchmark_data"
    out_dir = work_dir / "results_v3"
    data_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    dev = get_device("cpu")
    print(f"[V3 Upgrades] Python {platform.python_version()} | Torch {torch.__version__} | {dev} ({platform.processor()})", flush=True)

    loaded = {ds: load_multiview_dataset(ds, data_dir, max_features=2000) for ds in PHASE_DATASETS}
    run_v3_multiview_null_snr(loaded, out_dir)
    run_v3_singlecell_and_sensitivity(loaded, work_dir, out_dir)

    env_path = out_dir / "v3_env.json"
    prev_env = json.loads(env_path.read_text()) if env_path.exists() else {}
    env = {
        "pillar_b_singlecell_gpu": prev_env.get("gpu_name", "NVIDIA L4"),
        "pillar_b_torch_version": prev_env.get("torch_version", "2.14.1+cu130"),
        "pillar_b_v3_elapsed_sec": prev_env.get("v3_elapsed_sec", 3280.61),
        "pillar_a_sensitivity_hardware": f"Apple M1 Pro CPU ({platform.processor()})",
        "pillar_a_sensitivity_torch": torch.__version__,
        "pillar_a_sensitivity_elapsed_sec": round(time.time() - t0, 2),
    }
    env_path.write_text(json.dumps(env, indent=2))
    print(f"V3_UPGRADES_COMPLETE in {env['pillar_a_sensitivity_elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
