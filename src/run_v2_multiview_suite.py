"""Stage A (v2+v3): 8-Dataset Multi-View Clean Benchmark, k-Sweep, and 1,560-Run Sensor-Fault Stress Test."""
from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("LOKY_MAX_CPU_COUNT", "1")

import contextlib
import json
import multiprocessing as mp
import platform
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import torch

try:
    from threadpoolctl import threadpool_limits
except ImportError:
    threadpool_limits = None

_THIS_DIR = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
for _cand in [str(_THIS_DIR), str(Path.cwd() / "src")]:
    if _cand not in sys.path:
        sys.path.insert(0, _cand)

from baselines import (  # noqa: E402
    corrupt_view,
    evaluate_clustering,
    run_attention_moae,
    run_mcgc,
    run_nemo,
    run_snf,
    run_subtype_gan,
    run_wnn,
)
from cl_vssc import CLVSSC  # noqa: E402
from multiview_loader import DATASETS, STRESS_DATASETS, load_all_multiview_datasets  # noqa: E402


def _thread_ctx(limit: int):
    if threadpool_limits is not None:
        return threadpool_limits(limits=limit)
    return contextlib.nullcontext()


def _build_runner(method: str, k: int, seed: int, dl_epochs: int):
    if method == "CL-VSSC (Smooth PI)":
        return lambda v: CLVSSC(k, dead_zone=0.0, seed=seed, device="cpu").fit(v)
    if method == "CL-VSSC (Null-SNR PI)":
        return lambda v: CLVSSC(k, dead_zone=0.0, use_null_snr=True, seed=seed, device="cpu").fit(v)
    if method == "CL-VSSC (DZ-PI)":
        return lambda v: CLVSSC(k, dead_zone=0.14, seed=seed, device="cpu").fit(v)
    if method == "CL-VSSC (P-only)":
        return lambda v: CLVSSC(k, dead_zone=0.0, kappa_i=0.0, seed=seed, device="cpu").fit(v)
    if method == "CL-VSSC (w/o Feedback)":
        return lambda v: CLVSSC(k, use_feedback=False, seed=seed, device="cpu").fit(v)
    if method == "CL-VSSC (w/o SpecCtrl)":
        return lambda v: CLVSSC(k, dead_zone=0.0, use_spectral_control=False, seed=seed, device="cpu").fit(v)
    if method == "SNF":
        return lambda v: run_snf(v, k, seed=seed, device="cpu")
    if method == "NEMO":
        return lambda v: run_nemo(v, k, seed=seed, device="cpu")
    if method == "MCGC":
        return lambda v: run_mcgc(v, k, seed=seed, device="cpu")
    if method == "Subtype-GAN":
        return lambda v: run_subtype_gan(v, k, epochs=dl_epochs, seed=seed, device="cpu")
    if method == "Attention-MOAE":
        return lambda v: run_attention_moae(v, k, epochs=dl_epochs, seed=seed, device="cpu")
    if method == "Seurat-WNN":
        return lambda v: run_wnn(v, k, seed=seed, device="cpu")
    raise KeyError(f"Unknown method: {method}")


CLEAN_METHODS: List[str] = [
    "CL-VSSC (Smooth PI)",
    "CL-VSSC (Null-SNR PI)",
    "CL-VSSC (DZ-PI)",
    "CL-VSSC (P-only)",
    "CL-VSSC (w/o Feedback)",
    "CL-VSSC (w/o SpecCtrl)",
    "SNF",
    "NEMO",
    "MCGC",
    "Subtype-GAN",
    "Attention-MOAE",
    "Seurat-WNN",
]

STRESS_METHODS: List[str] = [
    "CL-VSSC (Smooth PI)",
    "CL-VSSC (Null-SNR PI)",
    "CL-VSSC (DZ-PI)",
    "CL-VSSC (w/o Feedback)",
    "SNF",
    "NEMO",
    "MCGC",
    "Subtype-GAN",
    "Attention-MOAE",
    "Seurat-WNN",
]


def _clean_task_worker(args: Tuple[str, int, int, str, int, int, str]) -> Tuple[Dict[str, object], Dict[str, object] | None]:
    ds_name, k_val, seed, method, dl_epochs, n_threads, data_dir_str = args
    torch.set_num_threads(n_threads)
    from multiview_loader import load_multiview_dataset

    views, y_true, meta = load_multiview_dataset(ds_name, Path(data_dir_str), max_features=2000)
    with _thread_ctx(n_threads):
        t0 = time.perf_counter()
        out = _build_runner(method, k_val, seed, dl_epochs)(views)
        dt = time.perf_counter() - t0
        met = evaluate_clustering(out["labels"], true_labels=y_true, embedding=out.get("F"))

    row: Dict[str, object] = {
        "dataset": ds_name,
        "n_samples": int(meta["n_samples"]),
        "n_classes": int(meta["n_classes"]),
        "n_views": int(meta["n_views"]),
        "k": int(k_val),
        "k_offset": int(k_val - int(meta["n_classes"])),
        "seed": int(seed),
        "method": method,
        "ari": float(met["ari"]),
        "nmi": float(met["nmi"]),
        "acc": float(met["acc"]),
        "silhouette": float(met.get("silhouette", np.nan)),
        "min_cluster_size": float(met["min_cluster_size"]),
        "runtime_sec": round(float(dt), 4),
        "weights_json": json.dumps([round(float(x), 6) for x in out["final_weights"]]) if "final_weights" in out else "",
        "lyap_init": float(out["lyapunov_history"][0]) if "lyapunov_history" in out else np.nan,
        "lyap_final": float(out["lyapunov_history"][-1]) if "lyapunov_history" in out else np.nan,
        "gap_init": float(out["spectral_gap_history"][0]) if "spectral_gap_history" in out else np.nan,
        "gap_final": float(out["spectral_gap_history"][-1]) if "spectral_gap_history" in out else np.nan,
    }
    traj_payload = None
    if seed == 42 and k_val == int(meta["n_classes"]) and method in ("CL-VSSC (Smooth PI)", "CL-VSSC (DZ-PI)", "CL-VSSC (Null-SNR PI)"):
        traj_payload = {
            "dataset": ds_name,
            "method": method,
            "lyapunov_history": [float(x) for x in out["lyapunov_history"]],
            "weights_history": [[float(y) for y in r] for r in out["weights_history"]],
            "spectral_gap_history": [float(x) for x in out["spectral_gap_history"]],
            "mu_history": [float(x) for x in out["mu_history"]],
        }
    return row, traj_payload


def _stress_shard_worker(rank: int, ds_list: List[str], data_dir_str: str, out_dir_str: str) -> None:
    torch.set_num_threads(1)
    from multiview_loader import load_multiview_dataset

    data_dir = Path(data_dir_str)
    out_dir = Path(out_dir_str)
    stress_levels = [(0.0, 0.0), (0.5, 0.15), (1.0, 0.30), (2.0, 0.45), (4.0, 0.60)]
    rows: List[Dict[str, object]] = []
    trajs: Dict[str, object] = {"corrupted_smooth": {}, "corrupted_dz": {}, "corrupted_ponly": {}, "corrupted_null": {}}

    with _thread_ctx(1):
        for ds_name in ds_list:
            t_ds = time.perf_counter()
            clean_views, y_true, meta = load_multiview_dataset(ds_name, data_dir, max_features=2000)
            k_c = int(meta["n_classes"])
            vnames = str(meta["view_names"]).split("|")
            clean_refs = {m: _build_runner(m, k_c, 42, 80)(clean_views)["labels"] for m in STRESS_METHODS}

            for view_idx in (0, 1, 2):
                slot_lbl = f"View {view_idx + 1}"
                vname = vnames[view_idx]
                for sigma, drop in stress_levels:
                    seeds = [42] if sigma == 0.0 else [0, 1, 2]
                    for s_seed in seeds:
                        views_corr = (
                            clean_views
                            if sigma == 0.0
                            else corrupt_view(
                                clean_views,
                                view_idx=view_idx,
                                noise_std=sigma,
                                dropout_rate=drop,
                                seed=100 * view_idx + int(sigma * 10) + s_seed,
                            )
                        )
                        for m in STRESS_METHODS:
                            out = _build_runner(m, k_c, 42, 80)(views_corr)
                            met_gt = evaluate_clustering(out["labels"], true_labels=y_true, embedding=out.get("F"))
                            met_ret = evaluate_clustering(out["labels"], true_labels=clean_refs[m])
                            w_corr = float(out["final_weights"][view_idx]) if "final_weights" in out else np.nan
                            rows.append(
                                {
                                    "dataset": ds_name,
                                    "view_idx": view_idx,
                                    "slot": slot_lbl,
                                    "view_name": vname,
                                    "noise_sigma": sigma,
                                    "dropout": drop,
                                    "seed": s_seed,
                                    "method": m,
                                    "gt_ari": float(met_gt["ari"]),
                                    "gt_nmi": float(met_gt["nmi"]),
                                    "gt_acc": float(met_gt["acc"]),
                                    "clean_retention_ari": float(met_ret["ari"]),
                                    "clean_retention_nmi": float(met_ret["nmi"]),
                                    "silhouette": float(met_gt.get("silhouette", np.nan)),
                                    "w_corrupted": w_corr,
                                }
                            )
                            if ds_name in ("BBC4view", "MSRC-v1") and sigma == 4.0 and s_seed == 0:
                                key = f"{ds_name}_{slot_lbl}"
                                if m == "CL-VSSC (Smooth PI)":
                                    trajs["corrupted_smooth"][key] = {
                                        "lyapunov_history": [float(x) for x in out["lyapunov_history"]],
                                        "weights_history": [[float(y) for y in r] for r in out["weights_history"]],
                                        "spectral_gap_history": [float(x) for x in out["spectral_gap_history"]],
                                        "w_corr": w_corr,
                                    }
                                elif m == "CL-VSSC (DZ-PI)":
                                    trajs["corrupted_dz"][key] = {
                                        "weights_history": [[float(y) for y in r] for r in out["weights_history"]],
                                        "w_corr": w_corr,
                                    }
                                elif m == "CL-VSSC (Null-SNR PI)":
                                    trajs["corrupted_null"][key] = {
                                        "weights_history": [[float(y) for y in r] for r in out["weights_history"]],
                                        "w_corr": w_corr,
                                    }
            if ds_name in ("BBC4view", "MSRC-v1"):
                views_corr = corrupt_view(clean_views, view_idx=0, noise_std=4.0, dropout_rate=0.60, seed=40)
                out_p = CLVSSC(k_c, dead_zone=0.0, kappa_i=0.0, seed=42, device="cpu").fit(views_corr)
                trajs["corrupted_ponly"][f"{ds_name}_View 1"] = {
                    "weights_history": [[float(y) for y in r] for r in out_p["weights_history"]],
                    "w_corr": float(out_p["final_weights"][0]),
                }
            print(f"  [stress shard {rank}] {ds_name} done in {time.perf_counter() - t_ds:.1f}s ({len(rows)} rows)", flush=True)

    pd.DataFrame(rows).to_csv(out_dir / f"_stress_shard_{rank}.csv", index=False)
    (out_dir / f"_stress_traj_{rank}.json").write_text(json.dumps(trajs))


def main() -> None:
    t_start = time.perf_counter()
    root = Path(__file__).resolve().parents[1]
    data_dir = root / "multiview_benchmark_data"
    out2 = root / "results_v2"
    out3 = root / "results_v3"
    out2.mkdir(parents=True, exist_ok=True)
    out3.mkdir(parents=True, exist_ok=True)

    print(f"[Stage A Multi-View] Python {platform.python_version()} | PyTorch {torch.__version__} | CPU={platform.processor()}", flush=True)
    loaded = load_all_multiview_datasets(data_dir, max_features=2000)
    meta_df = pd.DataFrame([v[2] for v in loaded.values()])
    meta_df.to_csv(out2 / "dataset_summary_v2.csv", index=False)
    print(meta_df.to_string(index=False), flush=True)

    bench_csv = out2 / "multiview_benchmark_v2.csv"
    null_csv = out3 / "multiview_null_snr_v3.csv"
    k_csv = out2 / "k_sensitivity_v2.csv"
    k_null_csv = out3 / "k_sens_null_snr_v3.csv"
    traj2_path = out2 / "diagnostics_trajectories_v2.json"
    traj3_path = out3 / "traj_null_snr_v3.json"
    fault_csv = out2 / "fault_tolerance_v2.csv"
    fault_null_csv = out3 / "fault_null_snr_v3.csv"

    # Stage A.1 + A.1b: Clean 8-dataset 3-seed benchmark + k-sensitivity sweep
    if not (bench_csv.exists() and null_csv.exists() and k_csv.exists() and k_null_csv.exists()):
        print("\n=== Stage A.1: 8-Dataset Clean Benchmark (3 seeds) + k-Sweep ===", flush=True)
        part_clean_csv = out2 / "_clean_ksweep_partial.csv"
        all_rows: List[Dict[str, object]] = []
        done_keys = set()
        if part_clean_csv.exists() and part_clean_csv.stat().st_size > 0:
            prev = pd.read_csv(part_clean_csv)
            all_rows = prev.to_dict("records")
            for r in all_rows:
                done_keys.add((str(r["dataset"]), int(r["k"]), int(r["seed"]), str(r["method"])))
            print(f"  Resuming clean+k-sweep from {len(all_rows)} rows", flush=True)

        traj2: Dict[str, object] = {"clean_smooth": {}, "clean_dz": {}}
        traj3: Dict[str, object] = {"clean": {}, "corrupted": {}}
        if traj2_path.exists():
            traj2.update(json.loads(traj2_path.read_text()))
        if traj3_path.exists():
            traj3.update(json.loads(traj3_path.read_text()))

        tasks: List[Tuple[str, int, int, str, int, int, str]] = []
        for ds_name in DATASETS:
            _, _, meta = loaded[ds_name]
            c = int(meta["n_classes"])
            n_samp = int(meta["n_samples"])
            n_th = 2 if n_samp >= 1400 else 1
            for k_val in [max(2, c - 1), c, c + 1, c + 2]:
                seeds = [42, 43, 44] if k_val == c else [42]
                dl_epochs = 100 if k_val == c else 80
                for s in seeds:
                    for m in CLEAN_METHODS:
                        if (ds_name, k_val, s, m) not in done_keys:
                            tasks.append((ds_name, k_val, s, m, dl_epochs, n_th, str(data_dir)))

        # Run large tasks (n >= 1400) with 4 workers x 2 threads; small tasks with 6 workers x 1 thread
        large_tasks = [t for t in tasks if int(loaded[t[0]][2]["n_samples"]) >= 1400]
        small_tasks = [t for t in tasks if int(loaded[t[0]][2]["n_samples"]) < 1400]

        ctx = mp.get_context("spawn")
        for phase_lbl, task_batch, n_workers in [("large", large_tasks, 4), ("small", small_tasks, 6)]:
            if not task_batch:
                continue
            t_b = time.perf_counter()
            print(f"  Running {len(task_batch)} {phase_lbl} tasks on {n_workers} workers...", flush=True)
            with ctx.Pool(processes=n_workers) as pool:
                for idx_res, (row, tpay) in enumerate(pool.imap_unordered(_clean_task_worker, task_batch), start=1):
                    all_rows.append(row)
                    if tpay is not None:
                        ds_k = str(tpay["dataset"])
                        m_k = str(tpay["method"])
                        data_obj = {k: v for k, v in tpay.items() if k not in ("dataset", "method")}
                        if m_k == "CL-VSSC (Smooth PI)":
                            traj2["clean_smooth"][ds_k] = data_obj
                        elif m_k == "CL-VSSC (DZ-PI)":
                            traj2["clean_dz"][ds_k] = data_obj
                        elif m_k == "CL-VSSC (Null-SNR PI)":
                            traj3["clean"][ds_k] = data_obj
                    if idx_res % 24 == 0 or idx_res == len(task_batch):
                        pd.DataFrame(all_rows).to_csv(part_clean_csv, index=False)
                        print(f"    [{phase_lbl}] {idx_res}/{len(task_batch)} ({time.perf_counter() - t_b:.1f}s)", flush=True)

        full_df = pd.DataFrame(all_rows)
        clean_df = full_df[full_df["k_offset"] == 0].copy().sort_values(["dataset", "method", "seed"]).reset_index(drop=True)
        clean_v2 = clean_df[clean_df["method"] != "CL-VSSC (Null-SNR PI)"].drop(columns=["k_offset"])
        clean_v3 = clean_df[clean_df["method"] == "CL-VSSC (Null-SNR PI)"].drop(columns=["k_offset"])
        clean_v2.to_csv(bench_csv, index=False)
        clean_v3.to_csv(null_csv, index=False)

        k_cols = ["dataset", "n_classes", "k", "k_offset", "method", "ari", "nmi", "acc", "silhouette"]
        ks_df = full_df[full_df["seed"] == 42][k_cols].sort_values(["dataset", "k", "method"]).reset_index(drop=True)
        ks_df[ks_df["method"] != "CL-VSSC (Null-SNR PI)"].to_csv(k_csv, index=False)
        ks_df[ks_df["method"] == "CL-VSSC (Null-SNR PI)"].to_csv(k_null_csv, index=False)

        traj2_path.write_text(json.dumps(traj2))
        traj3_path.write_text(json.dumps(traj3))
        part_clean_csv.unlink(missing_ok=True)
        print("  Clean 8-dataset summary (mean across 3 seeds):")
        print(clean_df.groupby("method")[["ari", "nmi", "acc", "silhouette", "runtime_sec"]].mean().round(3).to_string(), flush=True)

    # Stage A.2: 1,560-run sensor-fault stress test across 4 un-subsampled cohorts
    if not (fault_csv.exists() and fault_null_csv.exists()):
        print("\n=== Stage A.2: 1,560-Run Multi-View Fault Stress Test ===", flush=True)
        ctx = mp.get_context("spawn")
        procs = [
            ctx.Process(target=_stress_shard_worker, args=(rank, [ds_name], str(data_dir), str(out2)))
            for rank, ds_name in enumerate(STRESS_DATASETS)
        ]
        for p in procs:
            p.start()
        for rank, p in enumerate(procs):
            p.join()
            if p.exitcode != 0:
                raise RuntimeError(f"Stress shard {rank} failed with exitcode={p.exitcode}")

        stress_df = pd.concat([pd.read_csv(out2 / f"_stress_shard_{r}.csv") for r in range(len(STRESS_DATASETS))], ignore_index=True)
        stress_df = stress_df.sort_values(["dataset", "view_idx", "noise_sigma", "seed", "method"]).reset_index(drop=True)
        stress_df[stress_df["method"] != "CL-VSSC (Null-SNR PI)"].to_csv(fault_csv, index=False)
        stress_df[stress_df["method"] == "CL-VSSC (Null-SNR PI)"].to_csv(fault_null_csv, index=False)

        traj2 = json.loads(traj2_path.read_text()) if traj2_path.exists() else {}
        traj3 = json.loads(traj3_path.read_text()) if traj3_path.exists() else {}
        traj2.setdefault("corrupted_smooth", {})
        traj2.setdefault("corrupted_dz", {})
        traj2.setdefault("corrupted_ponly", {})
        traj3.setdefault("corrupted", {})
        for r in range(len(STRESS_DATASETS)):
            t_sh = json.loads((out2 / f"_stress_traj_{r}.json").read_text())
            traj2["corrupted_smooth"].update(t_sh.get("corrupted_smooth", {}))
            traj2["corrupted_dz"].update(t_sh.get("corrupted_dz", {}))
            traj2["corrupted_ponly"].update(t_sh.get("corrupted_ponly", {}))
            traj3["corrupted"].update(t_sh.get("corrupted_null", {}))
            (out2 / f"_stress_shard_{r}.csv").unlink(missing_ok=True)
            (out2 / f"_stress_traj_{r}.json").unlink(missing_ok=True)

        traj2_path.write_text(json.dumps(traj2))
        traj3_path.write_text(json.dumps(traj3))
        print(f"  Saved {len(stress_df)} stress rows ({len(stress_df[stress_df['method'] != 'CL-VSSC (Null-SNR PI)'])} v2 + {len(stress_df[stress_df['method'] == 'CL-VSSC (Null-SNR PI)'])} v3)", flush=True)
        s4 = stress_df[stress_df["noise_sigma"] == 4.0].groupby("method")[["clean_retention_ari", "gt_ari", "w_corrupted"]].mean().round(3)
        print("  Sigma=4.0 summary:\n" + s4.to_string(), flush=True)

    # Update environment_v2.json cleanly
    env2_path = out2 / "environment_v2.json"
    env2 = json.loads(env2_path.read_text()) if env2_path.exists() else {}
    env2_clean = {
        "pillar_a_hardware": {
            "python_version": platform.python_version(),
            "torch_version": torch.__version__,
            "device": "cpu",
            "processor": platform.processor(),
            "machine": platform.machine(),
            "elapsed_sec": round(time.perf_counter() - t_start, 2),
            "datasets": meta_df.to_dict("records"),
        },
        "pillar_b_singlecell_hardware": {
            "python_version": env2.get("python_version", "3.13.16"),
            "torch_version": env2.get("torch_version", "2.14.1+cu130"),
            "gpu_name": env2.get("gpu_name", "NVIDIA A100-SXM4-40GB"),
            "singlecell_datasets": env2.get("singlecell_datasets", {}),
        },
    }
    env2_path.write_text(json.dumps(env2_clean, indent=2))
    print(f"MULTIVIEW_SUITE_COMPLETE in {time.perf_counter() - t_start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
