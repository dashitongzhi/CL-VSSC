"""Phase-2 Standalone 10-Seed CUDA (NVIDIA L4) N=200,000 Benchmark & Anchor-Subspace Davis-Kahan Tightness."""
from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")
os.environ.setdefault("LOKY_MAX_CPU_COUNT", "2")

import contextlib
import gc
import json
import platform
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
import torch

try:
    import anndata as ad
except ImportError:
    ad = None

try:
    from threadpoolctl import threadpool_limits
except ImportError:
    threadpool_limits = None

_THIS_DIR = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
for _cand in [str(_THIS_DIR), "/content/paper2", "/content", str(Path.cwd() / "src")]:
    if _cand not in sys.path:
        sys.path.insert(0, _cand)

from baselines import corrupt_view, evaluate_clustering  # noqa: E402
from cl_vssc import CLVSSCAnchor, get_device  # noqa: E402


def _thread_ctx():
    if threadpool_limits is not None:
        return threadpool_limits(limits=2)
    return contextlib.nullcontext()


def _sync_cuda() -> None:
    if torch.cuda.is_available():
        torch.cuda.synchronize()


def _query_nvidia_smi() -> str:
    try:
        out = subprocess.check_output(
            [
                "nvidia-smi",
                "--query-gpu=name,memory.used,memory.total,utilization.gpu,driver_version",
                "--format=csv,noheader",
            ],
            text=True,
            timeout=5,
        )
        return out.strip()
    except Exception:
        return "unavailable"


def _check_vram_guard(max_frac: float = 0.85) -> Tuple[float, float]:
    try:
        out = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=memory.used,memory.total", "--format=csv,noheader,nounits"],
            text=True,
            timeout=5,
        ).strip()
        used_s, tot_s = out.splitlines()[0].split(",")
        used, tot = float(used_s.strip()), float(tot_s.strip())
        if used / max(1.0, tot) > max_frac:
            raise RuntimeError(
                f"Shared GPU VRAM usage {used:.0f}/{tot:.0f} MiB exceeds {max_frac*100:.0f}% safety threshold."
            )
        return used, tot
    except RuntimeError:
        raise
    except Exception:
        return 0.0, 0.0


def _bh_fdr(p_vals: List[float]) -> List[float]:
    m = len(p_vals)
    order = np.argsort(p_vals)
    q_sorted = np.empty(m, dtype=np.float64)
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        val = min(prev, p_vals[order[rank]] * m / float(rank + 1))
        q_sorted[rank] = val
        prev = val
    q = np.empty(m, dtype=np.float64)
    q[order] = np.clip(q_sorted, 0.0, 1.0)
    return [float(x) for x in q]


def _orthonormal_sin_theta(A: np.ndarray, B: np.ndarray) -> float:
    q_a, _ = np.linalg.qr(A.astype(np.float64), mode="reduced")
    q_b, _ = np.linalg.qr(B.astype(np.float64), mode="reduced")
    sv = np.linalg.svd(q_a.T @ q_b, compute_uv=False)
    sv = np.clip(sv, 0.0, 1.0)
    k = min(A.shape[1], B.shape[1])
    return float(np.sqrt(max(0.0, float(k) - float(np.sum(sv ** 2)))))


def _exact_anchor_spectral_metrics(
    bt0_np: np.ndarray,
    f0_np: np.ndarray,
    u0_np: np.ndarray,
    evals0: np.ndarray,
    bt_np: np.ndarray,
    f_np: np.ndarray,
    u_np: np.ndarray,
    evals: np.ndarray,
    r_lin: int,
    dev: torch.device,
) -> Dict[str, object]:
    """Exact O(N m^2 + m^3) spectral operator discrepancy and Davis-Kahan bounds (zero N x N matrix)."""
    m = bt0_np.shape[1]
    c_full = f0_np.shape[1]

    # Exact ||L - L*||_2 = ||Bt Bt^T - Bt0 Bt0^T||_2 via thin QR on [Bt, Bt0] in float32 on GPU -> (2m x 2m) eigh
    bt0_t = torch.from_numpy(bt0_np).to(dev)
    bt_t = torch.from_numpy(bt_np).to(dev)
    f0_t = torch.from_numpy(f0_np).to(dev)

    m_cat = torch.cat([bt_t, bt0_t], dim=1)  # (N, 2m) ~ 614 MB
    _, r_mat = torch.linalg.qr(m_cat, mode="reduced")
    del m_cat
    r_f64 = r_mat.double()
    del r_mat
    sign_vec = torch.cat([torch.ones(m, dtype=torch.float64, device=dev), -torch.ones(m, dtype=torch.float64, device=dev)])
    r_signed = r_f64 * sign_vec[None, :]
    k_mat = r_signed @ r_f64.T
    k_mat = 0.5 * (k_mat + k_mat.T)
    eigs_diff = torch.linalg.eigvalsh(k_mat)
    dl_2_exact = float(eigs_diff.abs().max().item())
    del k_mat, r_f64, r_signed, eigs_diff

    # Projected operator residual ||(L - L*) F0||_F = ||Bt0 (Bt0^T F0) - Bt (Bt^T F0)||_F
    # Re-orthonormalize F0 in float32/64? Bt is applied to orthonormal F0 columns
    q0_full, _ = torch.linalg.qr(f0_t, mode="reduced")
    diff_f45 = bt0_t @ (bt0_t.T @ q0_full) - bt_t @ (bt_t.T @ q0_full)
    proj_res_f45 = float(diff_f45.pow(2).sum().sqrt().item())
    proj_res_flin = float(diff_f45[:, :r_lin].pow(2).sum().sqrt().item())
    del diff_f45, q0_full, bt0_t, bt_t, f0_t
    if torch.cuda.is_available():
        torch.cuda.empty_cache()

    sin_f45 = _orthonormal_sin_theta(f0_np, f_np)
    sin_uanc45 = _orthonormal_sin_theta(u0_np, u_np)
    sin_flin = _orthonormal_sin_theta(f0_np[:, :r_lin], f_np[:, :r_lin])

    gap_clean_45 = float(evals0[c_full] - evals0[c_full - 1]) if len(evals0) > c_full else 0.0
    gap_clean_lin = float(evals0[r_lin] - evals0[r_lin - 1])
    gap_obs_lin = float(evals[r_lin] - evals0[r_lin - 1])
    b_dk_proj_lin = float(proj_res_flin / gap_obs_lin) if gap_obs_lin > 1e-12 else float("inf")
    dk_weyl_non_vacuous_lin = bool(dl_2_exact < gap_clean_lin)
    b_dk_weyl_lin = float(proj_res_flin / (gap_clean_lin - dl_2_exact)) if dl_2_exact < gap_clean_lin else float("nan")

    return {
        "dL_2_exact": round(dl_2_exact, 6),
        "sin_theta_F45_fro": round(sin_f45, 6),
        "sin_theta_Uanc45_fro": round(sin_uanc45, 6),
        "proj_res_F45_fro": round(proj_res_f45, 6),
        "gap_clean_45": round(gap_clean_45, 6),
        "r_lin": int(r_lin),
        "gap_clean_lin": round(gap_clean_lin, 6),
        "gap_dk_obs_lin": round(gap_obs_lin, 6),
        "sin_theta_Flin_fro": round(sin_flin, 6),
        "proj_res_Flin_fro": round(proj_res_flin, 6),
        "b_dk_proj_lin": round(b_dk_proj_lin, 6) if np.isfinite(b_dk_proj_lin) else np.nan,
        "b_dk_weyl_lin": round(b_dk_weyl_lin, 6) if np.isfinite(b_dk_weyl_lin) else np.nan,
        "dk_lin_satisfied": bool(sin_flin <= b_dk_proj_lin + 1e-6),
        "dk_weyl_non_vacuous_lin": dk_weyl_non_vacuous_lin,
    }


def main() -> None:
    t0_all = time.perf_counter()
    torch.set_num_threads(2)

    if Path("/content/paper2").exists():
        work_dir = Path("/content/paper2")
    elif Path("/content").exists():
        work_dir = Path("/content/paper2")
    else:
        work_dir = Path.cwd()

    sc_dir = work_dir / "sc_data"
    out_dir = work_dir / "results_v4"
    sc_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    dev = get_device()
    gpu_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU"
    smi_before = _query_nvidia_smi()
    print(f"[V5 L4 200k Multi-Seed] Python {platform.python_version()} | Torch {torch.__version__} | {dev} ({gpu_name})", flush=True)
    print(f"  nvidia-smi before: {smi_before}", flush=True)

    from run_v2_singlecell_suite import download_and_extract_bmmc, extract_citeseq_views
    from run_v4_a100_control_upgrades import _make_expanded_cohort

    bmmc_path = download_and_extract_bmmc(sc_dir)
    if ad is None:
        raise ImportError("anndata is required to read GSE194122 bmmc_cite.h5ad")
    ad_bmmc = ad.read_h5ad(bmmc_path)
    views_full, y_full, meta_full = extract_citeseq_views(ad_bmmc, max_cells=None, seed=101)
    n_real = int(meta_full["n_cells"])
    k_full = int(meta_full["n_classes"])
    print(f"  Loaded GSE194122 BMMC: n_real={n_real}, K={k_full}, dims={[v.shape[1] for v in views_full]}", flush=True)
    del ad_bmmc
    gc.collect()

    out_csv = out_dir / "gpu_200k_multiseed_tightness_v5.csv"
    part_csv = out_dir / "_gpu_200k_multiseed_partial.csv"
    env_json = out_dir / "v5_l4_env.json"

    rows: List[Dict[str, object]] = []
    done_keys = set()
    if part_csv.exists() and part_csv.stat().st_size > 0:
        prev_df = pd.read_csv(part_csv)
        rows = prev_df.to_dict("records")
        for r in rows:
            done_keys.add((int(r["seed_idx"]), str(r["scenario"]), str(r["method"])))
        print(f"  Resuming from partial checkpoint: {len(rows)} completed rows.", flush=True)

    configs = [
        ("CL-VSSC-Anchor (Smooth PI)", dict(use_feedback=True, use_null_snr=False, use_local_pi=False, dead_zone=0.0)),
        ("CL-VSSC-Anchor (Null-SNR PI)", dict(use_feedback=True, use_null_snr=True, use_local_pi=False, dead_zone=0.0)),
        ("CL-VSSC-Anchor (Local PI)", dict(use_feedback=True, use_null_snr=False, use_local_pi=True, dead_zone=0.0)),
        ("CL-VSSC-Anchor (DZ-PI)", dict(use_feedback=True, use_null_snr=False, use_local_pi=False, dead_zone=0.14)),
        ("CL-VSSC-Anchor (w/o FB)", dict(use_feedback=False, use_null_snr=False, use_local_pi=False, dead_zone=0.0)),
    ]

    n_seeds = 10
    inject_iter = 10
    n_cells = 200000

    for seed_idx in range(n_seeds):
        exp_seed = 2026 + seed_idx
        model_seed = 42 + seed_idx
        fault_seed = 230 + seed_idx

        needed_methods = [("Clean_Oracle", "CL-VSSC-Anchor (Clean Oracle)")] + [
            ("StepFault_t10", m_name) for m_name, _ in configs
        ]
        if all((seed_idx, sc_k, m_k) in done_keys for sc_k, m_k in needed_methods):
            print(f"  [seed_idx={seed_idx}] already completed in checkpoint, skipping.", flush=True)
            continue

        _check_vram_guard(max_frac=0.85)
        views_200k, y_200k = _make_expanded_cohort(views_full, y_full, target_n=n_cells, seed=exp_seed)

        # Clean Oracle reference run (provides clean labels & exact oracle anchor spectrum)
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
            torch.cuda.reset_peak_memory_stats()
        _sync_cuda()
        t0 = time.perf_counter()
        with _thread_ctx():
            oracle_model = CLVSSCAnchor(
                k_full, n_anchors=384, anchor_k=20, max_iter=30, use_feedback=True,
                use_null_snr=False, use_local_pi=False, dead_zone=0.0, seed=model_seed,
            )
            out_clean = oracle_model.fit(views_200k, step_fault=None, return_anchor_spectral=True)
        _sync_cuda()
        dt_clean = time.perf_counter() - t0
        peak_clean = torch.cuda.max_memory_allocated() / (1024 ** 2) if torch.cuda.is_available() else 0.0
        with _thread_ctx():
            met_clean = evaluate_clustering(out_clean["labels"], true_labels=y_200k)

        y_clean_ref = np.asarray(out_clean["labels"])
        bt0_np = np.asarray(out_clean["Bt_S"], dtype=np.float32)
        f0_np = np.asarray(out_clean["F_eig"], dtype=np.float32)
        u0_np = np.asarray(out_clean["U_anc"], dtype=np.float32)
        evals0 = np.asarray(out_clean["lap_evals"], dtype=np.float64)
        diffs_lin = evals0[5:31] - evals0[4:30]
        r_lin = int(4 + int(np.argmax(diffs_lin)) + 1)

        lyap_c = np.asarray(out_clean["lyapunov_history"], dtype=np.float64)
        wh_c = np.asarray(out_clean["weights_history"], dtype=np.float64)
        if (seed_idx, "Clean_Oracle", "CL-VSSC-Anchor (Clean Oracle)") not in done_keys:
            rows.append({
                "seed_idx": seed_idx,
                "exp_seed": exp_seed,
                "model_seed": model_seed,
                "fault_seed": fault_seed,
                "n_cells": n_cells,
                "scenario": "Clean_Oracle",
                "method": "CL-VSSC-Anchor (Clean Oracle)",
                "w_adt_pre": round(float(wh_c[inject_iter, 1]), 5),
                "w_adt_final": round(float(wh_c[-1, 1]), 5),
                "heal_iters_90": -1,
                "heal_wall_sec_90": np.nan,
                "gt_ari": round(float(met_clean["ari"]), 5),
                "gt_nmi": round(float(met_clean["nmi"]), 5),
                "gt_acc": round(float(met_clean["acc"]), 5),
                "clean_retention_ari": 1.0,
                "runtime_sec": round(float(dt_clean), 4),
                "peak_vram_mb": round(float(peak_clean), 1),
                "lyap_init": round(float(lyap_c[0]), 5),
                "lyap_final": round(float(lyap_c[-1]), 5),
                "dL_2_exact": 0.0,
                "sin_theta_F45_fro": 0.0,
                "sin_theta_Uanc45_fro": 0.0,
                "proj_res_F45_fro": 0.0,
                "gap_clean_45": round(float(evals0[k_full] - evals0[k_full - 1]), 6),
                "r_lin": r_lin,
                "gap_clean_lin": round(float(evals0[r_lin] - evals0[r_lin - 1]), 6),
                "gap_dk_obs_lin": round(float(evals0[r_lin] - evals0[r_lin - 1]), 6),
                "sin_theta_Flin_fro": 0.0,
                "proj_res_Flin_fro": 0.0,
                "b_dk_proj_lin": 0.0,
                "b_dk_weyl_lin": 0.0,
                "dk_lin_satisfied": True,
                "dk_weyl_non_vacuous_lin": True,
            })
            done_keys.add((seed_idx, "Clean_Oracle", "CL-VSSC-Anchor (Clean Oracle)"))
            pd.DataFrame(rows).to_csv(part_csv, index=False)

        print(
            f"  [seed {seed_idx:02d} | Clean_Oracle] r_lin={r_lin} gap={evals0[r_lin]-evals0[r_lin-1]:.4f} "
            f"| ARI={met_clean['ari']:.3f} NMI={met_clean['nmi']:.3f} | {dt_clean:.2f}s VRAM={peak_clean:.0f}MB",
            flush=True,
        )
        del out_clean
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

        for m_name, kw in configs:
            if (seed_idx, "StepFault_t10", m_name) in done_keys:
                continue
            _check_vram_guard(max_frac=0.85)
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
                torch.cuda.reset_peak_memory_stats()
            _sync_cuda()
            t0 = time.perf_counter()
            with _thread_ctx():
                model = CLVSSCAnchor(k_full, n_anchors=384, anchor_k=20, max_iter=30, seed=model_seed, **kw)
                out = model.fit(
                    views_200k,
                    step_fault={
                        "inject_iter": inject_iter,
                        "view_idx": 1,
                        "noise_std": 3.0,
                        "dropout_rate": 0.50,
                        "seed": fault_seed,
                    },
                    return_anchor_spectral=True,
                )
            _sync_cuda()
            dt = time.perf_counter() - t0
            peak_mb = torch.cuda.max_memory_allocated() / (1024 ** 2) if torch.cuda.is_available() else 0.0
            with _thread_ctx():
                met = evaluate_clustering(out["labels"], true_labels=y_200k)
                ret_ari = float(evaluate_clustering(out["labels"], true_labels=y_clean_ref)["ari"])

            wh = np.asarray(out["weights_history"], dtype=np.float64)
            w_adt = wh[:, 1]
            wall = np.asarray(out["iter_wall_sec"], dtype=np.float64)
            lyap = np.asarray(out["lyapunov_history"], dtype=np.float64)

            w_pre = float(w_adt[inject_iter])
            w_end = float(w_adt[-1])
            drop = w_pre - w_end
            if drop > 0.02:
                target_90 = w_end + 0.10 * drop
                heal_iters_90 = int(len(w_adt) - 1 - inject_iter)
                for idx_k in range(inject_iter + 1, len(w_adt)):
                    if np.all(w_adt[idx_k:] <= target_90):
                        heal_iters_90 = int(idx_k - inject_iter)
                        break
                heal_wall_90 = float(wall[inject_iter + heal_iters_90] - wall[inject_iter])
            else:
                heal_iters_90 = -1
                heal_wall_90 = float("nan")

            spec_m = _exact_anchor_spectral_metrics(
                bt0_np=bt0_np,
                f0_np=f0_np,
                u0_np=u0_np,
                evals0=evals0,
                bt_np=np.asarray(out["Bt_S"], dtype=np.float32),
                f_np=np.asarray(out["F_eig"], dtype=np.float32),
                u_np=np.asarray(out["U_anc"], dtype=np.float32),
                evals=np.asarray(out["lap_evals"], dtype=np.float64),
                r_lin=r_lin,
                dev=dev,
            )

            row_dict: Dict[str, object] = {
                "seed_idx": seed_idx,
                "exp_seed": exp_seed,
                "model_seed": model_seed,
                "fault_seed": fault_seed,
                "n_cells": n_cells,
                "scenario": "StepFault_t10",
                "method": m_name,
                "w_adt_pre": round(w_pre, 5),
                "w_adt_final": round(w_end, 5),
                "heal_iters_90": heal_iters_90,
                "heal_wall_sec_90": round(heal_wall_90, 4) if np.isfinite(heal_wall_90) else np.nan,
                "gt_ari": round(float(met["ari"]), 5),
                "gt_nmi": round(float(met["nmi"]), 5),
                "gt_acc": round(float(met["acc"]), 5),
                "clean_retention_ari": round(ret_ari, 5),
                "runtime_sec": round(float(dt), 4),
                "peak_vram_mb": round(float(peak_mb), 1),
                "lyap_init": round(float(lyap[0]), 5),
                "lyap_final": round(float(lyap[-1]), 5),
            }
            row_dict.update(spec_m)
            rows.append(row_dict)
            done_keys.add((seed_idx, "StepFault_t10", m_name))
            pd.DataFrame(rows).to_csv(part_csv, index=False)

            print(
                f"  [seed {seed_idx:02d} | {m_name:28s}] w_adt:{w_pre:.3f}->{w_end:.3f} "
                f"heal={heal_iters_90}it({heal_wall_90:.2f}s) ARI={met['ari']:.3f} ret={ret_ari:.3f} "
                f"dL2={spec_m['dL_2_exact']:.3f} sinF45={spec_m['sin_theta_F45_fro']:.3f} "
                f"lin={spec_m['sin_theta_Flin_fro']:.3f}<={spec_m['b_dk_proj_lin']:.3f} ({dt:.2f}s, {peak_mb:.0f}MB)",
                flush=True,
            )
            del out
            gc.collect()
            if torch.cuda.is_available():
                torch.cuda.empty_cache()

        del views_200k, y_200k, y_clean_ref, bt0_np, f0_np, u0_np, evals0
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

    df = pd.DataFrame(rows).sort_values(["seed_idx", "scenario", "method"]).reset_index(drop=True)
    df.to_csv(out_csv, index=False)
    part_csv.unlink(missing_ok=True)

    # Compute exact standalone 10-seed paired one-sided Wilcoxon & BH-FDR statistics
    fault_df = df[df["scenario"] == "StepFault_t10"].copy()
    stat_records: List[Dict[str, object]] = []
    metric_specs = [
        ("gt_ari", 1.0, "gt_ari_gain"),
        ("clean_retention_ari", 1.0, "clean_retention_gain"),
        ("w_adt_final", -1.0, "w_adt_reduction"),
        ("sin_theta_F45_fro", -1.0, "sin_theta_F45_reduction"),
    ]
    refs = ["CL-VSSC-Anchor (Smooth PI)", "CL-VSSC-Anchor (Null-SNR PI)", "CL-VSSC-Anchor (Local PI)"]
    comps = ["CL-VSSC-Anchor (DZ-PI)", "CL-VSSC-Anchor (w/o FB)"]

    for met_col, sign, met_label in metric_specs:
        piv = fault_df.pivot(index="seed_idx", columns="method", values=met_col).sort_index()
        assert len(piv) == n_seeds, f"Expected {n_seeds} seeds, got {len(piv)}"
        p_raw: List[float] = []
        tmp_recs: List[Dict[str, object]] = []
        for ref_m in refs:
            for comp_m in comps:
                a = piv[ref_m].to_numpy(dtype=np.float64)
                b = piv[comp_m].to_numpy(dtype=np.float64)
                diff = sign * (a - b)
                res = wilcoxon(diff, alternative="greater", mode="exact")
                p_val = float(res.pvalue)
                p_raw.append(p_val)
                tmp_recs.append({
                    "metric": met_label,
                    "reference": ref_m,
                    "comparator": comp_m,
                    "n_seeds": n_seeds,
                    "wins": int(np.sum(diff > 0)),
                    "ref_mean": round(float(np.mean(a)), 6),
                    "ref_std": round(float(np.std(a, ddof=1)), 6),
                    "comp_mean": round(float(np.mean(b)), 6),
                    "comp_std": round(float(np.std(b, ddof=1)), 6),
                    "mean_diff": round(float(np.mean(diff)), 6),
                    "wilcoxon_p": p_val,
                })
        q_vals = _bh_fdr(p_raw)
        for rec, qv in zip(tmp_recs, q_vals):
            rec["bh_fdr_q"] = qv
            stat_records.append(rec)

    summary_by_method: Dict[str, object] = {}
    for m_name, grp in df.groupby("method"):
        summary_by_method[m_name] = {
            "n_rows": int(len(grp)),
            "w_adt_final_mean": round(float(grp["w_adt_final"].mean()), 5),
            "w_adt_final_std": round(float(grp["w_adt_final"].std(ddof=1)), 5) if len(grp) > 1 else 0.0,
            "gt_ari_mean": round(float(grp["gt_ari"].mean()), 5),
            "gt_ari_std": round(float(grp["gt_ari"].std(ddof=1)), 5) if len(grp) > 1 else 0.0,
            "clean_retention_ari_mean": round(float(grp["clean_retention_ari"].mean()), 5),
            "sin_theta_F45_mean": round(float(grp["sin_theta_F45_fro"].mean()), 5),
            "dL_2_exact_mean": round(float(grp["dL_2_exact"].mean()), 5),
            "sin_theta_Flin_mean": round(float(grp["sin_theta_Flin_fro"].mean()), 5),
            "b_dk_proj_lin_mean": round(float(grp["b_dk_proj_lin"].mean()), 5) if grp["b_dk_proj_lin"].notna().any() else None,
            "dk_lin_satisfied_count": int(grp["dk_lin_satisfied"].sum()),
            "heal_iters_90_mean": round(float(grp["heal_iters_90"].mean()), 3),
            "heal_wall_sec_90_mean": round(float(grp["heal_wall_sec_90"].mean()), 3) if grp["heal_wall_sec_90"].notna().any() else None,
            "runtime_sec_mean": round(float(grp["runtime_sec"].mean()), 3),
            "peak_vram_mb_max": round(float(grp["peak_vram_mb"].max()), 1),
        }

    smi_after = _query_nvidia_smi()
    env = {
        "gpu_name": gpu_name,
        "nvidia_smi_before": smi_before,
        "nvidia_smi_after": smi_after,
        "cuda_version": getattr(torch.version, "cuda", None),
        "torch_version": torch.__version__,
        "python_version": platform.python_version(),
        "omp_num_threads": int(os.environ.get("OMP_NUM_THREADS", "2")),
        "n_seeds": n_seeds,
        "n_cells": n_cells,
        "elapsed_sec": round(time.perf_counter() - t0_all, 2),
        "n_csv_rows": int(len(df)),
        "dk_lin_satisfied_total": int(fault_df["dk_lin_satisfied"].sum()),
        "dk_lin_total_runs": int(len(fault_df)),
        "summary_by_method": summary_by_method,
        "standalone_wilcoxon_stats": stat_records,
    }
    env_json.write_text(json.dumps(env, indent=2))
    print(f"V5_L4_200K_MULTISEED_COMPLETE: {len(df)} rows in {env['elapsed_sec']}s | max VRAM summary printed.", flush=True)


if __name__ == "__main__":
    main()
