"""Theoretical bound tightness (Propositions 1-3) and multi-scale CITE-seq statistical rigor diagnostics for Paper 2."""
from __future__ import annotations

import json
from pathlib import Path
import sys
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
import torch

ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from baselines import corrupt_view  # noqa: E402
from cl_vssc import (  # noqa: E402
    CLVSSC,
    bipartite_spectral_eigendecomposition,
    build_bipartite_affinity,
    build_knn_affinity,
    normalized_laplacian,
    preprocess_views,
    spectral_eigendecomposition,
)

RES2_DIR = ROOT / "results_v2"
RES3_DIR = ROOT / "results_v3"
RES4_DIR = ROOT / "results_v4"


def _bh_fdr(pvals: List[float]) -> List[float]:
    m = len(pvals)
    order = np.argsort(pvals)
    qvals = np.empty(m, dtype=float)
    prev = 1.0
    for rank_rev in range(m - 1, -1, -1):
        idx = int(order[rank_rev])
        val = float(pvals[idx]) * m / float(rank_rev + 1)
        prev = min(prev, val)
        qvals[idx] = prev
    return qvals.tolist()


def _chordal_distance(F_a: torch.Tensor, F_b: torch.Tensor) -> float:
    """Cancellation-free Frobenius sin(Theta) chordal distance ||(I - F_b F_b^T) F_a||_F."""
    residual = F_a - F_b @ (F_b.T @ F_a)
    return float(torch.linalg.norm(residual, ord="fro").item())


def run_prop1_gram_exactness() -> pd.DataFrame:
    """Part A: Verify exact O(nm^2 + m^3) Anchor Gram spectral equivalence against dense n x n two-hop Laplacian."""
    rows: List[Dict[str, object]] = []
    c = 6
    d_feat = 64
    for precision, dtype in [("fp64", torch.float64), ("fp32", torch.float32)]:
        for n in [500, 1000, 2000, 4000]:
            for m in [64, 128, 256, 384]:
                for seed in [42, 43, 44]:
                    rng = np.random.default_rng(seed + n + m)
                    X = torch.tensor(rng.standard_normal((n, d_feat)), dtype=dtype)
                    anc_idx = rng.choice(n, size=m, replace=False)
                    B, Bt = build_bipartite_affinity(X, X[anc_idx], k_anchor=20)
                    F_gram, _, _, tr_gram, gap_gram = bipartite_spectral_eigendecomposition(B, c)

                    # Dense implicit two-hop normalized Laplacian L_bip = I_n - B_tilde B_tilde^T
                    L_bip = torch.eye(n, dtype=dtype) - Bt @ Bt.T
                    L_bip = 0.5 * (L_bip + L_bip.T)
                    evals_dense, evecs_dense = torch.linalg.eigh(L_bip)
                    F_dense = evecs_dense[:, :c]
                    tr_dense = float(evals_dense[:c].sum().item())
                    gap_dense = float((evals_dense[c] - evals_dense[c - 1]).item())

                    # Per-eigenvalue max error using Gram singular values
                    G = 0.5 * (Bt.T @ Bt + (Bt.T @ Bt).T)
                    g_evals = torch.linalg.eigh(G)[0].flip(0)[:c].clamp(min=1e-10, max=1.0)
                    lam_gram = 1.0 - g_evals
                    max_eig_err = float(torch.max(torch.abs(evals_dense[:c] - lam_gram)).item())

                    sin_th = _chordal_distance(F_dense.to(torch.float64), F_gram.to(torch.float64))
                    cut_gram = float(c) - float((Bt.T @ F_gram).pow(2).sum().item())
                    cut_dense = float(torch.trace(F_gram.T @ L_bip @ F_gram).item())
                    cut_id_err = abs(cut_gram - cut_dense)

                    rows.append(
                        {
                            "precision": precision,
                            "n_cells": n,
                            "n_anchors": m,
                            "seed": seed,
                            "c": c,
                            "max_eig_err": max_eig_err,
                            "trace_err": abs(tr_gram - tr_dense),
                            "gap_err": abs(gap_gram - gap_dense),
                            "sin_theta_fro": sin_th,
                            "cut_identity_err": cut_id_err,
                        }
                    )
    df = pd.DataFrame(rows)
    df.to_csv(RES4_DIR / "prop_1_gram_exactness_v4.csv", index=False)
    return df


def _make_shared_stiefel_views(n: int = 240, c: int = 4, seed: int = 0) -> Tuple[List[np.ndarray], np.ndarray]:
    """Shared-subspace 3-modality Stiefel generator where all views observe all c clusters plus modality nuisance."""
    rng = np.random.default_rng(1000 + seed)
    labels = np.repeat(np.arange(c), n // c)
    centers = np.eye(c, 6) * 3.2
    z_sh = centers[labels] + rng.normal(0.0, 0.25, size=(n, 6))
    views: List[np.ndarray] = []
    for dv in (400, 300, 120):
        w_sig = rng.normal(0.0, 1.0, size=(6, dv))
        nuisance = rng.normal(0.0, 1.0, size=(n, 4)) @ rng.normal(0.0, 0.6, size=(4, dv))
        arr = z_sh @ w_sig + nuisance + rng.normal(0.0, 0.35, size=(n, dv))
        views.append(arr.astype(np.float32))
    return views, labels


def _spectral_decomp_fp64(S_np: np.ndarray, c: int) -> Tuple[torch.Tensor, torch.Tensor, float]:
    """Exact float64 normalized Laplacian, bottom-c orthonormal eigenvectors, and eigengap."""
    S_t = torch.tensor(S_np, dtype=torch.float64)
    L_t = normalized_laplacian(S_t)
    L_t = 0.5 * (L_t + L_t.T)
    evals, evecs = torch.linalg.eigh(L_t)
    F_t = evecs[:, :c]
    gap = float((evals[c] - evals[c - 1]).item())
    return L_t, F_t, gap


def run_prop23_bound_tightness() -> Tuple[pd.DataFrame, Dict[str, object]]:
    """Part B: Propositions 2 & 3 empirical exponential attenuation, ISS margin, and Weyl-Davis-Kahan tightness."""
    n, c = 240, 4
    sigmas = [0.0, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0]
    seeds = [0, 1, 2, 3, 4]
    controllers = [
        ("Smooth PI", dict(dead_zone=0.0, use_null_snr=False, kappa_i=0.35, use_feedback=True)),
        ("Null-SNR PI", dict(dead_zone=0.0, use_null_snr=True, kappa_i=0.35, use_feedback=True)),
        ("DZ-PI", dict(dead_zone=0.14, use_null_snr=False, kappa_i=0.35, use_feedback=True)),
        ("P-only", dict(dead_zone=0.0, use_null_snr=False, kappa_i=0.0, use_feedback=True)),
        ("w/o Feedback", dict(dead_zone=0.0, use_null_snr=False, kappa_i=0.35, use_feedback=False)),
    ]

    rows: List[Dict[str, object]] = []
    for seed in seeds:
        views, _ = _make_shared_stiefel_views(n=n, c=c, seed=seed)
        ref_out = CLVSSC(n_clusters=c, dead_zone=0.0, seed=42 + seed, device="cpu").fit(views)
        L_star, F_star, gap_star = _spectral_decomp_fp64(ref_out["S"], c)

        for sig in sigmas:
            drop = 0.60 * (sig / 4.0)
            views_cur = views if sig == 0.0 else corrupt_view(views, view_idx=2, noise_std=sig, dropout_rate=drop, seed=70 + seed)
            X_proc_cur, _ = preprocess_views(views_cur, torch.device("cpu"))
            A_b = build_knn_affinity(X_proc_cur[2], k=max(8, min(25, n // 6)))
            L_b = normalized_laplacian(A_b.to(torch.float64))
            L_b = 0.5 * (L_b + L_b.T)
            delta_L_view = float(torch.linalg.norm(L_b - L_star, ord=2).item())

            for ctrl_name, kw in controllers:
                out = CLVSSC(n_clusters=c, seed=42 + seed, device="cpu", **kw).fit(views_cur)
                w_end = np.asarray(out["final_weights"], dtype=np.float64)
                e_end = np.asarray(out["final_errors"], dtype=np.float64)

                w_b = float(w_end[2])
                g_idx = int(np.argmin(e_end[:2]))
                w_g = float(w_end[g_idx])
                e_b = float(e_end[2])
                e_g = float(e_end[g_idx])
                e_min = float(np.min(e_end))
                dz = float(kw["dead_zone"])
                kappa_i = float(kw["kappa_i"])
                tau = 0.20

                d_b = max(0.0, e_b - e_min - dz) if dz > 0.0 else e_b
                d_g = max(0.0, e_g - e_min - dz) if dz > 0.0 else e_g
                emp_log_ratio = float(np.log(max(w_b, 1e-12) / max(w_g, 1e-12)))
                if not kw["use_feedback"]:
                    pred_log_ratio = 0.0
                    w_b_prop2 = 1.0 / 3.0
                else:
                    pred_log_ratio = -((1.0 + kappa_i) / tau) * (d_b - d_g)
                    r_b = float(np.exp(pred_log_ratio))
                    w_b_prop2 = float(r_b / (1.0 + r_b))

                L_t, F_t, gap_t = _spectral_decomp_fp64(out["S"], c)
                E = L_t - L_star
                dL_2 = float(torch.linalg.norm(E, ord=2).item())
                dL_fro = float(torch.linalg.norm(E, ord="fro").item())
                proj_f = float(torch.linalg.norm(E @ F_star, ord="fro").item())
                sin_th = _chordal_distance(F_star, F_t)
                iss_margin = gap_star - dL_2
                sqrt_c = float(np.sqrt(c))

                R_rem = L_t - (1.0 - w_b) * L_star - w_b * L_b
                delta_rem = float(torch.linalg.norm(R_rem, ord=2).item())
                delta_inf_cf = float(w_b_prop2 * delta_L_view + delta_rem)
                cf_margin = gap_star - delta_inf_cf

                if iss_margin > 1e-9:
                    b_dk_proj = proj_f / iss_margin
                    b_dk_op = sqrt_c * dL_2 / iss_margin
                    assert sin_th <= b_dk_proj + 1e-10, f"Chordal sinTheta {sin_th} > B_DK_proj {b_dk_proj}"
                    assert b_dk_proj <= b_dk_op + 1e-10, f"B_DK_proj {b_dk_proj} > B_DK_op {b_dk_op}"
                else:
                    b_dk_proj = np.nan
                    b_dk_op = np.nan

                if cf_margin > 1e-9:
                    b_prop3_cf = sqrt_c * delta_inf_cf / cf_margin
                else:
                    b_prop3_cf = np.nan

                non_vacuous_proj = bool(iss_margin > 1e-9 and b_dk_proj < sqrt_c - 1e-9)
                non_vacuous_dk2 = bool(iss_margin > 1e-9 and b_dk_op < sqrt_c - 1e-9)
                non_vacuous_prop3_cf = bool(cf_margin > 1e-9 and np.isfinite(b_prop3_cf) and b_prop3_cf < sqrt_c - 1e-9)
                is_non_vacuous = non_vacuous_dk2

                rows.append(
                    {
                        "seed": seed,
                        "noise_sigma": sig,
                        "dropout": round(drop, 4),
                        "controller": ctrl_name,
                        "w_corr": w_b,
                        "w_clean_best": w_g,
                        "e_corr": e_b,
                        "e_clean_best": e_g,
                        "delta_e": e_b - e_g,
                        "delta_d": d_b - d_g,
                        "emp_log_ratio": emp_log_ratio,
                        "pred_log_ratio": pred_log_ratio,
                        "prop2_abs_err": abs(emp_log_ratio - pred_log_ratio),
                        "gap_star": gap_star,
                        "gap_final": gap_t,
                        "dL_2": dL_2,
                        "dL_fro": dL_fro,
                        "delta_L_view": delta_L_view,
                        "delta_rem": delta_rem,
                        "delta_inf_cf": delta_inf_cf,
                        "iss_margin": iss_margin,
                        "non_vacuous": is_non_vacuous,
                        "non_vacuous_proj": non_vacuous_proj,
                        "non_vacuous_dk2": non_vacuous_dk2,
                        "non_vacuous_prop3_cf": non_vacuous_prop3_cf,
                        "sin_theta_fro": sin_th,
                        "b_dk_proj": b_dk_proj,
                        "b_dk_op": b_dk_op,
                        "b_prop3_cf": b_prop3_cf,
                        "tightness_proj_ratio": (sin_th / b_dk_proj) if (iss_margin > 1e-9 and b_dk_proj > 1e-12) else np.nan,
                        "bound_satisfied": bool((iss_margin <= 1e-9) or (sin_th <= b_dk_proj + 1e-10)),
                    }
                )

    df = pd.DataFrame(rows)
    df.to_csv(RES4_DIR / "prop_bound_tightness_v4.csv", index=False)

    df_p1 = pd.read_csv(RES4_DIR / "prop_1_gram_exactness_v4.csv")
    p1_fp64 = df_p1[df_p1["precision"] == "fp64"]
    p1_fp32 = df_p1[df_p1["precision"] == "fp32"]

    s4 = df[df["noise_sigma"] == 4.0].groupby("controller")
    summary: Dict[str, object] = {
        "prop1": {
            "n_configs": len(df_p1),
            "fp64_max_eig_err": float(p1_fp64["max_eig_err"].max()),
            "fp64_max_sin_theta": float(p1_fp64["sin_theta_fro"].max()),
            "fp64_max_cut_identity_err": float(p1_fp64["cut_identity_err"].max()),
            "fp32_max_eig_err": float(p1_fp32["max_eig_err"].max()),
            "fp32_max_sin_theta": float(p1_fp32["sin_theta_fro"].max()),
            "fp32_max_cut_identity_err": float(p1_fp32["cut_identity_err"].max()),
        },
        "prop2_prop3": {
            "n_runs": len(df),
            "all_bounds_satisfied": bool(df["bound_satisfied"].all()),
            "all_non_vacuous_count": int(df["non_vacuous"].sum()),
            "non_vacuous_proj_count": int(df["non_vacuous_proj"].sum()),
            "non_vacuous_dk2_count": int(df["non_vacuous_dk2"].sum()),
            "non_vacuous_prop3_cf_count": int(df["non_vacuous_prop3_cf"].sum()),
            "mean_gap_star": float(df["gap_star"].mean()),
            "smooth_pi_prop2_mae_sig_ge_1": float(df[(df["controller"] == "Smooth PI") & (df["noise_sigma"] >= 1.0)]["prop2_abs_err"].mean()),
            "sigma4_means": {
                ctrl: {
                    "w_corr": float(grp["w_corr"].mean()),
                    "dL_2": float(grp["dL_2"].mean()),
                    "sin_theta_fro": float(grp["sin_theta_fro"].mean()),
                    "b_dk_proj": float(grp["b_dk_proj"].mean()),
                    "b_dk_op": float(grp["b_dk_op"].mean()),
                    "delta_inf_cf": float(grp["delta_inf_cf"].mean()),
                    "b_prop3_cf": float(grp["b_prop3_cf"].mean()),
                }
                for ctrl, grp in s4
            },
        },
    }
    return df, summary


def run_sc_statistical_rigor() -> Tuple[pd.DataFrame, Dict[str, object]]:
    """Part C: Paired Wilcoxon & BH-FDR statistical ledger across single-cell CITE-seq (10k bidirectional + 200k pooled)."""
    f2 = pd.read_csv(RES2_DIR / "sc_fault_v2.csv")
    f3 = pd.read_csv(RES3_DIR / "sc_fault_local_pi_v3.csv")
    h4 = pd.read_csv(RES4_DIR / "fault_self_healing_200k_v4.csv")
    cf = pd.concat([f2, f3], ignore_index=True)

    rows: List[Dict[str, object]] = []

    # 1. Bidirectional BMMC-10k Corrupted-Weight Suppression (n=12: 2 modalities x 2 sigmas x 3 seeds)
    sub_f = cf[cf["noise_sigma"].isin([1.5, 3.0])].copy()
    piv_w = sub_f.pivot_table(index=["corrupted_modality", "noise_sigma", "seed"], columns="method", values="w_corrupted")
    weighted_baselines = [
        "CL-VSSC-Anchor (DZ-PI)",
        "CL-VSSC-Anchor (w/o FB)",
        "Seurat-WNN",
        "Attention-MOAE",
    ]
    for ref in ["CL-VSSC-Anchor", "CL-VSSC-Anchor (Null-SNR)", "CL-VSSC-Anchor (Local+Null)"]:
        pvals, tmp = [], []
        for comp in weighted_baselines:
            diff = (piv_w[comp] - piv_w[ref]).dropna()
            _, pv = wilcoxon(diff, alternative="greater")
            pvals.append(float(pv))
            tmp.append((comp, float(diff.mean()), int((diff > 1e-9).sum()), len(diff), float(pv)))
        qvals = _bh_fdr(pvals)
        for (comp, dm, wins, n_pairs, pv), qv in zip(tmp, qvals):
            rows.append(
                {
                    "suite": "Bidirectional_10k_Weight_Suppression",
                    "metric": "w_corrupted_reduction",
                    "reference": ref,
                    "comparator": comp,
                    "n_pairs": n_pairs,
                    "ref_mean": float(piv_w[ref].mean()),
                    "comp_mean": float(piv_w[comp].mean()),
                    "mean_diff": dm,
                    "wins": wins,
                    "wilcoxon_p": pv,
                    "bh_fdr_q": qv,
                }
            )

    # 2. Worst-case modality ARI on BMMC-10k (min over scRNA and Protein_ADT per (sigma, seed), n=6)
    wc = sub_f.groupby(["noise_sigma", "seed", "method"])["gt_ari"].min().unstack()
    wc_ref = "CL-VSSC-Anchor"
    wc_comps = [m for m in wc.columns if m != wc_ref]
    pvals_wc, tmp_wc = [], []
    for comp in wc_comps:
        diff = (wc[wc_ref] - wc[comp]).dropna()
        _, pv = wilcoxon(diff, alternative="greater")
        pvals_wc.append(float(pv))
        tmp_wc.append((comp, float(diff.mean()), int((diff > 1e-9).sum()), len(diff), float(pv)))
    qvals_wc = _bh_fdr(pvals_wc)
    for (comp, dm, wins, n_pairs, pv), qv in zip(tmp_wc, qvals_wc):
        rows.append(
            {
                "suite": "WorstCase_10k_Modality_ARI",
                "metric": "min_modality_ari",
                "reference": wc_ref,
                "comparator": comp,
                "n_pairs": n_pairs,
                "ref_mean": float(wc[wc_ref].mean()),
                "comp_mean": float(wc[comp].mean()),
                "mean_diff": dm,
                "wins": wins,
                "wilcoxon_p": pv,
                "bh_fdr_q": qv,
            }
        )

    # 3. Pooled Multi-Scale Protein-ADT Fault Recovery (BMMC-10k n=6 + N=200k Static/Step n=2 => n=8 paired runs)
    adt_10k = cf[(cf["corrupted_modality"] == "Protein_ADT") & (cf["noise_sigma"].isin([1.5, 3.0]))].copy()
    name_map_10k = {
        "CL-VSSC-Anchor": "Smooth PI",
        "CL-VSSC-Anchor (Null-SNR)": "Null-SNR PI",
        "CL-VSSC-Anchor (Local PI)": "Local PI",
        "CL-VSSC-Anchor (DZ-PI)": "DZ-PI",
        "CL-VSSC-Anchor (w/o FB)": "w/o FB",
    }
    name_map_200k = {
        "CL-VSSC-Anchor (Smooth PI)": "Smooth PI",
        "CL-VSSC-Anchor (Null-SNR PI)": "Null-SNR PI",
        "CL-VSSC-Anchor (Local PI)": "Local PI",
        "CL-VSSC-Anchor (DZ-PI)": "DZ-PI",
        "CL-VSSC-Anchor (w/o FB)": "w/o FB",
    }
    p10 = adt_10k[adt_10k["method"].isin(name_map_10k)].copy()
    p10["canon_method"] = p10["method"].map(name_map_10k)
    p10["run_id"] = "10k_s" + p10["noise_sigma"].astype(str) + "_seed" + p10["seed"].astype(str)
    p10 = p10[["run_id", "canon_method", "gt_ari", "w_corrupted"]].rename(columns={"w_corrupted": "w_adt"})

    p200 = h4[h4["method"].isin(name_map_200k)].copy()
    p200["canon_method"] = p200["method"].map(name_map_200k)
    p200["run_id"] = "200k_" + p200["scenario"]
    p200 = p200[["run_id", "canon_method", "gt_ari", "w_adt_final"]].rename(columns={"w_adt_final": "w_adt"})

    pooled = pd.concat([p10, p200], ignore_index=True)
    piv_pa = pooled.pivot(index="run_id", columns="canon_method", values="gt_ari")
    piv_pw = pooled.pivot(index="run_id", columns="canon_method", values="w_adt")

    for ref in ["Smooth PI", "Null-SNR PI", "Local PI"]:
        pvals_a, tmp_a = [], []
        pvals_w2, tmp_w2 = [], []
        for comp in ["DZ-PI", "w/o FB"]:
            da = (piv_pa[ref] - piv_pa[comp]).dropna()
            _, pva = wilcoxon(da, alternative="greater")
            pvals_a.append(float(pva))
            tmp_a.append((comp, float(da.mean()), int((da > 1e-9).sum()), len(da), float(pva)))

            dw = (piv_pw[comp] - piv_pw[ref]).dropna()
            _, pvw = wilcoxon(dw, alternative="greater")
            pvals_w2.append(float(pvw))
            tmp_w2.append((comp, float(dw.mean()), int((dw > 1e-9).sum()), len(dw), float(pvw)))
        qvals_a = _bh_fdr(pvals_a)
        qvals_w2 = _bh_fdr(pvals_w2)
        for (comp, dm, wins, n_pairs, pv), qv in zip(tmp_a, qvals_a):
            rows.append(
                {
                    "suite": "Pooled_10k_200k_ADT_Recovery",
                    "metric": "gt_ari_gain",
                    "reference": ref,
                    "comparator": comp,
                    "n_pairs": n_pairs,
                    "ref_mean": float(piv_pa[ref].mean()),
                    "comp_mean": float(piv_pa[comp].mean()),
                    "mean_diff": dm,
                    "wins": wins,
                    "wilcoxon_p": pv,
                    "bh_fdr_q": qv,
                }
            )
        for (comp, dm, wins, n_pairs, pv), qv in zip(tmp_w2, qvals_w2):
            rows.append(
                {
                    "suite": "Pooled_10k_200k_ADT_Recovery",
                    "metric": "w_adt_reduction",
                    "reference": ref,
                    "comparator": comp,
                    "n_pairs": n_pairs,
                    "ref_mean": float(piv_pw[ref].mean()),
                    "comp_mean": float(piv_pw[comp].mean()),
                    "mean_diff": dm,
                    "wins": wins,
                    "wilcoxon_p": pv,
                    "bh_fdr_q": qv,
                }
            )

    v5_env_path = RES4_DIR / "v5_l4_env.json"
    if v5_env_path.exists():
        v5_env = json.loads(v5_env_path.read_text())
        for rec in v5_env.get("standalone_wilcoxon_stats", []):
            rows.append(
                {
                    "suite": "Standalone_200k_L4_10Seed",
                    "metric": rec["metric"],
                    "reference": name_map_200k.get(rec["reference"], rec["reference"]),
                    "comparator": name_map_200k.get(rec["comparator"], rec["comparator"]),
                    "n_pairs": int(rec["n_seeds"]),
                    "ref_mean": float(rec["ref_mean"]),
                    "comp_mean": float(rec["comp_mean"]),
                    "mean_diff": float(rec["mean_diff"]),
                    "wins": int(rec["wins"]),
                    "wilcoxon_p": float(rec["wilcoxon_p"]),
                    "bh_fdr_q": float(rec["bh_fdr_q"]),
                }
            )

    df_stats = pd.DataFrame(rows)
    df_stats.to_csv(RES4_DIR / "sc_statistical_rigor_v4.csv", index=False)

    sc_summary = {
        "bidirectional_10k_w_supp_max_q": float(df_stats[df_stats["suite"] == "Bidirectional_10k_Weight_Suppression"]["bh_fdr_q"].max()),
        "worstcase_10k_anchor_mean_ari": float(wc["CL-VSSC-Anchor"].mean()),
        "worstcase_10k_anchor_std_ari": float(wc["CL-VSSC-Anchor"].std()),
        "pooled_adt_n8_max_p": float(df_stats[df_stats["suite"] == "Pooled_10k_200k_ADT_Recovery"]["wilcoxon_p"].max()),
    }
    l4_sub = df_stats[df_stats["suite"] == "Standalone_200k_L4_10Seed"]
    if len(l4_sub) > 0:
        sc_summary["standalone_200k_l4_10seed_max_p"] = float(l4_sub["wilcoxon_p"].max())
        sc_summary["standalone_200k_l4_10seed_max_q"] = float(l4_sub["bh_fdr_q"].max())
    return df_stats, sc_summary


def main() -> None:
    RES4_DIR.mkdir(parents=True, exist_ok=True)
    df_p1 = run_prop1_gram_exactness()
    df_p23, bound_summary = run_prop23_bound_tightness()
    df_sc, sc_summary = run_sc_statistical_rigor()

    full_summary = {
        **bound_summary,
        "sc_statistical_rigor": sc_summary,
    }
    (RES4_DIR / "prop_bound_summary_v4.json").write_text(json.dumps(full_summary, indent=2))
    print(f"Saved Prop 1 ({len(df_p1)} rows), Prop 2-3 ({len(df_p23)} rows), SC stats ({len(df_sc)} rows)")
    print(json.dumps(full_summary, indent=2))


if __name__ == "__main__":
    main()
