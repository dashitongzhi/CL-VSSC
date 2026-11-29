"""Generate publication-grade vector figures and programmatic LaTeX tables for Paper 2 (CL-VSSC & CL-VSSC-Anchor) from results_v2/ and results_v3/."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[1]
RES2_DIR = ROOT / "results_v2"
RES3_DIR = ROOT / "results_v3"
RES4_DIR = ROOT / "results_v4"

FIG_DIR = ROOT / "manuscript" / "figures"
TAB_DIR = ROOT / "manuscript" / "tables"
SUB_DIR = ROOT / "submission"

plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "STIXGeneral", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 9.0,
        "axes.titlesize": 9.8,
        "axes.labelsize": 8.8,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.3,
        "figure.dpi": 220,
    }
)

PALETTE: Dict[str, str] = {
    "CL-VSSC (Smooth PI)": "#0072B2",
    "CL-VSSC (Null-SNR PI)": "#9E0142",
    "CL-VSSC (DZ-PI)": "#009E73",
    "CL-VSSC (P-only)": "#56B4E9",
    "CL-VSSC (w/o Feedback)": "#4D4D4D",
    "SNF": "#009E73",
    "SNF (0-imp)": "#009E73",
    "NEMO": "#CC79A7",
    "MCGC": "#E69F00",
    "Seurat-WNN": "#8C564B",
    "Attention-MOAE": "#9467BD",
    "Subtype-GAN": "#7F7F7F",
    "Subtype-GAN (0-imp)": "#7F7F7F",
    "CL-VSSC-Anchor": "#0072B2",
    "CL-VSSC-Anchor (Local PI)": "#9E0142",
    "CL-VSSC-Anchor (Local+Null)": "#01665E",
    "CL-VSSC-Anchor (Null-SNR)": "#5E4FA2",
    "CL-VSSC-Anchor (DZ-PI)": "#009E73",
    "CL-VSSC-Anchor (w/o FB)": "#4D4D4D",
    "CL-VSSC (Dense)": "#003B5C",
    "LMVSC": "#D55E00",
}

LINESTYLES: Dict[str, object] = {
    "CL-VSSC (Smooth PI)": "-",
    "CL-VSSC (Null-SNR PI)": "-",
    "CL-VSSC (DZ-PI)": "--",
    "CL-VSSC (w/o Feedback)": "--",
    "SNF": "-.",
    "SNF (0-imp)": "-.",
    "NEMO": ":",
    "MCGC": (0, (3, 1, 1, 1)),
    "Seurat-WNN": (0, (5, 1)),
    "Attention-MOAE": (0, (3, 1, 1, 1, 1, 1)),
    "Subtype-GAN": (0, (5, 2)),
    "Subtype-GAN (0-imp)": (0, (5, 2)),
    "CL-VSSC-Anchor": "-",
    "CL-VSSC-Anchor (Local PI)": "-",
    "CL-VSSC-Anchor (Local+Null)": "--",
    "CL-VSSC-Anchor (Null-SNR)": "-.",
    "CL-VSSC-Anchor (DZ-PI)": "--",
    "CL-VSSC-Anchor (w/o FB)": ":",
    "CL-VSSC (Dense)": "-.",
    "LMVSC": ":",
}

MARKERS: Dict[str, str] = {
    "CL-VSSC (Smooth PI)": "o",
    "CL-VSSC (Null-SNR PI)": "*",
    "CL-VSSC (DZ-PI)": "P",
    "CL-VSSC (w/o Feedback)": "x",
    "SNF": "^",
    "SNF (0-imp)": "^",
    "NEMO": "D",
    "MCGC": "v",
    "Seurat-WNN": "*",
    "Attention-MOAE": "h",
    "Subtype-GAN": "d",
    "Subtype-GAN (0-imp)": "d",
    "CL-VSSC-Anchor": "o",
    "CL-VSSC-Anchor (Local PI)": "p",
    "CL-VSSC-Anchor (Local+Null)": "*",
    "CL-VSSC-Anchor (Null-SNR)": "h",
    "CL-VSSC-Anchor (DZ-PI)": "P",
    "CL-VSSC-Anchor (w/o FB)": "x",
    "CL-VSSC (Dense)": "s",
    "LMVSC": "<",
}

DISPLAY_P2: Dict[str, str] = {
    "CL-VSSC (Smooth PI)": "CL-VSSC (Smooth)",
    "CL-VSSC (Null-SNR PI)": "CL-VSSC (Null-SNR)",
    "CL-VSSC (DZ-PI)": "CL-VSSC (DZ-PI)",
    "CL-VSSC (P-only)": "P-only",
    "CL-VSSC (w/o Feedback)": "w/o Feedback",
    "CL-VSSC (w/o SpecCtrl)": "w/o SpecCtrl",
    "SNF": "SNF",
    "NEMO": "NEMO",
    "MCGC": "MCGC",
    "Seurat-WNN": "Seurat-WNN",
    "Attention-MOAE": "Attention-MOAE",
    "Subtype-GAN": "Subtype-GAN",
    "CL-VSSC-Anchor": "CL-VSSC-Anchor",
    "CL-VSSC-Anchor (Local PI)": "Anchor (Local PI)",
    "CL-VSSC-Anchor (Local+Null)": "Anchor (Local+Null)",
    "CL-VSSC-Anchor (Null-SNR)": "Anchor (Null-SNR)",
    "CL-VSSC-Anchor (DZ-PI)": "Anchor (DZ-PI)",
    "CL-VSSC-Anchor (w/o FB)": "Anchor (w/o FB)",
    "CL-VSSC (Dense)": "CL-VSSC (Dense)",
    "LMVSC": "LMVSC",
}


def draw_box(ax, x, y, w, h, title, body, fc="#F5F9FC", ec="#0072B2", lw=1.4, title_color="#003B5C"):
    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.35,rounding_size=1.2",
        facecolor=fc, edgecolor=ec, linewidth=lw,
    )
    ax.add_patch(patch)
    ax.text(x + w / 2, y + h - 1.7, title, ha="center", va="top", fontsize=8.5, fontweight="bold", color=title_color)
    ax.text(x + w / 2, y + h / 2 - 1.2, body, ha="center", va="center", fontsize=7.3, color="#222222", linespacing=1.36)


def draw_arrow(ax, x1, y1, x2, y2, label=None, lx=None, ly=None, color="#333333", rad=0.0, ls="-"):
    arr = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>,head_length=5,head_width=3.2",
        color=color, linewidth=1.4, linestyle=ls,
        connectionstyle=f"arc3,rad={rad}",
    )
    ax.add_patch(arr)
    if label:
        tx = lx if lx is not None else 0.5 * (x1 + x2)
        ty = ly if ly is not None else 0.5 * (y1 + y2)
        ax.text(
            tx, ty, label, ha="center", va="center", fontsize=7.0, color=color,
            bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.90),
        )


def sci_tex(val: float) -> str:
    s = f"{float(val):.1e}"
    base, exp = s.split("e")
    return f"${base}\\times 10^{{{int(exp)}}}$"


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


def _fmt_q(q: float) -> str:
    if q < 1e-3:
        s = f"{q:.1e}"
        base, exp = s.split("e")
        return f"${base}{{\\times}}10^{{{int(exp)}}}$"
    return f"{q:.3f}"


# =====================================================================
# PAPER 2 ASSETS (manuscript/): Closed-Loop Control & 90k Bipartite
# =====================================================================

def make_p2_fig1_control_loop() -> None:
    fig, ax = plt.subplots(figsize=(11.2, 4.65))
    ax.set_xlim(0, 102)
    ax.set_ylim(0, 48)
    ax.axis("off")

    # Subtle outer/inner loop grouping frames
    outer_bg = FancyBboxPatch(
        (22.2, 0.8), 67.2, 46.2,
        boxstyle="round,pad=0.3,rounding_size=1.4",
        facecolor="#FAFBFC", edgecolor="#CBD5E1", linewidth=1.0, linestyle="--", zorder=0,
    )
    ax.add_patch(outer_bg)
    ax.text(
        23.4, 45.6,
        "Outer Loop: Anti-Windup PI Simplex Controller (Eq. 5, Props. 2\u20133)",
        ha="left", va="center", fontsize=7.6, fontweight="bold", color="#782857",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#FDF3F8", edgecolor="#E5B8D0", lw=0.8),
    )
    inner_bg = FancyBboxPatch(
        (54.8, 22.8), 31.2, 21.0,
        boxstyle="round,pad=0.25,rounding_size=1.2",
        facecolor="#F4FBF8", edgecolor="#80CBB2", linewidth=0.9, linestyle=":", zorder=1,
    )
    ax.add_patch(inner_bg)
    ax.text(
        70.4, 42.3,
        "Inner Loop: Dual Eigengap Control (Eq. 2)",
        ha="center", va="center", fontsize=7.2, fontweight="bold", color="#005A40",
    )

    draw_box(
        ax, 0.8, 24.4, 15.6, 16.5,
        "Multi-Sensor Inputs",
        r"Views $\{X^{(v)}\}_{v=1}^V$" + "\n"
        + r"8 Multi-View ($8{,}201$)" + "\n"
        + r"CITE-seq ($90{,}261$)",
        fc="#F4F6F8", ec="#555555", title_color="#222222",
    )
    # Exogenous disturbance summing junction (+ fault)
    dist_node = Circle((20.4, 32.65), 1.35, facecolor="#FFF5F5", edgecolor="#B22222", lw=1.35, zorder=4)
    ax.add_patch(dist_node)
    ax.text(20.4, 32.65, "+", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#B22222", zorder=5)
    ax.text(20.4, 41.3, "Exogenous Faults\n($\\sigma$ noise / dropout)", ha="center", va="center", fontsize=7.0, color="#8C1D18", fontweight="bold")
    ax.annotate("", xy=(20.4, 34.1), xytext=(20.4, 39.2), arrowprops=dict(arrowstyle="-|>,head_length=0.42,head_width=0.26", color="#B22222", lw=1.35))

    draw_box(
        ax, 24.4, 24.0, 26.8, 17.3,
        "Stiefel Plant (Eq. 1)",
        r"Orthogonal $Z^\top Z=I_r,\; Z^\top U^{(v)}=0$" + "\n"
        + r"Operator-norm scaling ($\sigma_{\max}^2$)" + "\n"
        + r"Dense $A^{(v)}$ ($n{\times}n$) or $\tilde{B}^{(v)}$ ($n{\times}m$)",
        fc="#EDF5FB", ec="#0072B2",
    )
    draw_box(
        ax, 56.0, 24.0, 28.8, 16.4,
        "Dual Eigengap Actuator (Prop. 1)",
        r"Fusion $S_{\mathrm{w}}/B_{\mathrm{w}}$ & edge pruning" + "\n"
        + r"Anchor Gram $\mathcal{O}(nm^2)$: $\mathrm{eigh}(\tilde{B}^\top \tilde{B})$" + "\n"
        + r"$\mu(t{+}1)=\mathrm{clip}(\mu+\eta_\mu(J_{\mathrm{spec}}-\epsilon_{\mathrm{spec}}))$",
        fc="#EEF8F3", ec="#009E73", title_color="#005A40",
    )
    draw_box(
        ax, 90.6, 25.0, 10.6, 15.2,
        "Controlled\nPartition",
        r"Subspace $F$" + "\n"
        + r"ISS bounded" + "\n"
        + r"Clusters $\hat{y}$",
        fc="#F4F6F8", ec="#555555", title_color="#222222",
    )
    draw_box(
        ax, 55.6, 2.2, 31.8, 14.8,
        "Cut & Null-SNR Sensor (Eqs. 3\u20134)",
        r"Intrinsic + consensus cuts & DOF residual $e_v(t)$" + "\n"
        + r"Null-SNR baseline $c_v^{\mathrm{null}}$ (column shuffle)" + "\n"
        + r"Double-centered $\tilde{\delta}_{jv}^{\mathrm{loc}}$ + Surrogate energy $\mathcal{V}(t)$",
        fc="#FFF6ED", ec="#D55E00", title_color="#8C3B00",
    )
    draw_box(
        ax, 12.0, 2.2, 35.6, 14.8,
        "PI Simplex Mirror-Descent Controller (Eq. 5)",
        r"Anti-windup integrator: $I_v(t{+}1)=(1-\beta_I)I_v(t)+\beta_I d_v(t)$" + "\n"
        + r"Global $w(t)\in\Delta^V$ or Anchor-Local $W_{\mathrm{loc}}(t)\in\mathbb{R}^{m\times V}$" + "\n"
        + r"$\Rightarrow$ Exponential attenuation $\propto e^{-(1+\kappa_I)\Delta e/\tau}$",
        fc="#FDF3F8", ec="#CC79A7", title_color="#782857",
    )

    def _ortho(pts, color="#333333", lw=1.45, ls="-"):
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        if len(pts) > 2:
            ax.plot(xs[:-1], ys[:-1], color=color, lw=lw, ls=ls, solid_capstyle="round", zorder=3)
        ax.annotate(
            "", xy=pts[-1], xytext=pts[-2],
            arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.28", color=color, lw=lw, ls=ls),
            zorder=3,
        )

    # Forward path arrows
    _ortho([(16.6, 32.65), (19.0, 32.65)], color="#333333")
    _ortho([(21.8, 32.65), (24.2, 32.65)], color="#333333")
    _ortho([(51.4, 32.65), (55.8, 32.65)], color="#0072B2")
    ax.text(53.6, 34.1, r"$A^{(v)}/\tilde{B}^{(v)}$", ha="center", va="bottom", fontsize=7.3, color="#0072B2", fontweight="bold")
    _ortho([(85.0, 32.65), (90.4, 32.65)], color="#009E73")

    # Feedback taps from Actuator and Plant to Sensor (cleanly separated vertical channels)
    _ortho([(73.5, 23.8), (73.5, 17.2)], color="#D55E00")
    ax.text(74.4, 20.4, r"$F(t),\;\Delta\lambda_c$", ha="left", va="center", fontsize=7.2, color="#8C3B00", fontweight="bold")
    _ortho([(43.0, 23.8), (43.0, 20.6), (62.5, 20.6), (62.5, 17.2)], color="#D55E00", ls="--")
    ax.text(
        52.8, 21.1, r"$Z,\;U^{(v)},\;\tilde{r}_v$",
        ha="center", va="bottom", fontsize=7.1, color="#8C3B00",
        bbox=dict(boxstyle="round,pad=0.14", facecolor="#FAFBFC", edgecolor="none"),
    )

    # Sensor -> PI Controller
    _ortho([(55.4, 9.6), (47.8, 9.6)], color="#8C3B00")
    ax.text(51.6, 10.7, r"$e_v(t)$", ha="center", va="bottom", fontsize=7.4, color="#8C3B00", fontweight="bold")

    # Branch takeoff dot (proper control block diagram junction!) splitting w(t) to Plant and w(t), W_loc(t) to Actuator
    _ortho([(31.0, 17.2), (31.0, 23.8)], color="#9E2A6B")
    takeoff = Circle((31.0, 19.2), 0.42, facecolor="#9E2A6B", edgecolor="#9E2A6B", zorder=5)
    ax.add_patch(takeoff)
    ax.text(29.8, 21.0, r"$w(t)$ to $Z$", ha="right", va="center", fontsize=7.2, color="#782857", fontweight="bold")
    _ortho([(31.0, 19.2), (58.2, 19.2), (58.2, 23.8)], color="#9E2A6B")
    ax.text(
        48.5, 18.5, r"$w(t),\;W_{\mathrm{loc}}(t)$",
        ha="center", va="top", fontsize=7.2, color="#782857", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.12", facecolor="#FAFBFC", edgecolor="none"),
    )

    fig.tight_layout(pad=0.25)
    fig.savefig(FIG_DIR / "p2_fig1_control_loop.pdf", bbox_inches="tight")
    plt.close(fig)


def make_p2_fig2_dynamics(traj: dict, traj3: dict) -> None:
    fig, axs = plt.subplots(2, 2, figsize=(11.0, 6.7))

    ax = axs[0, 0]
    clean_d = traj["clean_smooth"]
    ds_styles = [
        ("#1B4332", "-", "o", 1.8),
        ("#0072B2", "-", "s", 1.9),
        ("#56B4E9", "--", "^", 1.5),
        ("#009E73", "-.", "D", 1.8),
        ("#9E0142", "--", "v", 1.8),
        ("#CC79A7", ":", "<", 1.6),
        ("#D55E00", "-", "X", 1.9),
        ("#E69F00", "-.", "p", 1.6),
    ]
    for (ds_name, d), (col, ls, mk, lw) in zip(clean_d.items(), ds_styles):
        vh = np.array(d["lyapunov_history"], dtype=float)
        norm_v = vh / max(vh[0], 1e-12)
        ax.plot(
            norm_v,
            label=ds_name,
            color=col, ls=ls, marker=mk, markevery=6, markersize=3.8, lw=lw, alpha=0.92,
        )
    ax.axhline(1.0, color="#666666", lw=0.8, ls=":")
    ax.axvline(15, color="#444444", lw=0.9, ls="--")
    ax.text(
        15.6, 1.50, "Warmup ends ($t=15$)\n6/8 net, 8/8 post-warmup decay",
        ha="left", va="top", fontsize=6.5, color="#333333",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#CBD5E1", alpha=0.90, lw=0.6),
    )
    ax.set_title(rf"(a) Normalized Surrogate Energy $\mathcal{{V}}(t)/\mathcal{{V}}(0)$ ({len(clean_d)} Datasets)")
    ax.set_xlabel(r"Closed-loop iteration $t$")
    ax.set_ylabel(r"$\mathcal{V}(t)/\mathcal{V}(0)$")
    ax.set_ylim(0.0, 1.72)
    ax.legend(loc="upper right", ncol=2, fontsize=6.1, frameon=True, framealpha=0.94)
    ax.grid(alpha=0.20, ls=":")

    ax = axs[0, 1]
    um = clean_d["UCI-mfeat"]
    t_steps = np.arange(len(um["spectral_gap_history"]))
    gap = np.array(um["spectral_gap_history"], dtype=float)
    mu = np.array(um["mu_history"], dtype=float)
    gap_ratio = gap[-1] / max(gap[0], 1e-12)
    l1 = ax.plot(t_steps, gap, color="#0072B2", lw=2.1, label=r"Spectral gap $\lambda_{c+1}-\lambda_c$ (UCI-mfeat)")
    ax.set_xlabel(r"Closed-loop iteration $t$")
    ax.set_ylabel(r"Normalized Laplacian gap $\Delta\lambda_c$", color="#0072B2")
    ax.tick_params(axis="y", labelcolor="#0072B2")
    ax.axvline(15, color="#444444", ls="--", lw=1.0)
    ax.text(
        14.0, gap.max() * 0.90, "Warmup ends\n(t = 15)",
        ha="right", va="top", fontsize=7.0, color="#333333",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.88),
    )
    ax.annotate(
        f"{gap_ratio:.2f}\u00d7 eigengap\n({gap[0]:.4f} \u2192 {gap[-1]:.4f})",
        xy=(30, gap[30]), xytext=(23.5, gap.max() * 0.42),
        arrowprops=dict(arrowstyle="->", color="#0072B2", lw=1.0),
        fontsize=6.9, color="#003B5C", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.20", facecolor="#F5F9FC", edgecolor="#B5D3E7", lw=0.7),
    )
    ax_r = ax.twinx()
    ax_r.spines["top"].set_visible(False)
    l2 = ax_r.plot(t_steps, mu, color="#009E73", lw=1.8, ls="-.", label=r"Dual integral gain $\mu(t)$")
    ax_r.set_ylabel(r"Dual gain $\mu(t)$", color="#009E73")
    ax_r.tick_params(axis="y", labelcolor="#009E73")
    ax.set_title(r"(b) Spectral-Gap Tracking on UCI-mfeat ($n=2{,}000$, 6 views)")
    lines = l1 + l2
    ax.legend(lines, [l.get_label() for l in lines], loc="center right", fontsize=6.6, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.20, ls=":")

    ax = axs[1, 0]
    wh_pi = np.array(traj["corrupted_smooth"]["BBC4view_View 1"]["weights_history"], dtype=float)
    wh_null = np.array(traj3["corrupted"]["BBC4view_View 1"]["weights_history"], dtype=float)
    wh_dz = np.array(traj["corrupted_dz"]["BBC4view_View 1"]["weights_history"], dtype=float)
    wh_p = np.array(traj["corrupted_ponly"]["BBC4view_View 1"]["weights_history"], dtype=float)
    t_w = np.arange(len(wh_pi))
    ax.plot(t_w, wh_pi[:, 0], color="#D55E00", lw=2.1, label=f"Smooth PI: View 1 ({wh_pi[-1,0]:.3f})")
    ax.plot(t_w, wh_null[:, 0], color="#9E0142", lw=2.1, ls="-", label=f"Null-SNR PI: View 1 ({wh_null[-1,0]:.3f})")
    ax.plot(t_w, wh_pi[:, 1], color="#0072B2", lw=2.0, label=f"Smooth PI: View 2 ({wh_pi[-1,1]:.3f})")
    ax.plot(t_w, wh_dz[:, 0], color="#CC79A7", lw=1.7, ls="-.", label=f"DZ-PI: View 1 ({wh_dz[-1,0]:.3f})")
    ax.plot(t_w, wh_p[:, 0], color="#D55E00", lw=1.5, ls="--", label=rf"P-only ($\kappa_I=0$): View 1 ({wh_p[-1,0]:.3f})")
    ax.axhline(1.0 / 4.0, color="#666666", lw=1.2, ls=":", label="w/o Feedback (0.250)")
    ax.set_title(r"(c) View Control under BBC4view View 1 Fault ($\sigma=4$)")
    ax.set_xlabel(r"Closed-loop iteration $t$")
    ax.set_ylabel(r"View weight $w_v(t)$")
    ax.set_ylim(-0.015, 0.46)
    ax.legend(loc="upper right", fontsize=6.2, frameon=True, framealpha=0.94)
    ax.grid(alpha=0.20, ls=":")
    ax_c = ax

    ax = axs[1, 1]
    specs = [
        ("MSRC-v1_View 1", 0, "View 1 (CM)", "#D55E00", "-"),
        ("MSRC-v1_View 2", 1, "View 2 (HOG)", "#0072B2", "--"),
        ("MSRC-v1_View 3", 2, "View 3 (GIST)", "#009E73", "-."),
    ]
    for key, idx_v, lbl, col, ls in specs:
        wh = np.array(traj["corrupted_smooth"][key]["weights_history"], dtype=float)
        wh3 = np.array(traj3["corrupted"][key]["weights_history"], dtype=float)
        ax.plot(
            np.arange(len(wh)), wh[:, idx_v], color=col, ls=ls, lw=2.0,
            label=f"{lbl}: Smooth {wh[-1, idx_v]:.3f} | Null-SNR {wh3[-1, idx_v]:.3f}",
        )
    ax.set_title(r"(d) Cross-View Fault Suppression on MSRC-v1 ($\sigma=4, 60\%$ drop)")
    ax.set_xlabel(r"Closed-loop iteration $t$")
    ax.set_ylabel(r"Corrupted weight $w_{\mathrm{corr}}(t)$")
    ax.set_ylim(-0.008, 0.25)
    ax.legend(loc="upper right", fontsize=6.5, frameon=True, framealpha=0.94)
    ax.grid(alpha=0.20, ls=":")

    fig.tight_layout(h_pad=2.1, w_pad=2.1)

    # Create zoomed inset AFTER tight_layout to avoid tight_layout warning & legend overlap
    ax_in = inset_axes(ax_c, width="100%", height="100%", bbox_to_anchor=(0.36, 0.22, 0.58, 0.28), bbox_transform=ax_c.transAxes, borderpad=0)
    ax_in.plot(t_w, wh_pi[:, 0], color="#D55E00", lw=1.8)
    ax_in.plot(t_w, wh_null[:, 0], color="#9E0142", lw=1.8)
    ax_in.plot(t_w, wh_dz[:, 0], color="#CC79A7", lw=1.4, ls="-.")
    ax_in.plot(t_w, wh_p[:, 0], color="#D55E00", lw=1.3, ls="--")
    ax_in.set_xlim(12, 44)
    ax_in.set_ylim(-0.002, 0.072)
    ax_in.tick_params(labelsize=6.0)
    ax_in.set_title("Steady-State Rejection ($t \\geq 12$)", fontsize=6.4, pad=2)
    ax_in.grid(alpha=0.25, ls=":")

    fig.savefig(FIG_DIR / "p2_fig2_dynamics.pdf", bbox_inches="tight")
    plt.close(fig)


def make_p2_fig3_fault_tolerance(stress: pd.DataFrame, stress3: pd.DataFrame) -> None:
    slots = ["View 1", "View 2", "View 3"]
    comb = pd.concat([stress, stress3], ignore_index=True)
    all_sigs = [0.0, 0.5, 1.0, 2.0, 4.0]
    sig_to_idx = {s: i for i, s in enumerate(all_sigs)}
    ari_methods = [
        "CL-VSSC (Smooth PI)",
        "CL-VSSC (Null-SNR PI)",
        "CL-VSSC (DZ-PI)",
        "CL-VSSC (w/o Feedback)",
        "SNF",
        "NEMO",
        "MCGC",
        "Seurat-WNN",
        "Attention-MOAE",
        "Subtype-GAN",
    ]
    weight_methods = [
        "CL-VSSC (Smooth PI)",
        "CL-VSSC (Null-SNR PI)",
        "CL-VSSC (DZ-PI)",
        "CL-VSSC (w/o Feedback)",
        "MCGC",
        "Seurat-WNN",
        "Attention-MOAE",
    ]
    s4 = comb[comb["noise_sigma"] == 4.0]
    piv_w4 = s4.pivot_table(index=["dataset", "slot", "seed"], columns="method", values="w_corrupted")
    w_comps = ["CL-VSSC (DZ-PI)", "CL-VSSC (w/o Feedback)", "MCGC", "Seurat-WNN", "Attention-MOAE"]
    pvals_w = [float(wilcoxon((piv_w4[c] - piv_w4["CL-VSSC (Null-SNR PI)"]).dropna(), alternative="greater")[1]) for c in w_comps]
    max_qw = max(_bh_fdr(pvals_w))
    wins_w = int((piv_w4["MCGC"] > piv_w4["CL-VSSC (Null-SNR PI)"]).sum())

    fig, axs = plt.subplots(2, 3, figsize=(11.5, 5.75), sharex=True)
    for col_idx, slot in enumerate(slots):
        sub_m = comb[comb["slot"] == slot]
        ax_top = axs[0, col_idx]
        n_ari = len(ari_methods)
        for m_idx, m in enumerate(ari_methods):
            s = sub_m[sub_m["method"] == m]
            grp = s.groupby("noise_sigma")["clean_retention_ari"]
            m_sigs = sorted(s["noise_sigma"].unique())
            means = grp.mean().reindex(m_sigs)
            se = (grp.std() / np.sqrt(grp.count())).reindex(m_sigs)
            dx = (m_idx - 0.5 * (n_ari - 1)) * 0.018
            x_ord = [sig_to_idx[float(sv)] + dx for sv in m_sigs]
            ax_top.errorbar(
                x_ord, means.to_numpy(), yerr=se.to_numpy(),
                label=DISPLAY_P2[m], color=PALETTE[m], linestyle=LINESTYLES[m],
                marker=MARKERS[m], markersize=4.8 if "Null-SNR" in m else 4.0,
                lw=2.1 if ("Smooth" in m or "Null-SNR" in m or "DZ-PI" in m) else 1.25, capsize=2.0,
            )
        ax_top.set_title(f"{slot} Corruption", fontweight="bold")
        if col_idx == 0:
            ax_top.set_ylabel("Clean Partition Retention (ARI)")
        ax_top.set_ylim(0.10, 1.04)
        ax_top.grid(alpha=0.20, ls=":")

        ax_bot = axs[1, col_idx]
        n_wt = len(weight_methods)
        for m_idx, m in enumerate(weight_methods):
            s = sub_m[sub_m["method"] == m]
            grp = s.groupby("noise_sigma")["w_corrupted"]
            m_sigs = sorted(s["noise_sigma"].unique())
            means = grp.mean().reindex(m_sigs)
            se = (grp.std() / np.sqrt(grp.count())).reindex(m_sigs)
            dx = (m_idx - 0.5 * (n_wt - 1)) * 0.018
            x_ord = [sig_to_idx[float(sv)] + dx for sv in m_sigs]
            ax_bot.errorbar(
                x_ord, means.to_numpy(), yerr=se.to_numpy(),
                label=DISPLAY_P2[m], color=PALETTE[m], linestyle=LINESTYLES[m],
                marker=MARKERS[m], markersize=4.8 if "Null-SNR" in m else 4.0,
                lw=2.1 if ("Smooth" in m or "Null-SNR" in m or "DZ-PI" in m) else 1.25, capsize=2.0,
            )
        ax_bot.set_xlabel(r"Noise severity $\sigma$ (dropout $0\% \rightarrow 60\%$)")
        if col_idx == 0:
            ax_bot.set_ylabel(r"Corrupted weight $w_{\mathrm{corr}}$")
            ax_bot.text(
                2.4, 0.35, f"{wins_w}/{len(piv_w4)} wins\n($q={_fmt_q(max_qw).strip('$')}$)",
                ha="center", va="center", fontsize=6.9, color="#782857", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.22", facecolor="#FDF3F8", edgecolor="#E5B8D0", lw=0.8),
            )
        ax_bot.set_ylim(-0.01, 0.42)
        ax_bot.set_xticks(np.arange(len(all_sigs)))
        ax_bot.set_xticklabels([f"{sv:.1f}" for sv in all_sigs])
        ax_bot.grid(alpha=0.20, ls=":")

    handles, labels = axs[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=5, frameon=True, fontsize=7.2)
    fig.tight_layout(rect=[0, 0, 1, 0.90], h_pad=1.6, w_pad=1.5)
    fig.savefig(FIG_DIR / "p2_fig3_fault_tolerance.pdf", bbox_inches="tight")
    plt.close(fig)


def make_p2_fig4_singlecell_scale(
    sc_bench: pd.DataFrame,
    sc_fault: pd.DataFrame,
    scale: pd.DataFrame,
    sc_bench3: pd.DataFrame,
    sc_fault3: pd.DataFrame,
    sc_scale3: pd.DataFrame,
) -> None:
    fig, axs = plt.subplots(2, 2, figsize=(11.4, 6.85))
    comb_b = pd.concat([sc_bench, sc_bench3], ignore_index=True)
    comb_f = pd.concat([sc_fault, sc_fault3], ignore_index=True)

    ax = axs[0, 0]
    ds_order = ["BMMC-Site1", "BMMC-Site2", "BMMC-10k", "BMMC-30k"]
    m_order = ["CL-VSSC-Anchor", "CL-VSSC-Anchor (Local+Null)", "LMVSC", "Seurat-WNN", "Attention-MOAE", "Subtype-GAN"]
    x = np.arange(len(ds_order))
    bw = 0.13
    for idx, m in enumerate(m_order):
        sub = comb_b[comb_b["method"] == m].groupby("dataset")["nmi"].agg(["mean", "std"]).reindex(ds_order)
        ax.bar(
            x + (idx - 2.5) * bw, sub["mean"], width=bw, yerr=sub["std"], capsize=1.8,
            color=PALETTE[m], label=DISPLAY_P2[m], edgecolor="white", linewidth=0.5,
        )
    ax.set_xticks(x)
    ax.set_xticklabels(ds_order, rotation=10)
    ax.set_ylabel("Ground-truth Cell-Type NMI")
    ax.set_title("(a) CITE-seq BMMC Benchmarks (39–45 Cell Types)")
    ax.set_ylim(0.45, 0.77)
    ax.grid(axis="y", alpha=0.20, ls=":")
    ax.legend(loc="upper left", ncol=2, fontsize=6.1, frameon=True, framealpha=0.93)

    ax = axs[0, 1]
    sigmas = [0.0, 1.5, 3.0]
    f_methods = [
        "CL-VSSC-Anchor",
        "CL-VSSC-Anchor (Local+Null)",
        "CL-VSSC-Anchor (DZ-PI)",
        "CL-VSSC-Anchor (w/o FB)",
        "LMVSC",
        "Seurat-WNN",
        "Attention-MOAE",
        "Subtype-GAN",
    ]
    sub_adt = comb_f[comb_f["corrupted_modality"] == "Protein_ADT"]
    n_fm = len(f_methods)
    for m_idx, m in enumerate(f_methods):
        grp = sub_adt[sub_adt["method"] == m].groupby("noise_sigma")["gt_ari"]
        means = grp.mean().reindex(sigmas)
        se = (grp.std() / np.sqrt(grp.count())).reindex(sigmas).fillna(0.0)
        dx = (m_idx - 0.5 * (n_fm - 1)) * 0.022
        xs_m = [sv + dx if sv > 0 else sv for sv in sigmas]
        ax.errorbar(
            xs_m, means.to_numpy(), yerr=se.to_numpy(), label=DISPLAY_P2[m],
            color=PALETTE[m], linestyle=LINESTYLES[m], marker=MARKERS[m],
            lw=2.2 if m in ("CL-VSSC-Anchor", "CL-VSSC-Anchor (Local+Null)") else 1.35,
            markersize=4.8, capsize=2.0,
        )
    ax.annotate(
        "CL-VSSC-Anchor: \u221213.2% drop (0.169)\nvs. Subtype-GAN \u221260.8%, Att.-MOAE \u221221.5%",
        xy=(2.98, 0.169), xytext=(1.08, 0.088),
        arrowprops=dict(arrowstyle="->", color="#0072B2", lw=1.1),
        fontsize=6.1, color="#003B5C", fontweight="bold", ha="center",
        bbox=dict(boxstyle="round,pad=0.20", facecolor="#F0F7FC", edgecolor="#9BC4E2", lw=0.7),
    )
    ax.set_xticks(sigmas)
    ax.set_xlabel(r"ADT surface-protein noise $\sigma$ (dropout $0\%\rightarrow 50\%$)")
    ax.set_ylabel("Ground-truth Cell-Type ARI")
    ax.set_title(r"(b) BMMC-10k Protein ADT Fault Test ($n=10{,}000$, $\pm 1$ SE)")
    ax.set_ylim(0.05, 0.52)
    ax.grid(alpha=0.20, ls=":")
    ax.legend(loc="upper right", ncol=2, fontsize=5.7, frameon=True, framealpha=0.94)

    ax = axs[1, 0]
    s_methods = ["CL-VSSC-Anchor", "CL-VSSC (Dense)", "SNF", "MCGC", "LMVSC", "Subtype-GAN"]
    for m in s_methods:
        sub = scale[scale["method"] == m].dropna(subset=["runtime_sec"]).sort_values("n_cells")
        ax.loglog(
            sub["n_cells"], sub["runtime_sec"],
            label=DISPLAY_P2[m], color=PALETTE[m], linestyle=LINESTYLES[m],
            marker=MARKERS[m], lw=2.2 if "Anchor" in m else 1.4, markersize=5.0,
        )
    sub3 = sc_scale3[sc_scale3["method"] == "CL-VSSC-Anchor (Local+Null)"].sort_values("n_cells")
    ax.loglog(
        sub3["n_cells"], sub3["runtime_sec"],
        label="Anchor Local+Null (L4)", color=PALETTE["CL-VSSC-Anchor (Local+Null)"],
        linestyle="--", marker="*", lw=1.7, markersize=5.2,
    )
    ax.annotate("", xy=(10000, 4.60), xytext=(10000, 93.58), arrowprops=dict(arrowstyle="<->", color="#003B5C", lw=1.2))
    ax.text(11200, 22.0, "20.3\u00d7 faster\n(4.60 vs. 93.6 s)", fontsize=6.7, color="#003B5C", fontweight="bold")
    ax.set_xlabel(r"Number of single cells $n$ (log scale)")
    ax.set_ylabel("GPU wall-clock runtime (s, log)")
    ax.set_title(r"(c) Runtime Scaling ($n = 1{,}000 \rightarrow 90{,}261$)")
    ax.grid(True, which="both", alpha=0.20, ls=":")
    ax.legend(loc="upper left", ncol=2, fontsize=6.2, frameon=True, framealpha=0.93)

    ax = axs[1, 1]
    for m in s_methods:
        sub = scale[scale["method"] == m].dropna(subset=["peak_vram_mb"]).sort_values("n_cells")
        ax.loglog(
            sub["n_cells"], sub["peak_vram_mb"],
            label=DISPLAY_P2[m], color=PALETTE[m], linestyle=LINESTYLES[m],
            marker=MARKERS[m], lw=2.2 if "Anchor" in m else 1.4, markersize=5.0,
        )
    ax.loglog(
        sub3["n_cells"], sub3["peak_vram_mb"],
        label="Anchor Local+Null (L4)", color=PALETTE["CL-VSSC-Anchor (Local+Null)"],
        linestyle="--", marker="*", lw=1.7, markersize=5.2,
    )
    ax.axhline(8192, color="#B22222", ls=":", lw=1.0, label="8 GB GPU ceiling")
    ax.annotate("", xy=(10000, 603.0), xytext=(10000, 8002.0), arrowprops=dict(arrowstyle="<->", color="#003B5C", lw=1.2))
    ax.text(11200, 2150.0, "13.3\u00d7 lower\n(603 vs. 8,002 MB)", fontsize=6.7, color="#003B5C", fontweight="bold")
    ax.set_xlabel(r"Number of single cells $n$ (log scale)")
    ax.set_ylabel("Peak GPU VRAM (MB, log)")
    ax.set_title(r"(d) Peak Memory Scaling ($13.3\times$ Lower at 10k)")
    ax.grid(True, which="both", alpha=0.20, ls=":")
    ax.legend(loc="lower right", ncol=2, fontsize=6.2, frameon=True, framealpha=0.93)

    fig.tight_layout(h_pad=2.1, w_pad=2.0)
    fig.savefig(FIG_DIR / "p2_fig4_singlecell_scale.pdf", bbox_inches="tight")
    plt.close(fig)


def make_p2_fig5_sensitivity(sens_pi: pd.DataFrame, sens_mu: pd.DataFrame, sens_anc: pd.DataFrame) -> None:
    fig, axs = plt.subplots(1, 3, figsize=(13.0, 4.1))

    ax = axs[0]
    kappas = sorted(sens_pi["kappa_i"].unique())
    taus = sorted(sens_pi["tau"].unique())
    piv_ari = sens_pi.groupby(["kappa_i", "tau"])["fault_retention_ari"].mean().unstack().loc[kappas, taus]
    piv_cln = sens_pi.groupby(["kappa_i", "tau"])["clean_ari"].mean().unstack().loc[kappas, taus]
    mat = piv_ari.to_numpy()
    vmin = max(0.0, float(mat.min()) - 0.02)
    vmax = min(1.0, float(mat.max()) + 0.02)
    mid_th = 0.52 * vmin + 0.48 * vmax
    im = ax.imshow(mat, cmap="YlGnBu", aspect="auto", vmin=vmin, vmax=vmax)
    ax.set_xticks(np.arange(len(taus)))
    ax.set_xticklabels([f"{t:.2f}" for t in taus])
    ax.set_yticks(np.arange(len(kappas)))
    ax.set_yticklabels([f"{k:.2f}" for k in kappas])
    ax.set_xlabel(r"Mirror-descent entropy temperature $\tau$")
    ax.set_ylabel(r"Integral gain $\kappa_I$")
    ax.set_title(r"(a) PI Grid: Mean Fault Ret. ARI (Clean ARI)", pad=8)
    for i in range(len(kappas)):
        for j in range(len(taus)):
            v_ari = mat[i, j]
            v_cln = float(piv_cln.iloc[i, j])
            txt_c = "white" if v_ari >= mid_th else "#111111"
            is_def = abs(kappas[i] - 0.35) < 1e-6 and abs(taus[j] - 0.20) < 1e-6
            y_txt = i + 0.09 if is_def else i
            ax.text(j, y_txt, f"{v_ari:.2f}\n({v_cln:.2f})", ha="center", va="center",
                    color=txt_c, fontweight="bold" if is_def else "normal", fontsize=6.8)
            if is_def:
                ax.add_patch(plt.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False, edgecolor="#D55E00", lw=2.0))
                ax.text(j, i - 0.43, "Default", ha="center", va="top", fontsize=5.7, color="#D55E00", fontweight="bold")
    fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03, label="Mean Fault Retention ARI (BBC4view & MSRC-v1)")

    ax = axs[1]
    mus = sorted(sens_mu["mu_max"].unique())
    bbc_m = sens_mu[sens_mu["dataset"] == "BBC4view"].set_index("mu_max").reindex(mus)
    msrc_m = sens_mu[sens_mu["dataset"] == "MSRC-v1"].set_index("mu_max").reindex(mus)
    l1 = ax.plot(mus, bbc_m["silhouette"], "-o", color="#0072B2", lw=2.0, markersize=5.0, label="BBC4view Silhouette")
    l2 = ax.plot(mus, msrc_m["silhouette"], "--s", color="#01665E", lw=2.0, markersize=4.8, label="MSRC-v1 Silhouette")
    ax.set_xlabel(r"Dual spectral-gap ceiling $\mu_{\max}$")
    ax.set_ylabel("Mean Silhouette score", color="#003B5C")
    s_lo = float(min(bbc_m["silhouette"].min(), msrc_m["silhouette"].min())) - 0.008
    s_hi = float(max(bbc_m["silhouette"].max(), msrc_m["silhouette"].max())) + 0.022
    ax.set_ylim(s_lo, s_hi)
    ax.set_xticks(mus)
    ax.axvline(0.12, color="#D55E00", ls=":", lw=1.3)
    ax.text(0.125, s_lo + 0.004, "Default\n0.12", fontsize=6.9, color="#D55E00", fontweight="bold")
    ax_r = ax.twinx()
    ax_r.spines["top"].set_visible(False)
    l3 = ax_r.plot(mus, bbc_m["gap_final"], "-.^", color="#D55E00", lw=1.8, markersize=4.8, label=r"BBC4view Gap $\Delta\lambda_c$")
    l4 = ax_r.plot(mus, msrc_m["gap_final"], ":d", color="#CC79A7", lw=1.9, markersize=4.8, label=r"MSRC-v1 Gap $\Delta\lambda_c$")
    ax_r.set_ylabel(r"Spectral gap $\Delta\lambda_c$", color="#8C3B00")
    ax_r.tick_params(axis="y", labelcolor="#8C3B00")
    g_lo = float(min(bbc_m["gap_final"].min(), msrc_m["gap_final"].min())) - 0.008
    g_hi = float(max(bbc_m["gap_final"].max(), msrc_m["gap_final"].max())) + 0.022
    ax_r.set_ylim(g_lo, g_hi)
    lines = l1 + l2 + l3 + l4
    ax.legend(lines, [l.get_label() for l in lines], loc="upper left", ncol=2, fontsize=6.0, frameon=True, framealpha=0.93)
    ax.set_title(r"(b) Spectral-Gap Gain $\mu_{\max}$ Sweep", pad=8)
    ax.grid(alpha=0.20, ls=":")

    ax = axs[2]
    anc = sens_anc.sort_values("n_anchors")
    ms = anc["n_anchors"].to_numpy()
    p1 = ax.plot(ms, anc["clean_nmi"], "-o", color="#0072B2", lw=2.0, markersize=5.0, label="Clean NMI")
    p2 = ax.plot(ms, anc["adt_fault_acc"], "-s", color="#9E0142", lw=2.0, markersize=4.8, label="ADT-Fault ACC")
    p3 = ax.plot(ms, anc["adt_fault_ari"], "--^", color="#009E73", lw=1.8, markersize=4.8, label="ADT-Fault ARI")
    ax.axvline(384, color="#D55E00", ls=":", lw=1.3)
    ax.text(398, 0.08, "Default\nm=384", fontsize=6.9, color="#D55E00", fontweight="bold")
    ax.set_xlabel(r"Landmark anchor budget $m$")
    ax.set_ylabel("BMMC-10k Clustering Score")
    ax.set_xticks(ms)
    ax.set_xticklabels([str(int(v)) for v in ms], fontsize=7.6, rotation=18)
    ax.set_xlim(95, 810)
    ax.set_ylim(0.03, 0.76)
    ax_r2 = ax.twinx()
    ax_r2.spines["top"].set_visible(False)
    p4 = ax_r2.plot(ms, anc["runtime_sec"], ":D", color="#555555", lw=1.7, markersize=4.5, label="L4 Runtime (s)")
    ax_r2.set_ylabel("L4 GPU Runtime (s)", color="#555555")
    ax_r2.tick_params(axis="y", labelcolor="#555555")
    ax_r2.set_ylim(3.0, 8.8)
    lines2 = p1 + p2 + p3 + p4
    ax.legend(lines2, [l.get_label() for l in lines2], loc="upper right", ncol=2, fontsize=6.2, frameon=True, framealpha=0.94)
    ax.set_title(r"(c) BMMC-10k Landmark Budget $m$ Sweep", pad=8)
    ax.grid(alpha=0.20, ls=":")

    fig.tight_layout(w_pad=2.1)
    fig.savefig(FIG_DIR / "p2_fig5_sensitivity.pdf", bbox_inches="tight")
    plt.close(fig)


def write_p2_tab1_controller_ablation(
    bench: pd.DataFrame,
    ksens: pd.DataFrame,
    stress: pd.DataFrame,
    traj: dict,
    bm3: pd.DataFrame,
    ksens3: pd.DataFrame,
    stress3: pd.DataFrame,
    traj3: dict,
) -> None:
    ab_methods = [
        "CL-VSSC (Smooth PI)",
        "CL-VSSC (Null-SNR PI)",
        "CL-VSSC (DZ-PI)",
        "CL-VSSC (P-only)",
        "CL-VSSC (w/o Feedback)",
        "CL-VSSC (w/o SpecCtrl)",
    ]
    comb_b = pd.concat([bench, bm3], ignore_index=True)
    comb_k = pd.concat([ksens, ksens3], ignore_index=True)
    comb_s = pd.concat([stress, stress3], ignore_index=True)
    s4 = comb_s[comb_s["noise_sigma"] == 4.0]
    bbc_map = {
        "CL-VSSC (Smooth PI)": f"{traj['corrupted_smooth']['BBC4view_View 1']['weights_history'][-1][0]:.3f}",
        "CL-VSSC (Null-SNR PI)": f"{traj3['corrupted']['BBC4view_View 1']['weights_history'][-1][0]:.3f}",
        "CL-VSSC (DZ-PI)": f"{traj['corrupted_dz']['BBC4view_View 1']['weights_history'][-1][0]:.3f}",
        "CL-VSSC (P-only)": f"{traj['corrupted_ponly']['BBC4view_View 1']['weights_history'][-1][0]:.3f}",
        "CL-VSSC (w/o Feedback)": "0.250",
        "CL-VSSC (w/o SpecCtrl)": "---",
    }

    stats_rows = []
    for m in ab_methods:
        b = comb_b[comb_b["method"] == m]
        ksub = comb_k[comb_k["method"] == m]
        st_m = s4[s4["method"] == m]
        stats_rows.append({
            "method": m,
            "ari": float(b["ari"].mean()),
            "nmi": float(b["nmi"].mean()),
            "acc": float(b["acc"].mean()),
            "sil": float(b["silhouette"].mean()),
            "kari": float(ksub["ari"].mean()) if len(ksub) else float("nan"),
            "bbc_w": bbc_map[m],
            "w_corr": float(st_m["w_corrupted"].mean()) if len(st_m) else float("nan"),
            "gt_ari": float(st_m["gt_ari"].mean()) if len(st_m) else float("nan"),
            "ret_ari": float(st_m["clean_retention_ari"].mean()) if len(st_m) else float("nan"),
        })

    max_ari = max(r["ari"] for r in stats_rows)
    max_nmi = max(r["nmi"] for r in stats_rows)
    max_acc = max(r["acc"] for r in stats_rows)
    max_sil = max(r["sil"] for r in stats_rows)
    max_kari = max(r["kari"] for r in stats_rows if not np.isnan(r["kari"]))
    min_bbcw = min(float(r["bbc_w"]) for r in stats_rows if r["bbc_w"] != "---")
    min_wcorr = min(r["w_corr"] for r in stats_rows if not np.isnan(r["w_corr"]))
    max_gt = max(r["gt_ari"] for r in stats_rows if not np.isnan(r["gt_ari"]))

    lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\caption{Nominal-Baseline Controller Ablation (8 Public Multi-View Benchmarks, $N=8{,}201$) and $\sigma=4.0$ Sensor Fault Rejection}",
        r"\label{tab:p2_ablation}",
        r"\scriptsize",
        r"\renewcommand{\arraystretch}{1.14}",
        r"\setlength{\tabcolsep}{3.0pt}",
        r"\begin{tabular}{lcccccccc}",
        r"\toprule",
        r"Variant & \shortstack{Clean\\ARI} & \shortstack{Clean\\NMI} & \shortstack{Clean\\ACC} & \shortstack{Clean\\Sil.} & \shortstack{$k$-Sweep\\ARI} & \shortstack{BBC4v Fault\\$w_1$} & \shortstack{Fault Mean\\$w_{\mathrm{corr}}$} & \shortstack{Fault GT ARI\\(Ret.\ ARI)} \\",
        r"\midrule",
    ]
    for r in stats_rows:
        m = r["method"]
        lbl = DISPLAY_P2[m]
        ari_s = f"\\textbf{{{r['ari']:.3f}}}" if abs(r["ari"] - max_ari) < 5e-4 else f"{r['ari']:.3f}"
        nmi_s = f"\\textbf{{{r['nmi']:.3f}}}" if abs(r["nmi"] - max_nmi) < 5e-4 else f"{r['nmi']:.3f}"
        acc_s = f"\\textbf{{{r['acc']:.3f}}}" if abs(r["acc"] - max_acc) < 5e-4 else f"{r['acc']:.3f}"
        sil_s = f"\\textbf{{{r['sil']:.3f}}}" if abs(r["sil"] - max_sil) < 5e-4 else f"{r['sil']:.3f}"
        k_s = "---" if np.isnan(r["kari"]) else (f"\\textbf{{{r['kari']:.3f}}}" if abs(r["kari"] - max_kari) < 5e-4 else f"{r['kari']:.3f}")
        bbc_s = "---" if r["bbc_w"] == "---" else (f"\\textbf{{{r['bbc_w']}}}" if abs(float(r["bbc_w"]) - min_bbcw) < 5e-4 else r["bbc_w"])
        wc_s = "---" if np.isnan(r["w_corr"]) else (f"\\textbf{{{r['w_corr']:.3f}}}" if abs(r["w_corr"] - min_wcorr) < 5e-4 else f"{r['w_corr']:.3f}")
        if np.isnan(r["gt_ari"]):
            gt_s = "---"
        elif abs(r["gt_ari"] - max_gt) < 5e-4:
            gt_s = f"\\textbf{{{r['gt_ari']:.3f}}} ({r['ret_ari']:.3f})"
        else:
            gt_s = f"{r['gt_ari']:.3f} ({r['ret_ari']:.3f})"
        lines.append(f"{lbl} & {ari_s} & {nmi_s} & {acc_s} & {sil_s} & {k_s} & {bbc_s} & {wc_s} & {gt_s} \\\\")

    lines.extend([r"\bottomrule", r"\end{tabular}", r"\end{table*}"])
    (TAB_DIR / "p2_tab1_controller_ablation.tex").write_text("\n".join(lines) + "\n")


def write_p2_tab2_fault_stress(stress: pd.DataFrame, stress3: pd.DataFrame) -> None:
    comb_s = pd.concat([stress, stress3], ignore_index=True)
    methods = [
        "CL-VSSC (Smooth PI)",
        "CL-VSSC (Null-SNR PI)",
        "CL-VSSC (DZ-PI)",
        "CL-VSSC (w/o Feedback)",
        "SNF",
        "NEMO",
        "MCGC",
        "Seurat-WNN",
        "Attention-MOAE",
        "Subtype-GAN",
    ]
    slots = ["View 1", "View 2", "View 3"]

    lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\caption{Cross-View Sensor-Fault Stress Summary across BBC4view, MSRC-v1, 3Sources, and Yale (4 Datasets $\times$ 3 Seeds = 12 Runs per Setting; One-Sided Paired Wilcoxon BH-FDR $q$ Across $n=36$ $\sigma=4.0$ Runs, with $q = 1.46{\times}10^{-11}$ Fault-Weight Suppression vs.\ Every Weighted Baseline)}",
        r"\label{tab:p2_fault}",
        r"\scriptsize",
        r"\renewcommand{\arraystretch}{1.14}",
        r"\setlength{\tabcolsep}{2.2pt}",
        r"\begin{tabular}{llcccccccccc}",
        r"\toprule",
        r"Fault Scenario & Metric & \shortstack{Smooth\\PI} & \shortstack{Null-\\SNR} & \shortstack{DZ-\\PI} & \shortstack{w/o\\FB} & SNF & NEMO & MCGC & \shortstack{Seurat\\WNN} & \shortstack{Att.\\MOAE} & \shortstack{Sub.\\GAN} \\",
        r"\midrule",
    ]
    for sl in slots:
        sub = comb_s[(comb_s["slot"] == sl) & (comb_s["noise_sigma"] == 4.0)]
        ari_vals = sub.groupby("method")["clean_retention_ari"].mean().to_dict()
        gt_vals = sub.groupby("method")["gt_ari"].mean().to_dict()
        w_vals = sub.groupby("method")["w_corrupted"].mean().to_dict()

        lines.append(f"{sl} ($\\sigma{{=}}4.0$) & ARI retention & " + " & ".join(f"{ari_vals[m]:.3f}" for m in methods) + r" \\")
        lines.append(r" & GT ARI & " + " & ".join(f"{gt_vals[m]:.3f}" for m in methods) + r" \\")
        lines.append(r" & Fault weight & " + " & ".join("---" if np.isnan(w_vals[m]) else f"{w_vals[m]:.3f}" for m in methods) + r" \\")
        lines.append(r"\midrule")

    for sig, lbl in [(2.0, "45\\%"), (4.0, "60\\%")]:
        sub = comb_s[comb_s["noise_sigma"] == sig]
        ari_vals = sub.groupby("method")["clean_retention_ari"].mean().to_dict()
        mx_ari = max(ari_vals.values())
        gt_vals = sub.groupby("method")["gt_ari"].mean().to_dict()
        mx_gt = max(gt_vals.values())
        w_vals = sub.groupby("method")["w_corrupted"].mean().to_dict()

        lines.append(
            f"All views ($\\sigma{{=}}{sig:.1f}$, {lbl}) & ARI retention & "
            + " & ".join(f"\\textbf{{{ari_vals[m]:.3f}}}" if ari_vals[m] >= mx_ari - 5e-4 else f"{ari_vals[m]:.3f}" for m in methods) + r" \\"
        )
        lines.append(
            r" & GT ARI & "
            + " & ".join(f"\\textbf{{{gt_vals[m]:.3f}}}" if gt_vals[m] >= mx_gt - 5e-4 else f"{gt_vals[m]:.3f}" for m in methods) + r" \\"
        )
        lines.append(
            r" & Fault weight & "
            + " & ".join("---" if np.isnan(w_vals[m]) else (f"\\textbf{{{w_vals[m]:.3f}}}" if m in ("CL-VSSC (Smooth PI)", "CL-VSSC (Null-SNR PI)") else f"{w_vals[m]:.3f}") for m in methods) + r" \\"
        )
        if sig == 2.0:
            lines.append(r"\midrule")
        else:
            piv_gt = sub.pivot_table(index=["dataset", "slot", "seed"], columns="method", values="gt_ari")
            ref_m = "CL-VSSC (DZ-PI)"
            others_m = [m for m in methods if m != ref_m]
            pvals = [float(wilcoxon((piv_gt[ref_m] - piv_gt[m]).dropna(), alternative="greater")[1]) for m in others_m]
            qmap = dict(zip(others_m, _bh_fdr(pvals)))
            lines.append(
                r" & BH-FDR $q$ (DZ-PI GT) & "
                + " & ".join("---" if m == ref_m else _fmt_q(qmap[m]) for m in methods) + r" \\"
            )

    lines.extend([r"\bottomrule", r"\end{tabular}", r"\end{table*}"])
    (TAB_DIR / "p2_tab2_fault_stress.tex").write_text("\n".join(lines) + "\n")


def write_p2_tab3_singlecell(
    sc_bench: pd.DataFrame,
    sc_fault: pd.DataFrame,
    scale: pd.DataFrame,
    sc_bench3: pd.DataFrame,
    sc_fault3: pd.DataFrame,
    sc_scale3: pd.DataFrame,
) -> None:
    comb_b = pd.concat([sc_bench, sc_bench3], ignore_index=True)
    comb_f = pd.concat([sc_fault, sc_fault3], ignore_index=True)
    ds_order = ["BMMC-Site1", "BMMC-Site2", "BMMC-10k", "BMMC-30k"]
    methods = [
        "CL-VSSC-Anchor",
        "CL-VSSC-Anchor (Local PI)",
        "CL-VSSC-Anchor (Local+Null)",
        "CL-VSSC-Anchor (Null-SNR)",
        "CL-VSSC-Anchor (DZ-PI)",
        "CL-VSSC-Anchor (w/o FB)",
        "LMVSC",
        "Seurat-WNN",
        "Attention-MOAE",
        "Subtype-GAN",
    ]
    g = comb_b.groupby(["dataset", "method"])[["nmi", "acc"]].mean()
    sf3 = comb_f[(comb_f["corrupted_modality"] == "Protein_ADT") & (comb_f["noise_sigma"] == 3.0)].groupby("method")[["gt_ari", "gt_acc", "w_corrupted"]].mean()
    max_f_ari = float(sf3["gt_ari"].max())
    max_f_acc = float(sf3["gt_acc"].max())
    min_f_w = float(sf3["w_corrupted"].dropna().min())
    sc90 = scale[scale["n_cells"] == 90261].set_index("method")
    sc90_3 = sc_scale3[sc_scale3["n_cells"] == 90261].set_index("method")

    lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\caption{Single-Cell CITE-seq Benchmark (GSE194122 BMMC, 39--45 Cell Types), Protein ADT Fault ($\sigma=3.0$), and 90{,}261-Cell Scaling ($^\dagger$L4 GPU)}",
        r"\label{tab:p2_singlecell}",
        r"\scriptsize",
        r"\renewcommand{\arraystretch}{1.14}",
        r"\setlength{\tabcolsep}{2.0pt}",
        r"\begin{tabular}{lccccccc}",
        r"\toprule",
        r"Method & \shortstack{BMMC-Site1\\($32{,}004$, NMI/ACC)} & \shortstack{BMMC-Site2\\($25{,}161$, NMI/ACC)} & \shortstack{BMMC-10k\\(NMI/ACC)} & \shortstack{BMMC-30k\\(NMI/ACC)} & \shortstack{BMMC-10k ADT Fault\\($\sigma=3$, ARI/ACC)} & \shortstack{ADT Fault\\$w_{\mathrm{ADT}}$} & \shortstack{90{,}261 Cells\\Time (s) / MB} \\",
        r"\midrule",
    ]
    for m in methods:
        cells = [f"{g.loc[(ds, m), 'nmi']:.3f} / {g.loc[(ds, m), 'acc']:.3f}" for ds in ds_order]
        f_ari = float(sf3.loc[m, "gt_ari"])
        f_acc = float(sf3.loc[m, "gt_acc"])
        f_w = float(sf3.loc[m, "w_corrupted"])
        if np.isnan(f_w):
            w_str = "---"
        elif abs(f_w - min_f_w) < 5e-4:
            w_str = f"\\textbf{{{f_w:.3f}}}"
        else:
            w_str = f"{f_w:.3f}"
        ari_s = f"\\textbf{{{f_ari:.3f}}}" if abs(f_ari - max_f_ari) < 5e-4 else f"{f_ari:.3f}"
        acc_s = f"\\textbf{{{f_acc:.3f}}}" if abs(f_acc - max_f_acc) < 5e-4 else f"{f_acc:.3f}"
        f_str = f"{ari_s} / {acc_s}"
        if m in sc90.index:
            s_str = f"{sc90.loc[m, 'runtime_sec']:.2f} / {sc90.loc[m, 'peak_vram_mb']:,.0f}"
        elif m in sc90_3.index:
            s_str = f"{sc90_3.loc[m, 'runtime_sec']:.2f}$^\\dagger$ / {sc90_3.loc[m, 'peak_vram_mb']:,.0f}"
        else:
            s_str = "---"
        lines.append(f"{DISPLAY_P2[m]} & " + " & ".join(cells) + f" & {f_str} & {w_str} & {s_str} \\\\")

    lines.extend([r"\bottomrule", r"\end{tabular}", r"\end{table*}"])
    (TAB_DIR / "p2_tab3_singlecell.tex").write_text("\n".join(lines) + "\n")


def make_p2_fig6_stability_phase_200k(
    phase_df: pd.DataFrame,
    phase_trajs: dict,
    scale_v4: pd.DataFrame,
    heal_df: pd.DataFrame,
    heal_trajs: dict,
    v4_env: dict,
) -> None:
    """4-panel Fig. 6: (a) (K_p, kappa_I) stability phase diagram, (b) representative trajectories + dead-zone shift,
    (c) 10k->300k linear scaling, and (d) N=200k mid-stream step-fault self-healing."""
    fig, axs = plt.subplots(2, 2, figsize=(11.9, 7.6))

    # Panel (a): (K_p, kappa_I) Closed-Loop Stability Phase Diagram (BBC4view, delta_dz=0)
    ax = axs[0, 0]
    sub0 = phase_df[(phase_df["dataset"] == "BBC4view") & (phase_df["dead_zone"] == 0.0)].copy()
    kps = sorted(sub0["k_p"].unique())
    krs = sorted(sub0["kappa_i"].unique())
    regime_order = [
        "Under-Actuated / Stalled",
        "Convergent",
        "Oscillatory",
        "Collapse / Unstable",
    ]
    regime_code = {r: idx for idx, r in enumerate(regime_order)}
    regime_abbr = {
        "Under-Actuated / Stalled": "U",
        "Convergent": "C",
        "Oscillatory": "O",
        "Collapse / Unstable": "X",
    }
    regime_colors = ["#56B4E9", "#009E73", "#E69F00", "#D55E00"]
    cmap = mpl.colors.ListedColormap(regime_colors)
    norm = mpl.colors.BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap.N)

    piv_reg = sub0.pivot(index="kappa_i", columns="k_p", values="regime").loc[krs, kps]
    piv_set = sub0.pivot(index="kappa_i", columns="k_p", values="settling_iter").loc[krs, kps]
    mat = np.vectorize(regime_code.get)(piv_reg.to_numpy())
    ax.imshow(mat, cmap=cmap, norm=norm, aspect="auto", origin="lower", alpha=0.88)

    # Subtle internal cell gridlines
    n_r, n_c = mat.shape
    for x_g in np.arange(-0.5, n_c + 0.5, 1.0):
        ax.axvline(x_g, color="white", lw=0.45, alpha=0.45, zorder=2)
    for y_g in np.arange(-0.5, n_r + 0.5, 1.0):
        ax.axhline(y_g, color="white", lw=0.45, alpha=0.45, zorder=2)

    # Explicit dark stepped phase-boundary contours between distinct stability regimes
    for i in range(n_r):
        for j in range(n_c):
            if j + 1 < n_c and mat[i, j] != mat[i, j + 1]:
                ax.plot([j + 0.5, j + 0.5], [i - 0.5, i + 0.5], color="#111111", lw=1.7, solid_capstyle="projecting", zorder=4)
            if i + 1 < n_r and mat[i, j] != mat[i + 1, j]:
                ax.plot([j - 0.5, j + 0.5], [i + 0.5, i + 0.5], color="#111111", lw=1.7, solid_capstyle="projecting", zorder=4)

    ax.set_xticks(np.arange(len(kps)))
    ax.set_xticklabels([f"{k:g}" for k in kps], rotation=30, fontsize=7.4)
    ax.set_yticks(np.arange(len(krs)))
    ax.set_yticklabels([f"{k:g}" for k in krs], fontsize=7.4)
    ax.set_xlabel(r"Proportional mirror gain $K_p = \eta_w / \tau$")
    ax.set_ylabel(r"Integral-to-proportional ratio $\kappa_I = K_i / K_p$")
    ax.set_title(r"(a) Closed-Loop PI Stability Phase Diagram (BBC4view, $\delta_{\mathrm{dz}}=0$)", pad=28)

    for i, kr in enumerate(krs):
        for j, kp in enumerate(kps):
            reg = str(piv_reg.iloc[i, j])
            s_it = int(piv_set.iloc[i, j])
            lbl = f"C({s_it})" if reg == "Convergent" else regime_abbr[reg]
            is_def = abs(kp - 1.5) < 1e-6 and abs(kr - 0.35) < 1e-6
            ax.text(
                j, i, lbl, ha="center", va="center",
                fontsize=6.1 if reg == "Convergent" else 6.6,
                fontweight="bold" if is_def else "normal",
                color="white" if reg in ("Convergent", "Collapse / Unstable") else "#111111",
                zorder=5,
            )
            if is_def:
                ax.add_patch(plt.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False, edgecolor="#FFFFFF", lw=2.1, zorder=6))
                ax.add_patch(plt.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False, edgecolor="#111111", lw=1.1, ls="--", zorder=7))

    legend_patches = [
        mpl.patches.Patch(facecolor="#009E73", label="Convergent (C, settle it.)"),
        mpl.patches.Patch(facecolor="#E69F00", label="Oscillatory (O)"),
        mpl.patches.Patch(facecolor="#56B4E9", label="Under-Actuated (U)"),
        mpl.patches.Patch(facecolor="#D55E00", label="Collapse / Unstable (X)"),
    ]
    ax.legend(
        handles=legend_patches,
        loc="lower center", bbox_to_anchor=(0.5, 1.012), ncol=2,
        fontsize=6.6, frameon=True, framealpha=0.96, columnspacing=1.0, handletextpad=0.5,
    )

    # Panel (b): Representative Fault Weight Trajectories & Dead-Zone Margin Shift Inset
    ax = axs[0, 1]
    traj_specs = [
        ("Convergent_Default", r"Convergent ($K_p{=}1.5, \kappa_I{=}0.35, \delta_{\mathrm{dz}}{=}0$)", "#009E73", "-", 2.1),
        ("Stalled_DeadZone", r"Dead-Zone ($K_p{=}1.5, \kappa_I{=}0.35, \delta_{\mathrm{dz}}{=}0.25$)", "#5E4FA2", "--", 1.8),
        ("UnderActuated_LowKp", r"Under-Actuated ($K_p{=}0.25, \kappa_I{=}0$)", "#56B4E9", "-.", 1.9),
        ("HighKi_Ringing", r"Oscillatory ($K_p{=}0.5, \kappa_I{=}6.0, \Delta\mathcal{V}$ osc.)", "#E69F00", ":", 1.9),
        ("Collapse_HighKp", r"Over-Gain Collapse ($K_p{=}40, \kappa_I{=}10$)", "#D55E00", "-", 1.7),
    ]
    for key, lbl, col, ls, lw in traj_specs:
        w_hist = np.array(phase_trajs[key]["fault_weights_history"])[:, 0]
        ax.plot(np.arange(len(w_hist)), w_hist, label=lbl, color=col, ls=ls, lw=lw)

    ax.axhline(0.05, color="#444444", ls=":", lw=1.0)
    ax.text(10.0, 0.057, r"$5\%$ fault threshold", ha="left", va="bottom", fontsize=6.6, color="#333333")
    ax.set_xlim(0, 45)
    ax.set_ylim(-0.015, 0.50)
    ax.set_xlabel(r"Closed-loop iteration $t$")
    ax.set_ylabel(r"Corrupted View 1 weight $w_1(t)$")
    ax.set_title(r"(b) Gain Regimes & Dead-Zone $\delta_{\mathrm{dz}}$ Margin Shift")
    ax.grid(alpha=0.20, ls=":")
    ax.legend(loc="upper right", fontsize=5.9, frameon=True, framealpha=0.95)
    ax_b = ax

    # Panel (c): Ultra-Large-Scale Linear Complexity (10k -> 300k cells on A100-80GB)
    ax = axs[1, 0]
    sm = scale_v4[scale_v4["method"] == "CL-VSSC-Anchor (Smooth PI)"].sort_values("n_cells")
    lc = scale_v4[scale_v4["method"] == "CL-VSSC-Anchor (Local PI)"].sort_values("n_cells")
    ns_k = sm["n_cells"].to_numpy() / 1000.0
    ax.axvspan(90.261, 330.0, color="#F3F6FA", alpha=0.85, zorder=0)
    l1 = ax.loglog(ns_k, sm["runtime_sec"], "-o", color="#0072B2", lw=2.0, markersize=4.8, label="Smooth PI Time (s)")
    l2 = ax.loglog(ns_k, lc["runtime_sec"], "-s", color="#9E0142", lw=1.9, markersize=4.6, label="Local PI Time (s)")
    ax.axvline(90.261, color="#555555", ls="--", lw=1.1)
    ax.text(85.0, 11.2, "Real\n90.3k", ha="right", va="bottom", fontsize=6.6, color="#444444")
    ax.text(97.0, 11.2, "Expanded\n150k\u2013300k", ha="left", va="bottom", fontsize=6.6, color="#444444")
    ax.annotate(
        "MiniBatch k-means\n(>100k regime)",
        xy=(150.0, 27.9), xytext=(125.0, 18.2),
        arrowprops=dict(arrowstyle="->", color="#0072B2", lw=0.9),
        fontsize=6.3, color="#003B5C", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#CBD5E1", lw=0.6),
    )
    ax.set_xlabel(r"Number of cells $N$ ($\times 10^3$, log scale)")
    ax.set_ylabel("A100 wall-clock runtime (s, log)", color="#003B5C")
    ax.set_xlim(9.2, 330.0)
    ax.set_ylim(10.0, 75.0)
    ax.set_xticks([10, 25, 50, 90.261, 150, 200, 300])
    ax.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    ax.set_xticklabels(["10", "25", "50", "90.3", "150", "200", "300"], fontsize=7.4)

    ax_r = ax.twinx()
    ax_r.spines["top"].set_visible(False)
    l3 = ax_r.loglog(ns_k, sm["peak_vram_mb"] / 1024.0, "--^", color="#009E73", lw=1.8, markersize=4.6, label="Smooth PI VRAM (GB)")
    l4 = ax_r.loglog(ns_k, lc["peak_vram_mb"] / 1024.0, ":D", color="#D55E00", lw=1.8, markersize=4.4, label="Local PI VRAM (GB)")
    ax_r.set_ylabel("Peak A100 VRAM (GB, log)", color="#005A40")
    ax_r.set_ylim(0.4, 30.0)

    vram_exp = float(v4_env["v42_summary"]["scale_summary"]["CL-VSSC-Anchor (Smooth PI)"]["vram_power_alpha"])
    ax.set_title(rf"(c) Scaling $10\mathrm{{k}} \rightarrow 300\mathrm{{k}}$ ($\mathcal{{O}}(N^{{{vram_exp:.3f}}})$ VRAM)")
    ax.grid(True, which="both", alpha=0.20, ls=":")
    lines = l1 + l2 + l3 + l4
    ax.legend(lines, [l.get_label() for l in lines], loc="upper left", ncol=2, fontsize=6.2, frameon=True, framealpha=0.94)

    # Panel (d): N = 200,000 Mid-Stream Step-Fault Self-Healing (inject_iter = 10)
    ax = axs[1, 1]
    heal_specs = [
        ("CL-VSSC-Anchor (Smooth PI)", "Smooth PI", "#0072B2", "-", 2.1),
        ("CL-VSSC-Anchor (Null-SNR PI)", "Null-SNR PI", "#9E0142", "-", 2.1),
        ("CL-VSSC-Anchor (Local PI)", "Local PI", "#01665E", "--", 1.9),
        ("CL-VSSC-Anchor (DZ-PI)", r"DZ-PI ($\delta_{\mathrm{dz}}{=}0.14$)", "#009E73", "-.", 1.8),
        ("CL-VSSC-Anchor (w/o FB)", "w/o Feedback", "#4D4D4D", ":", 1.8),
    ]
    step_df = heal_df[heal_df["scenario"] == "StepFault_t10"].set_index("method")
    for m_key, lbl, col, ls, lw in heal_specs:
        w_adt = np.array(heal_trajs[f"StepFault_t10__{m_key}"]["w_adt_history"])
        ari_v = float(step_df.loc[m_key, "gt_ari"])
        w_end = float(step_df.loc[m_key, "w_adt_final"])
        h_it = int(step_df.loc[m_key, "heal_iters_90"])
        h_s = step_df.loc[m_key, "heal_wall_sec_90"]
        if h_it > 0 and m_key != "CL-VSSC-Anchor (DZ-PI)":
            full_lbl = f"{lbl}: {w_end:.3f} ({h_it} it/{float(h_s):.1f}s, ARI {ari_v:.3f})"
        elif m_key == "CL-VSSC-Anchor (DZ-PI)":
            full_lbl = f"{lbl}: stalled {w_end:.3f} (ARI {ari_v:.3f})"
        else:
            full_lbl = f"{lbl}: {w_end:.3f} (ARI {ari_v:.3f})"
        ax.plot(np.arange(len(w_adt)), w_adt, label=full_lbl, color=col, ls=ls, lw=lw)

    ax.axvline(10, color="#B22222", ls="--", lw=1.3)
    ax.axvspan(10, 17, color="#FFF3E0", alpha=0.55)
    ax.text(4.8, 0.89, "Pre-fault clean\n($t < 10$)", ha="center", va="top", fontsize=6.4, color="#555555")
    ax.text(10.4, 0.90, "ADT step fault\n($t{=}10,\\;\\sigma{=}3, 50\\%$ drop)", fontsize=6.6, color="#8C1D18", va="top")
    ax.text(13.8, 0.62, "7-iter\nself-heal\n(3.8\u20136.0 s)", ha="center", va="center", fontsize=6.5, color="#8C3B00", fontweight="bold")
    ax.set_xlim(0, 30)
    ax.set_ylim(0.18, 0.94)
    ax.set_xlabel(r"Closed-loop iteration $t$ ($N=200{,}000$ cells)")
    ax.set_ylabel(r"Corrupted ADT weight $w_{\mathrm{ADT}}(t)$")
    ax.set_title(r"(d) $N=200{,}000$ Mid-Stream Step-Fault Self-Healing")
    ax.grid(alpha=0.20, ls=":")
    ax.legend(loc="lower left", fontsize=6.2, frameon=True, framealpha=0.95)

    fig.tight_layout(h_pad=2.2, w_pad=2.2)

    # Inset AFTER tight_layout: Dead-Zone Regime Distribution across common 7x7 grid (BBC4view + MSRC-v1 = 98 pts/bar)
    kp_dz = [0.5, 1.0, 1.5, 2.5, 6.0, 15.0, 40.0]
    kr_dz = [0.0, 0.2, 0.35, 1.0, 2.5, 6.0, 10.0]
    sub_dz = phase_df[phase_df["k_p"].isin(kp_dz) & phase_df["kappa_i"].isin(kr_dz)]
    dz_vals = sorted(sub_dz["dead_zone"].unique())
    dz_counts = sub_dz.groupby(["dead_zone", "regime"]).size().unstack(fill_value=0).reindex(index=dz_vals, columns=regime_order, fill_value=0)
    ax_in = inset_axes(ax_b, width="100%", height="100%", bbox_to_anchor=(0.14, 0.54, 0.36, 0.24), bbox_transform=ax_b.transAxes, borderpad=0)
    bottom = np.zeros(len(dz_vals))
    x_dz = np.arange(len(dz_vals))
    for reg_name, reg_col in zip(regime_order, regime_colors):
        vals = dz_counts[reg_name].to_numpy()
        ax_in.bar(x_dz, vals, bottom=bottom, width=0.58, color=reg_col, edgecolor="white", linewidth=0.4)
        bottom += vals
    ax_in.set_xticks(x_dz)
    ax_in.set_xticklabels([f"{d:.2f}" for d in dz_vals], fontsize=6.2)
    ax_in.tick_params(axis="y", labelsize=6.2)
    ax_in.set_xlabel(r"Dead-zone $\delta_{\mathrm{dz}}$", fontsize=6.4, labelpad=1)
    ax_in.set_ylabel("Grid pts", fontsize=6.4, labelpad=1)
    ax_in.set_title(r"$\delta_{\mathrm{dz}}$ Margin Shift (98 pts/bar)", fontsize=6.6, pad=2)
    ax_in.set_ylim(0, 104)

    fig.savefig(FIG_DIR / "p2_fig6_stability_phase_200k.pdf", bbox_inches="tight")
    plt.close(fig)


def make_p2_sfig1_tightness(p1_df: pd.DataFrame, p23_df: pd.DataFrame) -> None:
    """Supplementary Fig. S1: Empirical verification of Propositions 1-3 (Gram exactness, PI log-ratio, ISS/DK tightness)."""
    fig, axs = plt.subplots(1, 3, figsize=(12.8, 3.95))

    # Panel (a): Prop. 1 Exact Anchor Gram Equivalence (FP64 & FP32 across n = 500..4000)
    ax = axs[0]
    ns = sorted(p1_df["n_cells"].unique())
    for prec, col, mk, ls in [("fp64", "#0072B2", "o", "-"), ("fp32", "#D55E00", "s", "--")]:
        sub = p1_df[p1_df["precision"] == prec].groupby("n_cells")[["max_eig_err", "sin_theta_fro"]].max().reindex(ns)
        ax.loglog(ns, sub["max_eig_err"], marker=mk, ls=ls, color=col, lw=1.9, markersize=5.0, label=f"{prec.upper()} Max Eig Error")
        ax.loglog(ns, sub["sin_theta_fro"], marker=mk, ls=":", color=col, lw=1.6, markersize=4.4, alpha=0.85, label=f"{prec.upper()} Max $\\|\\sin\\Theta\\|_F$")
    ax.set_xticks(ns)
    ax.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    ax.set_xticklabels([f"{int(v):,}" for v in ns], fontsize=7.6)
    ax.set_xlabel(r"Sample size $n$ ($m \in [64, 384]$)")
    ax.set_ylabel("Max numerical discrepancy vs. dense $L_{\\mathrm{bip}}$")
    ax.set_ylim(1e-16, 2e-3)
    ax.set_title("(a) Prop. 1: Exact Gram vs. Dense $L_{\\mathrm{bip}}$")
    ax.grid(True, which="both", alpha=0.22, ls=":")
    ax.legend(loc="center left", fontsize=6.4, frameon=True, framealpha=0.94)

    # Panel (b): Prop. 2 Empirical Equilibrium Log-Ratio vs. Predicted -(1+kappa_I)/tau * Delta d
    ax = axs[1]
    sub_b = p23_df[p23_df["noise_sigma"] >= 0.25]
    x_grid = np.linspace(-2.6, 0.2, 100)
    ax.plot(x_grid, x_grid, color="#222222", lw=1.2, ls="--", label="Exact Prop. 2 identity ($y=x$)", zorder=2)
    ctrl_specs = [
        ("Smooth PI", "#0072B2", "o"),
        ("Null-SNR PI", "#9E0142", "*"),
        ("P-only", "#56B4E9", "^"),
        ("DZ-PI", "#009E73", "P"),
    ]
    for cname, col, mk in ctrl_specs:
        sc = sub_b[sub_b["controller"] == cname]
        ax.scatter(
            sc["pred_log_ratio"], sc["emp_log_ratio"],
            color=col, marker=mk, s=24 if mk != "*" else 38, alpha=0.85, label=cname, zorder=4,
        )
    mae_sm = float(sub_b[(sub_b["controller"] == "Smooth PI") & (sub_b["noise_sigma"] >= 1.0)]["prop2_abs_err"].mean())
    ax.annotate(
        f"Smooth PI MAE = {mae_sm:.4f}\n($\\sigma \\geq 1.0$)",
        xy=(-1.7, -1.7), xytext=(-1.35, -2.35),
        arrowprops=dict(arrowstyle="->", color="#0072B2", lw=0.9),
        fontsize=6.5, color="#003B5C", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="#F5F9FC", edgecolor="#B5D3E7", lw=0.6),
    )
    ax.annotate(
        "DZ-PI stall\n($\\Delta e \\leq 0.14$)",
        xy=(0.0, 0.0), xytext=(-0.82, -0.18),
        arrowprops=dict(arrowstyle="->", color="#009E73", lw=0.9),
        fontsize=6.4, color="#005A40", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="#EEF8F3", edgecolor="#80CBB2", lw=0.6),
    )
    ax.set_xlim(-2.65, 0.25)
    ax.set_ylim(-2.65, 0.25)
    ax.set_xlabel(r"Prop. 2 prediction $-\frac{1+\kappa_I}{\tau}(d_b^* - d_g^*)$")
    ax.set_ylabel(r"Empirical $\log(w_b(T) / w_g(T))$")
    ax.set_title("(b) Prop. 2: Exponential Attenuation & Dead-Zone Stall")
    ax.grid(alpha=0.22, ls=":")
    ax.legend(loc="upper left", fontsize=6.4, frameon=True, framealpha=0.94)

    # Panel (c): Prop. 3 Weyl-Davis-Kahan Bound Tightness across fault severities sigma in [0.25, 4]
    ax = axs[2]
    sigs = [s for s in sorted(p23_df["noise_sigma"].unique()) if s > 0.0]
    plot_specs = [
        ("Smooth PI", "sin_theta_fro", "Smooth PI: emp. $\\|\\sin\\Theta\\|_F$", "#0072B2", "-", "o"),
        ("Smooth PI", "b_dk_proj", "Smooth PI: $B_{\\mathrm{DK,proj}}$", "#0072B2", "--", "s"),
        ("Smooth PI", "b_dk_op", "Smooth PI: $B_{\\mathrm{DK},2}$", "#01665E", ":", "^"),
        ("w/o Feedback", "sin_theta_fro", "w/o FB: emp. $\\|\\sin\\Theta\\|_F$", "#4D4D4D", "-", "x"),
        ("w/o Feedback", "b_dk_proj", "w/o FB: $B_{\\mathrm{DK,proj}}$", "#D55E00", "-.", "D"),
    ]
    for ctrl, metric_col, lbl, col, ls, mk in plot_specs:
        grp = p23_df[p23_df["controller"] == ctrl].groupby("noise_sigma")[metric_col]
        means = grp.mean().reindex(sigs)
        se = (grp.std() / np.sqrt(grp.count())).reindex(sigs).fillna(0.0)
        ax.errorbar(sigs, means.to_numpy(), yerr=se.to_numpy(), label=lbl, color=col, ls=ls, marker=mk, lw=1.8, markersize=4.4, capsize=2.0)
    ax.set_yscale("log")
    ax.set_ylim(6e-3, 2.2)
    ax.set_xticks(sigs)
    ax.set_xticklabels(["0.25", "0.5", "1.0", "2.0", "3.0", "4.0"], fontsize=7.6)
    ax.set_xlabel(r"Corruption severity $\sigma$ ($\sigma{=}0$: $0.000$; up to $60\%$ drop)")
    ax.set_ylabel(r"Subspace rotation & DK upper bound (log)")
    ax.set_title("(c) Prop. 3: ISS & Davis\u2013Kahan Tightness (5 Seeds)")
    ax.grid(True, which="both", alpha=0.22, ls=":")
    ax.legend(loc="lower right", fontsize=6.1, frameon=True, framealpha=0.95)

    fig.tight_layout(w_pad=2.0)
    fig.savefig(FIG_DIR / "p2_sfig1_iss_dk_tightness.pdf", bbox_inches="tight")
    plt.close(fig)


def write_p2_stab5_tightness_sc_stats(p1_df: pd.DataFrame, p23_df: pd.DataFrame, sc_stats: pd.DataFrame) -> None:
    """Generate Supplementary Table S-V: Prop. 1-3 bound tightness ledger + multi-scale CITE-seq Wilcoxon stats."""
    s_sel = p23_df[p23_df["noise_sigma"].isin([0.5, 2.0, 4.0])].groupby(["noise_sigma", "controller"])[
        ["w_corr", "dL_2", "sin_theta_fro", "b_dk_proj", "b_dk_op", "b_prop3_cf"]
    ].mean()
    n_tot = len(p23_df)
    n_dk2 = int(p23_df["non_vacuous_dk2"].sum())
    n_cf = int(p23_df["non_vacuous_prop3_cf"].sum())

    lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\caption{Empirical Tightness of Propositions~1--3 ($n=240$, $c=4$, 5 Seeds; $^\ddagger$Vacuous $\ge \sqrt{c}{=}2.0$) and Multi-Scale CITE-seq Paired Wilcoxon Tests}",
        r"\label{tab:p2_stab5}",
        r"\scriptsize",
        r"\renewcommand{\arraystretch}{1.13}",
        r"\setlength{\tabcolsep}{3.0pt}",
        r"\begin{tabular}{llcccccc}",
        r"\toprule",
        rf"\multicolumn{{8}}{{c}}{{\textbf{{Part A: Prop.~3 Spectral ISS \& Davis--Kahan ($\Delta\lambda_c^* = 0.707$; {n_dk2}/{n_tot} Empirical $B_{{\mathrm{{DK}},2}}<2.0$; {n_cf}/{n_tot} Closed-Form Eq.~(7) $<2.0$)}}}} \\",
        r"\midrule",
        r"Fault Level & Controller & $w_{\mathrm{corr}}$ & $\Delta_2 {=} \|L{-}L^*\|_2$ & $\|\sin\Theta\|_F$ & $B_{\mathrm{DK,proj}}$ & $B_{\mathrm{DK},2}$ & Eq.~(7) $B_{\mathrm{Prop3,CF}}$ \\",
        r"\midrule",
    ]
    for sig, sig_lbl in [(0.5, r"$\sigma{=}0.5$ (7.5\% drop)"), (2.0, r"$\sigma{=}2.0$ (30\% drop)"), (4.0, r"$\sigma{=}4.0$ (60\% drop)")]:
        for c_idx, cname in enumerate(["Smooth PI", "Null-SNR PI", "DZ-PI", "w/o Feedback"]):
            row = s_sel.loc[(sig, cname)]
            prefix = sig_lbl if c_idx == 0 else ""
            cf_val = float(row["b_prop3_cf"])
            cf_str = f"{cf_val:.4f}$^\\ddagger$" if cf_val >= 2.0 else f"{cf_val:.4f}"
            lines.append(
                f"{prefix} & {cname} & {row['w_corr']:.4f} & {row['dL_2']:.4f} & "
                f"{row['sin_theta_fro']:.4f} & {row['b_dk_proj']:.4f} & {row['b_dk_op']:.4f} & {cf_str} \\\\"
            )
        lines.append(r"\midrule")

    lines.extend([
        r"\multicolumn{8}{c}{\textbf{Part B: Multi-Scale \& Standalone 200k (10-Seed L4) CITE-seq Paired One-Sided Wilcoxon Tests}} \\",
        r"\midrule",
        r"Slice & Metric & Reference & Comparator & $W/N$ & Ref / Comp & $\Delta$ Mean & Wilcoxon $p$ / $q$ \\",
        r"\midrule",
    ])

    selected_rows = [
        ("Bidirectional_10k_Weight_Suppression", "w_corrupted_reduction", "CL-VSSC-Anchor", "Attention-MOAE", "10k Bidir.", r"$w_{\mathrm{corr}}$ drop"),
        ("Bidirectional_10k_Weight_Suppression", "w_corrupted_reduction", "CL-VSSC-Anchor", "Seurat-WNN", "10k Bidir.", r"$w_{\mathrm{corr}}$ drop"),
        ("Bidirectional_10k_Weight_Suppression", "w_corrupted_reduction", "CL-VSSC-Anchor (Null-SNR)", "Attention-MOAE", "10k Bidir.", r"$w_{\mathrm{corr}}$ drop"),
        ("WorstCase_10k_Modality_ARI", "min_modality_ari", "CL-VSSC-Anchor", "Attention-MOAE", "10k Worst", r"$\min_v \mathrm{ARI}_v$"),
        ("WorstCase_10k_Modality_ARI", "min_modality_ari", "CL-VSSC-Anchor", "DZ-PI", "10k Worst", r"$\min_v \mathrm{ARI}_v$"),
        ("Pooled_10k_200k_ADT_Recovery", "gt_ari_gain", "Null-SNR PI", "w/o FB", "10k+200k", r"ARI retention"),
        ("Standalone_200k_L4_10Seed", "gt_ari_gain", "Smooth PI", "DZ-PI", "200k L4", r"ARI gain"),
        ("Standalone_200k_L4_10Seed", "w_adt_reduction", "Null-SNR PI", "w/o FB", "200k L4", r"$w_{\mathrm{ADT}}$ drop"),
        ("Standalone_200k_L4_10Seed", "sin_theta_F45_reduction", "Local PI", "DZ-PI", "200k L4", r"$\|\sin\Theta_{45}\|_F$ drop"),
    ]
    for suite, met, ref, comp, slbl, mlbl in selected_rows:
        comp_full = "CL-VSSC-Anchor (DZ-PI)" if (suite == "WorstCase_10k_Modality_ARI" and comp == "DZ-PI") else comp
        r = sc_stats[(sc_stats["suite"] == suite) & (sc_stats["metric"] == met) & (sc_stats["reference"] == ref) & (sc_stats["comparator"] == comp_full)].iloc[0]
        ref_short = DISPLAY_P2.get(ref, ref)
        comp_short = DISPLAY_P2.get(comp_full, comp_full)
        p_s = _fmt_q(float(r['wilcoxon_p']))
        q_s = _fmt_q(float(r['bh_fdr_q']))
        pq_cell = p_s if p_s == q_s else f"{p_s} / {q_s}"
        lines.append(
            f"{slbl} & {mlbl} & {ref_short} & {comp_short} & {int(r['wins'])}/{int(r['n_pairs'])} & "
            f"{r['ref_mean']:.3f} / {r['comp_mean']:.3f} & ${r['mean_diff']:+.3f}$ & {pq_cell} \\\\"
        )

    lines.extend([r"\bottomrule", r"\end{tabular}", r"\end{table*}"])
    (TAB_DIR / "p2_stab5_tightness_sc_stats.tex").write_text("\n".join(lines) + "\n")


def write_p2_supplementary_tables(
    summary: pd.DataFrame,
    bench: pd.DataFrame,
    stress: pd.DataFrame,
    bm3: pd.DataFrame,
    stress3: pd.DataFrame,
    sc_bench: pd.DataFrame,
    sc_fault: pd.DataFrame,
    sc_bench3: pd.DataFrame,
    sc_fault3: pd.DataFrame,
) -> None:
    """Generate Supplementary Tables S-I to S-IV programmatically from results_v2/v3."""
    mcgc_w4 = float(stress[(stress["method"] == "MCGC") & (stress["noise_sigma"] == 4.0)]["w_corrupted"].mean())
    # Table S-I: Notation, Default Parameters, and Asymptotic Complexity Comparison
    t1_lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\caption{Methodological Mechanism, Asymptotic Complexity, and Control Parameters (Unified Self-Contained PyTorch Baselines)}",
        r"\label{tab:p2_stab1}",
        r"\scriptsize",
        r"\renewcommand{\arraystretch}{1.14}",
        r"\setlength{\tabcolsep}{2.4pt}",
        r"\begin{tabular}{lllll}",
        r"\toprule",
        r"Method & Weighting / Fusion Mechanism & Time Complexity & Memory & Control Guarantees / Role \\",
        r"\midrule",
        r"SNF \cite{wang2014snf} & Open-loop cross-diffusion & $\mathcal{O}(T_{\mathrm{diff}} n^3)$ & $\mathcal{O}(V n^2)$ & Fixed diffusion; no partition feedback \\",
        r"NEMO \cite{rappoport2019nemo} & Open-loop partial averaging & $\mathcal{O}(n^3)$ & $\mathcal{O}(V n^2)$ & No adaptive modal rejection \\",
        f"MCGC \\cite{{zhan2019mcgc}} & Inverse graph discrepancy & $\\mathcal{{O}}(T n^3)$ & $\\mathcal{{O}}(V n^2)$ & Heuristic weights ($w_{{\\mathrm{{corr}}}}{{=}}{mcgc_w4:.3f}$ at $\\sigma{{=}}4$) \\\\",
        r"Subtype-GAN \cite{yang2021subtypegan} & Deep WGAN + GMM latent & $\mathcal{O}(E n d_{\mathrm{tot}} h)$ & $\mathcal{O}(B d_{\mathrm{tot}})$ & Amortized encoder; $-60.8\%$ ADT-fault drop \\",
        r"Attention-MOAE \cite{moon2022moma} & Static attention autoencoder & $\mathcal{O}(E n d_{\mathrm{tot}} h)$ & $\mathcal{O}(B d_{\mathrm{tot}})$ & Equal-norm soft attention ($w_{\mathrm{ADT}}{=}0.198$) \\",
        r"Seurat-WNN \cite{hao2021seuratv4} & Local $k$-NN ratio weights & $\mathcal{O}(V n^2 \log n)$ & $\mathcal{O}(V n k)$ & No integral memory or dual pruning \\",
        r"LMVSC \cite{kang2020lmvsc} & Static anchor subspace fusion & $\mathcal{O}(n m^2 + m^3)$ & $\mathcal{O}(V n m)$ & Linear-time open loop; uniform fusion \\",
        r"\midrule",
        r"CL-VSSC (Dense) & Stiefel + PI + dual $\mu(t)$ & $\mathcal{O}(T(n^3 + \sum_v n d_v r))$ & $\mathcal{O}(V n^2)$ & Local ISS / DK ($T{=}45$, $t_{\mathrm{warm}}{=}15$) \\",
        r"CL-VSSC-Anchor & Gram + Local/Null PI + $\mu(t)$ & $\mathcal{O}(T(nm^2 + \sum_v n d_v r))$ & $\mathcal{O}(Vnm + \sum_v nd_v)$ & Exact Prop.~1 ($\mathcal{O}(N^{0.996})$ VRAM) \\",
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table*}",
    ]
    (TAB_DIR / "p2_stab1_notation_complexity.tex").write_text("\n".join(t1_lines) + "\n")

    # Table S-II: 8-Dataset Multi-View Metadata + Per-Dataset Clean ARI
    comb_b = pd.concat([bench, bm3], ignore_index=True)
    piv_ari = comb_b.pivot_table(index="dataset", columns="method", values="ari")
    piv_nmi = comb_b.pivot_table(index="dataset", columns="method", values="nmi")
    piv_acc = comb_b.pivot_table(index="dataset", columns="method", values="acc")
    m_cols = [
        ("CL-VSSC (Smooth PI)", r"\shortstack{Smooth\\PI}"),
        ("CL-VSSC (Null-SNR PI)", r"\shortstack{Null-\\SNR}"),
        ("CL-VSSC (DZ-PI)", r"\shortstack{DZ-\\PI}"),
        ("CL-VSSC (P-only)", r"\shortstack{P-\\only}"),
        ("CL-VSSC (w/o Feedback)", r"\shortstack{w/o\\FB}"),
        ("CL-VSSC (w/o SpecCtrl)", r"\shortstack{w/o\\Spec}"),
        ("SNF", "SNF"),
        ("NEMO", "NEMO"),
        ("MCGC", "MCGC"),
        ("Seurat-WNN", r"\shortstack{Seurat\\WNN}"),
        ("Attention-MOAE", r"\shortstack{Att.\\MOAE}"),
        ("Subtype-GAN", r"\shortstack{Sub.\\GAN}"),
    ]
    t2_lines = [
        r"\begin{table*}[t]",
        r"\centering",
        f"\\caption{{Per-Dataset Clean Benchmark Metadata ($8$ Public Multi-View Datasets, $N={int(summary['n_samples'].sum()):,}$) and 3-Seed Mean Clean ARI}}",
        r"\label{tab:p2_stab2}",
        r"\scriptsize",
        r"\renewcommand{\arraystretch}{1.12}",
        r"\setlength{\tabcolsep}{1.9pt}",
        r"\begin{tabular}{llcc" + "c" * len(m_cols) + "}",
        r"\toprule",
        r"Dataset & Domain & $n / c / V$ & \shortstack{Dim\\Ratio} & " + " & ".join(lbl for _, lbl in m_cols) + r" \\",
        r"\midrule",
    ]
    for _, row_s in summary.iterrows():
        ds_name = str(row_s["dataset"])
        dom = str(row_s["domain"])
        ncv_str = f"{int(row_s['n_samples']):,} / {int(row_s['n_classes'])} / {int(row_s['n_views'])}"
        dr_str = f"{float(row_s['dim_ratio']):.1f}$\\times$"
        vals = [float(piv_ari.loc[ds_name, mk]) for mk, _ in m_cols]
        mx = max(vals)
        cells = [
            f"\\textbf{{{v:.3f}}}" if abs(v - mx) < 5e-4 else f"{v:.3f}"
            for v in vals
        ]
        t2_lines.append(f"{ds_name} & {dom} & {ncv_str} & {dr_str} & " + " & ".join(cells) + r" \\")
    t2_lines.append(r"\midrule")
    mean_ari_vals = [float(piv_ari[mk].mean()) for mk, _ in m_cols]
    mean_nmi_vals = [float(piv_nmi[mk].mean()) for mk, _ in m_cols]
    mean_acc_vals = [float(piv_acc[mk].mean()) for mk, _ in m_cols]
    mx_ari_m = max(mean_ari_vals)
    mx_nmi_m = max(mean_nmi_vals)
    mx_acc_m = max(mean_acc_vals)
    t2_lines.append(f"Mean ARI & --- & {int(summary['n_samples'].sum()):,} tot. & --- & " + " & ".join(f"\\textbf{{{v:.3f}}}" if abs(v - mx_ari_m) < 5e-4 else f"{v:.3f}" for v in mean_ari_vals) + r" \\")
    t2_lines.append(r"Mean NMI & --- & --- & --- & " + " & ".join(f"\\textbf{{{v:.3f}}}" if abs(v - mx_nmi_m) < 5e-4 else f"{v:.3f}" for v in mean_nmi_vals) + r" \\")
    t2_lines.append(r"Mean ACC & --- & --- & --- & " + " & ".join(f"\\textbf{{{v:.3f}}}" if abs(v - mx_acc_m) < 5e-4 else f"{v:.3f}" for v in mean_acc_vals) + r" \\")
    t2_lines.extend([r"\bottomrule", r"\end{tabular}", r"\end{table*}"])
    (TAB_DIR / "p2_stab2_multiview_datasets.tex").write_text("\n".join(t2_lines) + "\n")

    # Table S-III: Paired Wilcoxon & BH-FDR Ledger across 1,560-run stress
    comb_s = pd.concat([stress, stress3], ignore_index=True)
    all_methods = [
        ("CL-VSSC (Smooth PI)", "CL-VSSC (Smooth PI)"),
        ("CL-VSSC (Null-SNR PI)", "CL-VSSC (Null-SNR PI)"),
        ("CL-VSSC (DZ-PI)", "CL-VSSC (DZ-PI)"),
        ("CL-VSSC (w/o Feedback)", "CL-VSSC (w/o FB)"),
        ("SNF", "SNF"),
        ("NEMO", "NEMO"),
        ("MCGC", "MCGC"),
        ("Seurat-WNN", "Seurat-WNN"),
        ("Attention-MOAE", "Attention-MOAE"),
        ("Subtype-GAN", "Subtype-GAN"),
    ]

    def _paired_bh(sigs: list, ref_col: str, val_col: str) -> dict:
        sub = comb_s[comb_s["noise_sigma"].isin(sigs)]
        piv = sub.pivot_table(index=["dataset", "slot", "noise_sigma", "seed"], columns="method", values=val_col)
        others = [mk for mk, _ in all_methods if mk != ref_col]
        pvals, tmp = [], []
        for mk in others:
            diff = (piv[ref_col] - piv[mk]).dropna()
            _, pv = wilcoxon(diff, alternative="greater")
            pvals.append(float(pv))
            tmp.append((mk, float(diff.mean()), int((diff > 1e-9).sum()), len(diff), float(pv)))
        qvals = _bh_fdr(pvals)
        return {mk: (dm, wins, tot, pv, qv) for (mk, dm, wins, tot, pv), qv in zip(tmp, qvals)}

    ns_s4 = _paired_bh([4.0], "CL-VSSC (Null-SNR PI)", "clean_retention_ari")
    ns_s24 = _paired_bh([2.0, 4.0], "CL-VSSC (Null-SNR PI)", "clean_retention_ari")
    ns_sall = _paired_bh([0.5, 1.0, 2.0, 4.0], "CL-VSSC (Null-SNR PI)", "clean_retention_ari")
    dz_s4 = _paired_bh([4.0], "CL-VSSC (DZ-PI)", "gt_ari")
    dz_sall = _paired_bh([0.5, 1.0, 2.0, 4.0], "CL-VSSC (DZ-PI)", "gt_ari")

    t3_lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\caption{Complete Paired One-Sided Wilcoxon Signed-Rank $p$ and BH-FDR $q$ Ledger Across 1,560 Cross-View Stress Runs (Null-SNR PI Retention ARI and DZ-PI External GT ARI)}",
        r"\label{tab:p2_stab3}",
        r"\scriptsize",
        r"\renewcommand{\arraystretch}{1.14}",
        r"\setlength{\tabcolsep}{2.1pt}",
        r"\begin{tabular}{lccccc}",
        r"\toprule",
        r"Competitor & \shortstack{Null-SNR Ret.\ $\sigma{=}4$\\($n{=}36$, $\Delta$ARI / W--T)} & \shortstack{Null-SNR Ret.\ $\sigma{\in}\{2,4\}$\\($n{=}72$, $\Delta$ARI / BH $q$)} & \shortstack{Null-SNR Ret.\ All $\sigma{>}0$\\($n{=}144$, $\Delta$ARI / BH $q$)} & \shortstack{DZ-PI GT $\sigma{=}4$\\($n{=}36$, $\Delta$GT / BH $q$)} & \shortstack{DZ-PI GT All $\sigma{>}0$\\($n{=}144$, $\Delta$GT / BH $q$)} \\",
        r"\midrule",
    ]
    for mk, lbl in all_methods:
        c1 = "---" if mk == "CL-VSSC (Null-SNR PI)" else f"${ns_s4[mk][0]:+.3f}$ ({ns_s4[mk][1]}/{ns_s4[mk][2]})"
        c2 = "---" if mk == "CL-VSSC (Null-SNR PI)" else f"${ns_s24[mk][0]:+.3f}$ / {_fmt_q(ns_s24[mk][4])}"
        c3 = "---" if mk == "CL-VSSC (Null-SNR PI)" else f"${ns_sall[mk][0]:+.3f}$ / {_fmt_q(ns_sall[mk][4])}"
        c4 = "---" if mk == "CL-VSSC (DZ-PI)" else f"${dz_s4[mk][0]:+.3f}$ / {_fmt_q(dz_s4[mk][4])}"
        c5 = "---" if mk == "CL-VSSC (DZ-PI)" else f"${dz_sall[mk][0]:+.3f}$ / {_fmt_q(dz_sall[mk][4])}"
        t3_lines.append(f"{lbl} & {c1} & {c2} & {c3} & {c4} & {c5} \\\\")
    t3_lines.extend([r"\bottomrule", r"\end{tabular}", r"\end{table*}"])
    (TAB_DIR / "p2_stab3_wilcoxon_ledger.tex").write_text("\n".join(t3_lines) + "\n")

    # Table S-IV: Multi-site CITE-seq Clean ARI (mean+-SD) & Bidirectional scRNA/ADT Faults
    comb_scb = pd.concat([sc_bench, sc_bench3], ignore_index=True)
    comb_scf = pd.concat([sc_fault, sc_fault3], ignore_index=True)
    sc_methods = [
        "CL-VSSC-Anchor",
        "CL-VSSC-Anchor (Local PI)",
        "CL-VSSC-Anchor (Local+Null)",
        "CL-VSSC-Anchor (Null-SNR)",
        "CL-VSSC-Anchor (DZ-PI)",
        "CL-VSSC-Anchor (w/o FB)",
        "LMVSC",
        "Seurat-WNN",
        "Attention-MOAE",
        "Subtype-GAN",
    ]
    ds_ord = ["BMMC-Site1", "BMMC-Site2", "BMMC-10k", "BMMC-30k"]
    g_sc = comb_scb.groupby(["dataset", "method"])["ari"].agg(["mean", "std"])
    g_flt = comb_scf.groupby(["corrupted_modality", "noise_sigma", "method"])[["gt_ari", "w_corrupted"]].mean()
    t4_lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\caption{CITE-seq Multi-Site Clean ARI ($\mathrm{Mean} \pm \mathrm{SD}$, 3 Seeds) and Bidirectional \texttt{BMMC-10k} scRNA vs.\ Protein-ADT Fault Isolation ($\mathrm{ARI} / w_{\mathrm{corr}}$)}",
        r"\label{tab:p2_stab4}",
        r"\scriptsize",
        r"\renewcommand{\arraystretch}{1.13}",
        r"\setlength{\tabcolsep}{2.0pt}",
        r"\begin{tabular}{lcccccccc}",
        r"\toprule",
        r"Method & Site1 ARI & Site2 ARI & 10k ARI & 30k ARI & \shortstack{scRNA $\sigma{=}1.5$\\ARI / $w_{\mathrm{RNA}}$} & \shortstack{scRNA $\sigma{=}3.0$\\ARI / $w_{\mathrm{RNA}}$} & \shortstack{ADT $\sigma{=}1.5$\\ARI / $w_{\mathrm{ADT}}$} & \shortstack{ADT $\sigma{=}3.0$\\ARI / $w_{\mathrm{ADT}}$} \\",
        r"\midrule",
    ]
    for m in sc_methods:
        c_cells = [f"{g_sc.loc[(ds, m), 'mean']:.3f}$\\pm${g_sc.loc[(ds, m), 'std']:.3f}" for ds in ds_ord]
        f_cells = []
        for mod, sig in [("scRNA", 1.5), ("scRNA", 3.0), ("Protein_ADT", 1.5), ("Protein_ADT", 3.0)]:
            ari_v = float(g_flt.loc[(mod, sig, m), "gt_ari"])
            w_v = float(g_flt.loc[(mod, sig, m), "w_corrupted"])
            w_s = "---" if np.isnan(w_v) else f"{w_v:.3f}"
            f_cells.append(f"{ari_v:.3f} / {w_s}")
        t4_lines.append(f"{DISPLAY_P2[m]} & " + " & ".join(c_cells) + " & " + " & ".join(f_cells) + r" \\")
    t4_lines.extend([r"\bottomrule", r"\end{tabular}", r"\end{table*}"])
    (TAB_DIR / "p2_stab4_cite_bidirectional.tex").write_text("\n".join(t4_lines) + "\n")


def make_graphical_abstract(
    stress: pd.DataFrame,
    stress3: pd.DataFrame,
    heal_df: pd.DataFrame,
    heal_trajs: dict,
    v4_env: dict,
) -> None:
    """Create 300-DPI IEEE / Elsevier Graphical Abstract (PDF + PNG) summarizing closed-loop architecture and empirical proof."""
    SUB_DIR.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(12.6, 4.75), dpi=300)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.0], height_ratios=[1.0, 1.0], wspace=0.22, hspace=0.40)

    # Left column: full-height closed-loop control schematic
    ax_diag = fig.add_subplot(gs[:, 0])
    ax_diag.set_xlim(0, 100)
    ax_diag.set_ylim(0, 56)
    ax_diag.axis("off")
    ax_diag.set_title("Closed-Loop Multi-Modal Spectral Control (CL-VSSC / CL-VSSC-Anchor)", fontsize=9.8, fontweight="bold", pad=6)

    draw_box(ax_diag, 2, 33, 27, 17, "Stiefel Plant", "Orthogonal $Z,\\, U^{(v)}$\nOperator-norm $\\sigma_{\\max}^2$\nDense $A^{(v)}$ / Anchor $\\tilde{B}^{(v)}$", fc="#EDF5FB", ec="#0072B2")
    draw_box(ax_diag, 37, 33, 30, 17, "Dual Eigengap Actuator", "Anchor Gram $\\mathcal{O}(nm^2)$\nKy Fan pruning $\\mu(t)$\nOpens gap $\\Delta\\lambda_c$ (ISS)", fc="#EEF8F3", ec="#009E73", title_color="#005A40")
    draw_box(ax_diag, 74, 34, 24, 15, "Controlled Subtypes", "Eigenvectors $F(T)$\nDavis\u2013Kahan bound\n90k\u2013300k linear VRAM", fc="#F4F6F8", ec="#444444", title_color="#222222")
    draw_box(ax_diag, 52, 5, 44, 17, "Cut & Null-SNR Fault Sensor", "Intrinsic/consensus cuts + DOF residual $e_v(t)$\nNull-SNR column shuffle + double-centered $\\tilde{\\delta}^{\\mathrm{loc}}$", fc="#FFF6ED", ec="#D55E00", title_color="#8C3B00")
    draw_box(ax_diag, 3, 5, 42, 17, "Anti-Windup PI Simplex Controller", "Leaky integrator $I_v$ (BIBO) + $\\delta_{\\mathrm{dz}}{=}0$\nExponential fault rejection $e^{-(1+\\kappa_I)\\Delta e/\\tau}$", fc="#FDF3F8", ec="#CC79A7", title_color="#782857")

    draw_arrow(ax_diag, 29.3, 41.5, 36.7, 41.5, color="#0072B2")
    draw_arrow(ax_diag, 67.3, 41.5, 73.7, 41.5, color="#009E73")
    draw_arrow(ax_diag, 64.0, 32.7, 64.0, 22.4, label=r"$F(t), \tilde{r}_v$", lx=71.0, ly=27.6, color="#D55E00")
    draw_arrow(ax_diag, 51.7, 13.5, 45.3, 13.5, label=r"$e_v$", ly=16.0, color="#8C3B00")
    draw_arrow(ax_diag, 15.5, 22.3, 15.5, 32.7, label=r"$w(t)$", lx=10.5, ly=27.6, color="#CC79A7")
    draw_arrow(ax_diag, 34.0, 22.3, 44.0, 32.7, label=r"$w, W_{\mathrm{loc}}$", lx=45.0, ly=26.5, color="#CC79A7")

    # Top-right: 1,560-run multi-view sigma=4.0 fault weight suppression
    ax_bar = fig.add_subplot(gs[0, 1])
    comb_s = pd.concat([stress, stress3], ignore_index=True)
    s4 = comb_s[comb_s["noise_sigma"] == 4.0].groupby("method")["w_corrupted"].mean()
    bars = [
        ("Att.-MOAE", float(s4["Attention-MOAE"]), "#9467BD"),
        ("Seurat-WNN", float(s4["Seurat-WNN"]), "#8C564B"),
        ("MCGC", float(s4["MCGC"]), "#E69F00"),
        ("DZ-PI", float(s4["CL-VSSC (DZ-PI)"]), "#009E73"),
        ("Smooth PI", float(s4["CL-VSSC (Smooth PI)"]), "#0072B2"),
        ("Null-SNR PI", float(s4["CL-VSSC (Null-SNR PI)"]), "#9E0142"),
    ]
    y_pos = np.arange(len(bars))
    ax_bar.barh(y_pos, [b[1] for b in bars], color=[b[2] for b in bars], height=0.62)
    ax_bar.set_yticks(y_pos)
    ax_bar.set_yticklabels([b[0] for b in bars], fontsize=7.2)
    ax_bar.invert_yaxis()
    ax_bar.set_xlim(0, 0.34)
    ax_bar.set_xlabel(r"Corrupted view weight $w_{\mathrm{corr}}$ at $\sigma=4.0$ ($60\%$ drop)", fontsize=7.6)
    ax_bar.set_title(r"1,560-Run Multi-View Rejection ($q=1.46\times 10^{-11}$)", fontsize=8.8, fontweight="bold")
    for idx, (_, val, _) in enumerate(bars):
        ax_bar.text(val + 0.006, idx, f"{val:.3f}", va="center", fontsize=7.0, fontweight="bold" if idx >= 4 else "normal")
    ax_bar.grid(axis="x", alpha=0.2, ls=":")

    # Bottom-right: N=200,000 mid-stream step-fault self-healing
    ax_heal = fig.add_subplot(gs[1, 1])
    for m_key, lbl, col, ls in [
        ("CL-VSSC-Anchor (Smooth PI)", "Smooth PI (7 it / 3.82s)", "#0072B2", "-"),
        ("CL-VSSC-Anchor (Null-SNR PI)", "Null-SNR (7 it / 5.20s)", "#9E0142", "-"),
        ("CL-VSSC-Anchor (Local PI)", "Local PI (7 it / 6.03s)", "#01665E", "--"),
        ("CL-VSSC-Anchor (DZ-PI)", "DZ-PI (stalled 0.500)", "#009E73", "-."),
    ]:
        w_hist = np.array(heal_trajs[f"StepFault_t10__{m_key}"]["w_adt_history"])
        ax_heal.plot(np.arange(len(w_hist)), w_hist, label=lbl, color=col, ls=ls, lw=1.8)
    ax_heal.axvline(10, color="#B22222", ls="--", lw=1.1)
    ax_heal.set_xlim(0, 30)
    ax_heal.set_ylim(0.20, 0.92)
    ax_heal.set_xlabel(r"Closed-loop iteration $t$ ($N=200{,}000$ cells)", fontsize=7.6)
    ax_heal.set_ylabel(r"Corrupted $w_{\mathrm{ADT}}(t)$", fontsize=7.6)
    vram_a = float(v4_env["v42_summary"]["scale_summary"]["CL-VSSC-Anchor (Smooth PI)"]["vram_power_alpha"])
    ax_heal.set_title(rf"200k Step-Fault Self-Healing ($\mathcal{{O}}(N^{{{vram_a:.3f}}})$ VRAM)", fontsize=8.8, fontweight="bold")
    ax_heal.legend(loc="lower left", fontsize=6.2, frameon=True, framealpha=0.94)
    ax_heal.grid(alpha=0.2, ls=":")

    fig.savefig(SUB_DIR / "Graphical_Abstract.pdf", bbox_inches="tight")
    fig.savefig(SUB_DIR / "Graphical_Abstract.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    TAB_DIR.mkdir(parents=True, exist_ok=True)
    SUB_DIR.mkdir(parents=True, exist_ok=True)
    summary = pd.read_csv(RES2_DIR / "dataset_summary_v2.csv")
    bench = pd.read_csv(RES2_DIR / "multiview_benchmark_v2.csv")
    ksens = pd.read_csv(RES2_DIR / "k_sensitivity_v2.csv")
    stress = pd.read_csv(RES2_DIR / "fault_tolerance_v2.csv")
    traj = json.loads((RES2_DIR / "diagnostics_trajectories_v2.json").read_text())
    sc_bench = pd.read_csv(RES2_DIR / "singlecell_benchmark_v2.csv")
    sc_fault = pd.read_csv(RES2_DIR / "sc_fault_v2.csv")
    scale = pd.read_csv(RES2_DIR / "scalability_v2.csv")

    bm3 = pd.read_csv(RES3_DIR / "multiview_null_snr_v3.csv")
    ksens3 = pd.read_csv(RES3_DIR / "k_sens_null_snr_v3.csv")
    stress3 = pd.read_csv(RES3_DIR / "fault_null_snr_v3.csv")
    traj3 = json.loads((RES3_DIR / "traj_null_snr_v3.json").read_text())
    sc_bench3 = pd.read_csv(RES3_DIR / "sc_local_pi_v3.csv")
    sc_fault3 = pd.read_csv(RES3_DIR / "sc_fault_local_pi_v3.csv")
    sc_scale3 = pd.read_csv(RES3_DIR / "sc_scale_local_pi_v3.csv")
    sens_pi = pd.read_csv(RES3_DIR / "sensitivity_pi_grid_v3.csv")
    sens_mu = pd.read_csv(RES3_DIR / "sensitivity_mu_v3.csv")
    sens_anc = pd.read_csv(RES3_DIR / "sensitivity_anchors_v3.csv")

    phase_df = pd.read_csv(RES4_DIR / "pi_stability_phase_v4.csv")
    phase_trajs = json.loads((RES4_DIR / "pi_phase_trajectories_v4.json").read_text())
    scale_v4 = pd.read_csv(RES4_DIR / "scale_200k_v4.csv")
    heal_df = pd.read_csv(RES4_DIR / "fault_self_healing_200k_v4.csv")
    heal_trajs = json.loads((RES4_DIR / "fault_self_healing_200k_traj_v4.json").read_text())
    v4_env = json.loads((RES4_DIR / "v4_env.json").read_text())
    p1_df = pd.read_csv(RES4_DIR / "prop_1_gram_exactness_v4.csv")
    p23_df = pd.read_csv(RES4_DIR / "prop_bound_tightness_v4.csv")
    sc_stats = pd.read_csv(RES4_DIR / "sc_statistical_rigor_v4.csv")

    make_p2_fig1_control_loop()
    make_p2_fig2_dynamics(traj, traj3)
    make_p2_fig3_fault_tolerance(stress, stress3)
    make_p2_fig4_singlecell_scale(sc_bench, sc_fault, scale, sc_bench3, sc_fault3, sc_scale3)
    make_p2_fig5_sensitivity(sens_pi, sens_mu, sens_anc)
    make_p2_fig6_stability_phase_200k(phase_df, phase_trajs, scale_v4, heal_df, heal_trajs, v4_env)
    make_p2_sfig1_tightness(p1_df, p23_df)
    write_p2_tab1_controller_ablation(bench, ksens, stress, traj, bm3, ksens3, stress3, traj3)
    write_p2_tab2_fault_stress(stress, stress3)
    write_p2_tab3_singlecell(sc_bench, sc_fault, scale, sc_bench3, sc_fault3, sc_scale3)
    write_p2_supplementary_tables(summary, bench, stress, bm3, stress3, sc_bench, sc_fault, sc_bench3, sc_fault3)
    write_p2_stab5_tightness_sc_stats(p1_df, p23_df, sc_stats)
    make_graphical_abstract(stress, stress3, heal_df, heal_trajs, v4_env)
    print("Generated Paper 2 assets:", len(list(FIG_DIR.glob("*.pdf"))), "figs,", len(list(TAB_DIR.glob("*.tex"))), "tabs + Graphical Abstract")

if __name__ == "__main__":
    main()
