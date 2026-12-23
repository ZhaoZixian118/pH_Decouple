#!/usr/bin/env python3
"""Supplementary Figure S8 (RC2) — physical ladder on the 45-mutation cohort.

Panel a: L0 Unfolded Null + L1/L2/L3/L4a/L4b/L5a/L5b buried vs exposed
         Spearman rho (non-ref main metrics; n=141 buried / n=22 exposed).
Panel b: OLS slope beta1, same non-ref metrics and bootstrap CIs.
Panel c: titration overlays for SNase L125E, SNase V66K, T4L M102K:
         experimental points vs FoldX, Rigid PB eps=4/10, Relax+PB eps=4/10.

Outputs NC (lowercase a/b/c) and ACS (uppercase A/B/C) PDF + 300 dpi PNG.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent


def _resolve_tsv(name: str) -> Path:
    for d in (
        HERE,
        HERE.parent / "05_RESULTS",
        HERE.parents[1] / "05_RESULTS",
        HERE.parents[1] / "05_analysis_figs",
        HERE.parents[1] / "03_pypka_pb",
        HERE.parents[2] / "05_RESULTS",
        HERE.parents[1] / "results" / "exp2",
        HERE.parents[1] / "results",
    ):
        p = d / name
        if p.exists():
            return p
    return HERE / name

PRED = _resolve_tsv("exp2_predictions_all_tiers.tsv")
SUMM = _resolve_tsv("exp2_five_tier_summary.tsv")
WILC = _resolve_tsv("exp2_tier_pairwise_wilcoxon.tsv")

mpl.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.size": 7.5, "axes.labelsize": 7.5, "axes.titlesize": 7.6,
    "xtick.labelsize": 6.4, "ytick.labelsize": 6.6, "legend.fontsize": 6.5,
    "axes.linewidth": 0.65, "xtick.major.width": 0.55, "ytick.major.width": 0.55,
})

TIERS = [
    "L0_UnfoldedNull", "L1_PROPKA3", "L2_KaML", "L3_FoldX",
    "L4a_PypKa_eps4", "L4b_PypKa_eps10",
    "L5a_RelaxPB_eps4", "L5b_RelaxPB_eps10",
]
TLABEL = {
    "L0_UnfoldedNull": "L0 Null",
    "L1_PROPKA3": "L1 PROPKA3",
    "L2_KaML": "L2 KaML*",
    "L3_FoldX": "L3 FoldX",
    "L4a_PypKa_eps4": "L4a Rigid ε4",
    "L4b_PypKa_eps10": "L4b Rigid ε10",
    "L5a_RelaxPB_eps4": "L5a Relax ε4",
    "L5b_RelaxPB_eps10": "L5b Relax ε10",
}
# panel c curve tiers
CURVE_TIERS = ["L3_FoldX", "L4a_PypKa_eps4", "L4b_PypKa_eps10",
               "L5a_RelaxPB_eps4", "L5b_RelaxPB_eps10"]
COL_TIER = {
    "L3_FoldX": "#E69F00",
    "L4a_PypKa_eps4": "#0072B2",
    "L4b_PypKa_eps10": "#56B4E9",
    "L5a_RelaxPB_eps4": "#009E73",
    "L5b_RelaxPB_eps10": "#CC79A7",
}
LS_TIER = {
    "L3_FoldX": "--", "L4a_PypKa_eps4": "-", "L4b_PypKa_eps10": "-.",
    "L5a_RelaxPB_eps4": "-", "L5b_RelaxPB_eps10": ":",
}
MK_TIER = {
    "L3_FoldX": "s", "L4a_PypKa_eps4": "o", "L4b_PypKa_eps10": "v",
    "L5a_RelaxPB_eps4": "^", "L5b_RelaxPB_eps10": "D",
}
LABEL_CURVE = {
    "L3_FoldX": "FoldX",
    "L4a_PypKa_eps4": "Rigid PB ε4",
    "L4b_PypKa_eps10": "Rigid PB ε10",
    "L5a_RelaxPB_eps4": "Relax+PB ε4",
    "L5b_RelaxPB_eps10": "Relax+PB ε10",
}


def get_metric(df, group, tier, col):
    q = df[(df["group"] == group) & (df["tier"] == tier)]
    if len(q) == 0 or col not in q.columns:
        return np.nan
    try:
        return float(q.iloc[0][col])
    except (TypeError, ValueError):
        return np.nan


def finite_bar(ax, x, vals, lo, hi, **kw):
    vals_f = np.asarray(vals, dtype=float)
    finite = np.isfinite(vals_f)
    heights = np.where(finite, vals_f, 0.0)
    ax.bar(x, heights, **kw)
    if np.any(finite):
        lo_e = np.where(np.isfinite(lo), np.maximum(lo, 0.0), 0.0)
        hi_e = np.where(np.isfinite(hi), np.maximum(hi, 0.0), 0.0)
        ax.errorbar(x[finite], vals_f[finite],
                    yerr=[lo_e[finite], hi_e[finite]], fmt="none",
                    ecolor="black", capsize=1.4, lw=0.62)


def get_wilc_q(df, group, tier_a, tier_b, col="q_BH_RMSE"):
    m = df[
        (df["group"] == group)
        & (
            ((df["tier_A"] == tier_a) & (df["tier_B"] == tier_b))
            | ((df["tier_A"] == tier_b) & (df["tier_B"] == tier_a))
        )
    ]
    if len(m) == 0 or col not in m.columns:
        return np.nan
    return float(m.iloc[0][col])


def fmt_q(q, prefix="RMSE q"):
    if not np.isfinite(q):
        return "NA"
    if q < 1e-3:
        exp = int(np.floor(np.log10(q)))
        mant = q / (10.0 ** exp)
        sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
        return f"{prefix} = {mant:.1f}×10{str(exp).translate(sup)}"
    if q >= 0.05:
        return f"n.s. ({prefix} = {q:.2f})"
    return f"{prefix} = {q:.3f}"


def add_bracket(ax, x1, x2, y, h, text, fontsize=5.8, lw=0.6):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], color="0.25", lw=lw, clip_on=False)
    ax.text(
        0.5 * (x1 + x2), y + h + 0.015, text,
        ha="center", va="bottom", fontsize=fontsize, color="0.15",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.88, pad=0.6),
    )


def decorate_tier_axes(ax, show_headers=False):
    # Soft neutral-gray band highlighting L2 KaML* (PKAD-3 in-distribution reference)
    ax.axvspan(1.5, 2.5, color="#EFEFEF", alpha=0.90, zorder=0)
    # Group dividers: Null / Emp. | FF | Rigid PB | Relax + PB
    for sep in (2.5, 3.5, 5.5):
        ax.axvline(sep, color="0.78", lw=0.6, ls=":", zorder=0)
    if show_headers:
        trans = ax.get_xaxis_transform()
        for xc, lbl in ((1.0, "Null / Emp."), (3.0, "FF"), (4.5, "Rigid PB"), (6.5, "Relax + PB")):
            ax.text(xc, 1.02, lbl, transform=trans, ha="center", va="bottom", fontsize=5.9, color="0.30")


def make_fig(labels):
    summ = pd.read_csv(SUMM, sep="\t")
    pred = pd.read_csv(PRED, sep="\t")
    wilc = pd.read_csv(WILC, sep="\t")
    fig = plt.figure(figsize=(7.25, 6.9))
    gs = fig.add_gridspec(
        2, 2, width_ratios=[1.08, 1.34], height_ratios=[1.0, 1.0],
        wspace=0.44, hspace=0.50, left=0.075, right=0.985,
        top=0.905, bottom=0.12,
    )

    # ---------------- Panel a: Spearman rho --------------------------------
    ax = fig.add_subplot(gs[0, 0])
    x = np.arange(len(TIERS))
    w = 0.38
    for j, (grp, color, hatch) in enumerate((
        ("Pooled_Buried", "#0072B2", ""),
        ("Pooled_Exposed", "#D55E00", "///"),
    )):
        vals, lo, hi = [], [], []
        for t in TIERS:
            v = get_metric(summ, grp, t, "spearman_rho")
            cl = get_metric(summ, grp, t, "spearman_rho_ci_lo")
            ch = get_metric(summ, grp, t, "spearman_rho_ci_hi")
            vals.append(v)
            lo.append(np.nan if not (np.isfinite(v) and np.isfinite(cl)) else max(0.0, v - cl))
            hi.append(np.nan if not (np.isfinite(v) and np.isfinite(ch)) else max(0.0, ch - v))
        finite_bar(ax, x + (j - 0.5) * w, vals, np.array(lo), np.array(hi),
                   width=w, color=color, alpha=1.0 if j == 0 else 0.62,
                   hatch=hatch, edgecolor="black", linewidth=0.45)
    ax.axhline(0, color="0.4", lw=0.6)
    decorate_tier_axes(ax, show_headers=True)
    ax.set_xticks(x)
    ax.set_xticklabels([])
    ax.set_ylabel("Spearman ρ (ΔpHΔΔG, non-ref)")
    # robust y-limits from finite values and CIs
    allv = []
    for grp in ("Pooled_Buried", "Pooled_Exposed"):
        for t in TIERS:
            for c in ("spearman_rho", "spearman_rho_ci_lo", "spearman_rho_ci_hi"):
                v = get_metric(summ, grp, t, c)
                if np.isfinite(v):
                    allv.append(v)
    if allv:
        ax.set_ylim(min(-0.10, min(allv) - 0.08), max(1.52, max(allv) + 0.34))
    ax.set_title("Buried vs exposed correlation (non-ref)", loc="left", fontweight="bold", pad=14)

    x_buried = x - 0.5 * w
    q_3_4b = get_wilc_q(wilc, "Pooled_Buried", "L3_FoldX", "L4b_PypKa_eps10", "q_BH_RMSE")
    q_4b_5b = get_wilc_q(wilc, "Pooled_Buried", "L4b_PypKa_eps10", "L5b_RelaxPB_eps10", "q_BH_RMSE")
    add_bracket(ax, x_buried[3], x_buried[5], 1.00, 0.04, fmt_q(q_3_4b))
    add_bracket(ax, x_buried[5], x_buried[7], 1.13, 0.04, fmt_q(q_4b_5b))

    ax.legend(
        [Patch(facecolor="#0072B2", edgecolor="black", lw=0.4),
         Patch(facecolor="#D55E00", alpha=0.62, hatch="///", edgecolor="black", lw=0.4)],
        ["Buried (RSA < 0.20; n = 141)", "Exposed (RSA ≥ 0.20; n = 22)"],
        frameon=True, facecolor="white", framealpha=0.92, edgecolor="none",
        loc="upper center", bbox_to_anchor=(0.50, 0.995), ncol=2,
        fontsize=5.9, columnspacing=0.9, handlelength=1.2,
    )

    # ---------------- Panel b: slope beta1 ---------------------------------
    ax2 = fig.add_subplot(gs[1, 0])
    for j, (grp, color, hatch) in enumerate((
        ("Pooled_Buried", "#0072B2", ""),
        ("Pooled_Exposed", "#D55E00", "///"),
    )):
        vals, lo, hi = [], [], []
        for t in TIERS:
            v = get_metric(summ, grp, t, "beta1")
            cl = get_metric(summ, grp, t, "beta1_ci_lo")
            ch = get_metric(summ, grp, t, "beta1_ci_hi")
            vals.append(v)
            lo.append(np.nan if not (np.isfinite(v) and np.isfinite(cl)) else max(0.0, v - cl))
            hi.append(np.nan if not (np.isfinite(v) and np.isfinite(ch)) else max(0.0, ch - v))
        finite_bar(ax2, x + (j - 0.5) * w, vals, np.array(lo), np.array(hi),
                   width=w, color=color, alpha=1.0 if j == 0 else 0.62,
                   hatch=hatch, edgecolor="black", linewidth=0.45)
    ax2.axhline(0, color="0.4", lw=0.6)
    ax2.axhline(1.0, color="0.45", lw=0.65, ls="--")
    decorate_tier_axes(ax2, show_headers=False)
    ax2.text(
        2.65, 1.045, "ideal (1.0)", ha="center", va="bottom",
        fontsize=6.5, color="#555555",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.88, pad=1.0),
        zorder=6,
    )
    ax2.set_xticks(x)
    ax2.set_xticklabels([TLABEL[t] for t in TIERS], rotation=38, ha="right")
    ax2.set_ylabel("OLS slope β₁ (pred = β₀ + β₁·exp)")
    ax2.set_title("Buried vs exposed calibration slope (non-ref)", loc="left", fontweight="bold")
    allb = []
    for grp in ("Pooled_Buried", "Pooled_Exposed"):
        for t in TIERS:
            for c in ("beta1", "beta1_ci_lo", "beta1_ci_hi"):
                v = get_metric(summ, grp, t, c)
                if np.isfinite(v):
                    allb.append(v)
    if allb:
        lo_y = min(-0.25, min(allb) * 1.1)
        hi_y = max(1.55, max(allb) * 1.06)
        ax2.set_ylim(lo_y, hi_y)

    # ---------------- Panel c: three vertical titration curves --------------
    gsB = GridSpecFromSubplotSpec(3, 1, subplot_spec=gs[:, 1], hspace=0.50)
    panels = [
        ("L125E", "1A2T", "SNase L125E"),
        ("V66K", "1A2T", "SNase V66K"),
        ("M102K", "107L", "T4L M102K (n = 3 measured pH)"),
    ]
    for k, (mut, pdb, title) in enumerate(panels):
        axc = fig.add_subplot(gsB[k, 0])
        q = pred[(pred["substitution"] == mut) & (pred["pdb"] == pdb)].sort_values("ph")
        if len(q) == 0:
            axc.set_title(title)
            continue
        ph_ref = float(q["ph_ref"].iloc[0])
        axc.axvline(ph_ref, color="0.55", lw=0.6, ls=":", zorder=1)
        axc.plot(q["ph"], q["y_exp"], "o", color="black", ms=4.0,
                 mfc="white", mew=1.0, zorder=7)
        ref_mask = q["is_ref"].astype(bool).to_numpy()
        yref = float(q.loc[ref_mask, "y_exp"].iloc[0]) if ref_mask.any() else float(q["y_exp"].mean())
        for tier in CURVE_TIERS:
            if tier not in q.columns:
                continue
            y = q[tier].astype(float).to_numpy()
            mask = np.isfinite(y)
            if not np.any(mask):
                continue
            axc.plot(q["ph"].to_numpy()[mask], yref + y[mask],
                     ls=LS_TIER[tier], marker=MK_TIER[tier],
                     color=COL_TIER[tier], ms=2.6, lw=0.88, alpha=0.92,
                     zorder=3 if tier == "L3_FoldX" else 4)
        axc.text(
            ph_ref + 0.08, 0.04, f"pH_ref = {ph_ref:g}",
            transform=axc.get_xaxis_transform(), fontsize=5.6, color="0.40",
            va="bottom", ha="left", zorder=6,
        )
        axc.set_title(title, loc="left", fontweight="bold", fontsize=7.3)
        axc.set_ylabel("ΔΔG$_{ref}$ + ΔpHΔΔG$_{pred}$\n(kcal mol$^{-1}$)", fontsize=7.0)
        if k == len(panels) - 1:
            axc.set_xlabel("pH")
        axc.grid(alpha=0.16, lw=0.35)
        if mut == "V66K":
            axc.set_xlim(float(q["ph"].min()) - 0.25, float(q["ph"].max()) + 0.12)
    # global legend (>= 6.5 pt, ncol=3) across top of right column
    handles = [Line2D([0], [0], marker="o", color="black", mfc="white",
                      mew=0.9, ls="none", ms=3.6, label="Experimental")]
    handles += [Line2D([0], [0], color=COL_TIER[t], ls=LS_TIER[t],
                       marker=MK_TIER[t], ms=2.6, lw=0.9, label=LABEL_CURVE[t])
                for t in CURVE_TIERS]
    fig.legend(handles=handles, frameon=False, ncol=3, loc="upper right",
               bbox_to_anchor=(0.985, 0.995), fontsize=6.5,
               columnspacing=1.0, handlelength=1.9, handletextpad=0.5)
    # Align panel letters via fig.text at one shared top baseline
    pos_a = ax.get_position()
    pos_b = ax2.get_position()
    top_y = pos_a.y1 + 0.025
    fig.text(0.012, top_y, labels[0], fontsize=9.5, fontweight="bold", va="bottom", ha="left")
    fig.text(0.012, pos_b.y1 + 0.025, labels[1], fontsize=9.5, fontweight="bold", va="bottom", ha="left")
    fig.text(0.515, top_y, labels[2], fontsize=9.5, fontweight="bold", va="bottom", ha="left")
    fig.text(
        0.075, 0.015,
        "*L2 KaML (shaded): PKAD-3 in-distribution reference (not OOD). Brackets show paired per-mutation Wilcoxon q_BH (RMSE, Pooled_Buried).",
        fontsize=5.9, color="0.35", ha="left", va="bottom",
    )
    return fig


if __name__ == "__main__":
    for tag, labels in (("NC", ["a", "b", "c"]), ("ACS", ["A", "B", "C"])):
        fig = make_fig(labels)
        fig.savefig(HERE / f"FigS8_{tag}.pdf", dpi=300, bbox_inches="tight")
        fig.savefig(HERE / f"FigS8_{tag}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"saved FigS8_{tag}.pdf/.png")
