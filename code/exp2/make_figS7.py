#!/usr/bin/env python3
"""Supplementary Figure S7 — Experiment 1 enrichment, Pareto trade-off & HR@10 contrast.

All values, sample sizes, protein counts, base rates, and pp gains are read dynamically
from exp1_metrics_summary.tsv (zero hardcoded numbers).
Outputs NC (a/b/c) and ACS (A/B/C) vector PDF + 300 dpi PNG.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent


def _resolve_input() -> Path:
    candidates = [
        HERE / "exp1_metrics_summary.tsv",
        HERE.parent / "05_RESULTS" / "exp1_metrics_summary.tsv",
        HERE.parent / "01_enrichment" / "exp1_metrics_summary.tsv",
        HERE.parents[1] / "05_RESULTS" / "exp1_metrics_summary.tsv",
        HERE.parents[1] / "01_enrichment" / "exp1_metrics_summary.tsv",
        HERE.parents[2] / "05_RESULTS" / "exp1_metrics_summary.tsv",
        HERE.parents[1] / "results" / "exp1" / "exp1_metrics_summary.tsv",
        HERE.parents[1] / "results" / "exp1_metrics_summary.tsv",
    ]
    for p in candidates:
        if p.exists():
            return p
    raise FileNotFoundError(f"exp1_metrics_summary.tsv not found in: {candidates}")


IN = _resolve_input()
OUT = HERE
df = pd.read_csv(IN, sep="\t")

mpl.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 8,
    "axes.labelsize": 7.6, "axes.titlesize": 8.0, "xtick.labelsize": 6.8,
    "ytick.labelsize": 6.8, "legend.fontsize": 6.2, "axes.linewidth": 0.7,
})

COL = {
    "A1_TMP": "#0072B2",
    "B2_FX_delta": "#D55E00",
    "C2_TwoStage_FX_delta": "#009E73",
    "C4_TwoStage_FX_raw": "#CC79A7",
}
NAME = {
    "A1_TMP": "ThermoMPNN",
    "B2_FX_delta": "FoldX ΔpH",
    "C2_TwoStage_FX_delta": "2-stage ΔpH",
    "C4_TwoStage_FX_raw": "2-stage raw",
}
STRATS = ["A1_TMP", "B2_FX_delta", "C2_TwoStage_FX_delta", "C4_TwoStage_FX_raw"]
PAIRED_DS = "Paired-469"
CROSS_DS = "Cross-pH-306"


def _despine(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def make_fig(labels):
    fig = plt.figure(figsize=(7.6, 4.15))
    gs = fig.add_gridspec(
        2, 3,
        width_ratios=[1.15, 1.35, 0.92],
        height_ratios=[1, 1],
        wspace=0.42, hspace=0.58,
        left=0.072, right=0.985, top=0.84, bottom=0.175,
    )

    q_paired_all = df[
        (df.dataset == PAIRED_DS) & (df.hit_def == "hit_abs_stab")
        & (df.strategy.isin(STRATS)) & (df.top_frac.isin([0.10, 0.20]))
    ]
    ef_ymax = float(q_paired_all["EF_ci_hi"].max()) * 1.12

    # --- Panel a/A: Paired-469 EF (Top-10% top row, Top-20% bottom row, shared y-scale) ---
    for row, frac in enumerate((0.10, 0.20)):
        ax = fig.add_subplot(gs[row, 0])
        q = q_paired_all[np.isclose(q_paired_all.top_frac, frac)]
        x = np.arange(len(STRATS))
        w = 0.37
        for j, (sub, hatch) in enumerate((("All", ""), ("No-SNase", "///"))):
            vals, lo, hi = [], [], []
            for s in STRATS:
                r = q[(q.subset == sub) & (q.strategy == s)].iloc[0]
                vals.append(r.EF)
                lo.append(max(0.0, r.EF - r.EF_ci_lo))
                hi.append(max(0.0, r.EF_ci_hi - r.EF))
            ax.bar(
                x + (j - 0.5) * w, vals, w, color=[COL[s] for s in STRATS],
                alpha=1.0 if j == 0 else 0.60, edgecolor="black",
                linewidth=0.45, hatch=hatch, zorder=2,
            )
            ax.errorbar(
                x + (j - 0.5) * w, vals, yerr=[lo, hi], fmt="none",
                ecolor="black", capsize=1.6, lw=0.65, zorder=3,
            )
        ax.axhline(1.0, color="0.35", lw=0.7, ls="--", zorder=1)
        ax.set_xticks(x)
        ax.set_xticklabels(
            [NAME[s] for s in STRATS] if row == 1 else [],
            rotation=22, ha="right",
        )
        ax.set_ylabel("Enrichment factor")
        ax.set_ylim(0, ef_ymax)
        _despine(ax)

        qa = q[q.subset == "All"].iloc[0]
        qn = q[q.subset == "No-SNase"].iloc[0]
        pct_lbl = "Top-10%" if np.isclose(frac, 0.10) else "Top-20%"
        if row == 0:
            ax.set_title(
                f"{pct_lbl} absolute stabilization (EF)\n"
                f"All n={int(qa.n_total)} ({int(qa.n_proteins)}p); "
                f"No-SNase n={int(qn.n_total)} ({int(qn.n_proteins)}p)",
                loc="left", fontweight="bold", fontsize=7.0,
            )
            ax.legend(
                [Patch(fc="0.35", ec="black", lw=0.45, label="All"),
                 Patch(fc="0.65", ec="black", lw=0.45, hatch="///", label="No-SNase")],
                ["All", "No-SNase"], frameon=False, loc="upper right",
                ncol=2, handlelength=1.2, columnspacing=0.7, fontsize=5.8,
            )
        else:
            ax.set_title(
                f"{pct_lbl} absolute stabilization (EF)",
                loc="left", fontweight="bold", fontsize=7.0,
            )

    # --- Panel b/B: Pareto plane (Cross-pH-306, Top-10% relative-shift hit rate) ---
    ax = fig.add_subplot(gs[:, 1])
    q = df[
        (df.dataset == CROSS_DS) & (df.hit_def == "hit_rel_shift")
        & np.isclose(df.top_frac, 0.10) & (df.strategy.isin(STRATS))
    ]
    qa_meta = q[q.subset == "All"].iloc[0]
    qn_meta = q[q.subset == "No-SNase"].iloc[0]
    base_all = float(qa_meta.base_rate * 100)
    base_no = float(qn_meta.base_rate * 100)

    xmin = float(q["mean_y_ext"].min()) - 1.25
    xmax = float(q["mean_y_ext"].max()) + 0.65
    ymin = min(base_no, float(q["HR"].min() * 100)) - 4.5
    ymax = float(q["HR"].max() * 100) + 6.5

    # Subtle shaded stabilizing + above-base zone (y_ext < 0, HR > base_no)
    ax.axvspan(
        xmin, 0.0, ymin=(base_no - ymin) / (ymax - ymin), ymax=1.0,
        color="#009E73", alpha=0.06, zorder=0,
    )
    ax.axvline(0.0, color="0.60", lw=0.65, ls=":", zorder=1)
    ax.axhline(base_all, color="0.35", lw=0.75, ls="--", zorder=1)
    ax.axhline(base_no, color="0.55", lw=0.70, ls=":", zorder=1)

    # Dynamic Pareto gain arrows: A1_TMP -> C2_TwoStage_FX_delta
    for sub, ls, rad in (("All", "-", -0.18), ("No-SNase", "--", 0.22)):
        a1 = q[(q.subset == sub) & (q.strategy == "A1_TMP")].iloc[0]
        c2 = q[(q.subset == sub) & (q.strategy == "C2_TwoStage_FX_delta")].iloc[0]
        gain_pp = (c2.HR - a1.HR) * 100.0
        ax.annotate(
            "",
            xy=(c2.mean_y_ext, c2.HR * 100),
            xytext=(a1.mean_y_ext, a1.HR * 100),
            arrowprops=dict(
                arrowstyle="-|>,head_length=0.45,head_width=0.25",
                color=COL["C2_TwoStage_FX_delta"], lw=1.0, ls=ls,
                connectionstyle=f"arc3,rad={rad}", shrinkA=5, shrinkB=5,
                alpha=0.85,
            ),
            zorder=2,
        )
        if sub == "All":
            mid_x = 0.5 * (a1.mean_y_ext + c2.mean_y_ext) + 0.16
            mid_y = 0.5 * (a1.HR + c2.HR) * 100 - 1.5
            ax.text(
                mid_x, mid_y, f"+{gain_pp:.1f} pp\n(All)",
                fontsize=5.8, fontweight="bold",
                color=COL["C2_TwoStage_FX_delta"], ha="left", va="center", zorder=4,
            )
        else:
            ax.text(
                c2.mean_y_ext - 0.08, c2.HR * 100 + 5.8,
                f"+{gain_pp:.1f} pp (No-SNase)",
                fontsize=5.1, color=COL["C2_TwoStage_FX_delta"],
                ha="right", va="bottom", zorder=4,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=0.4),
            )

    for sub, marker, fill in (("All", "o", True), ("No-SNase", "s", False)):
        for s in STRATS:
            r = q[(q.subset == sub) & (q.strategy == s)].iloc[0]
            ax.scatter(
                r.mean_y_ext, r.HR * 100, s=46, marker=marker,
                facecolors=COL[s] if fill else "white",
                edgecolors=COL[s], linewidths=1.25, zorder=4,
            )

    # Non-overlapping direct labels preserving true vertical order (C4 above A1)
    label_specs = {
        ("All", "B2_FX_delta"):               (NAME["B2_FX_delta"],          (-7, 6),   "right",  False, 6.2),
        ("All", "C2_TwoStage_FX_delta"):      (NAME["C2_TwoStage_FX_delta"], (7, 4),    "left",   False, 6.2),
        ("All", "C4_TwoStage_FX_raw"):        (NAME["C4_TwoStage_FX_raw"],   (-9, 1),   "right",  False, 5.9),
        ("All", "A1_TMP"):                    (NAME["A1_TMP"],               (-2, -20), "center", False, 5.9),
        ("No-SNase", "B2_FX_delta"):          ("FXΔ",                        (-6, 0),   "right",  False, 5.4),
        ("No-SNase", "C2_TwoStage_FX_delta"): ("2SΔ",                        (-8, 2),   "right",  False, 5.2),
        ("No-SNase", "C4_TwoStage_FX_raw"):   ("2S raw",                     (-7, 0),   "right",  False, 5.2),
        ("No-SNase", "A1_TMP"):               ("TMP",                        (-7, -1),  "right",  False, 5.2),
    }
    for (sub, s), (txt, off, ha, leader, fsz) in label_specs.items():
        r = q[(q.subset == sub) & (q.strategy == s)].iloc[0]
        ap = dict(arrowstyle="-", color=COL[s], lw=0.55, alpha=0.7) if leader else None
        ax.annotate(
            txt, (r.mean_y_ext, r.HR * 100), xytext=off,
            textcoords="offset points", fontsize=fsz, color=COL[s],
            ha=ha, va="center", arrowprops=ap, zorder=5,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.80, pad=0.4),
        )

    ax.text(xmax - 0.06, base_all + 0.9, f"Base (All): {base_all:.1f}%",
            ha="right", va="bottom", fontsize=5.6, color="0.25")
    ax.text(xmax - 0.06, base_no - 0.9, f"Base (No-SNase): {base_no:.1f}%",
            ha="right", va="top", fontsize=5.6, color="0.40")
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_xlabel("Mean extreme-pH stability, $y_{\\mathrm{ext}}$\n(kcal mol$^{-1}$; left better)")
    ax.set_ylabel("Top-10% cross-pH relative hit rate (%)")
    ax.set_title(
        f"Pareto trade-off (top-10%)\n"
        f"Cross-pH All n={int(qa_meta.n_total)} ({int(qa_meta.n_proteins)}p); "
        f"No-SNase n={int(qn_meta.n_total)} ({int(qn_meta.n_proteins)}p)",
        loc="left", fontweight="bold", fontsize=7.0,
    )
    ax.grid(alpha=0.16, lw=0.4)
    _despine(ax)
    ax.legend(
        handles=[
            Line2D([0], [0], marker="o", color="w", markerfacecolor="0.35",
                   markeredgecolor="0.35", markersize=5, label="All"),
            Line2D([0], [0], marker="s", color="w", markerfacecolor="white",
                   markeredgecolor="0.35", markersize=5, label="No-SNase"),
        ],
        frameon=False, loc="upper left", ncol=2,
        handlelength=1.1, columnspacing=0.6, fontsize=5.8,
    )

    # --- Panel c/C: Paired-469 Top-10% absolute stabilization hit rate (%) ---
    ax = fig.add_subplot(gs[:, 2])
    qc = df[
        (df.dataset == PAIRED_DS) & (df.hit_def == "hit_abs_stab")
        & np.isclose(df.top_frac, 0.10) & (df.subset == "All")
    ]
    base_p = float(qc.base_rate.iloc[0] * 100)
    y = np.arange(len(STRATS))
    hrs = [float(qc[qc.strategy == s].HR.iloc[0] * 100) for s in STRATS]
    ax.barh(y, hrs, height=0.58, color=[COL[s] for s in STRATS],
            edgecolor="black", linewidth=0.45, zorder=2)
    for yi, h in zip(y, hrs):
        ax.text(h + 1.8, yi, f"{h:.1f}%", va="center", ha="left",
                fontsize=6.4, fontweight="bold", color="0.15")
    ax.axvline(base_p, color="0.35", lw=0.75, ls="--", zorder=1)
    ax.text(base_p + 1.2, len(STRATS) - 0.66, f"Base {base_p:.1f}%",
            fontsize=5.4, color="0.35", va="top", ha="left")
    ax.set_yticks(y)
    ax.set_yticklabels([NAME[s] for s in STRATS], fontsize=6.6)
    ax.invert_yaxis()
    ax.set_xlim(0, max(hrs) * 1.24)
    ax.set_xlabel("Top-10% hit rate (%)")
    ax.set_title(
        f"Abs. stabilization (All)\nPaired n={int(qc.n_total.iloc[0])} ({int(qc.n_proteins.iloc[0])}p)",
        loc="left", fontweight="bold", fontsize=7.0,
    )
    _despine(ax)

    fig.text(0.010, 0.965, labels[0], fontsize=9.5, fontweight="bold", va="top", ha="left")
    fig.text(0.365, 0.965, labels[1], fontsize=9.5, fontweight="bold", va="top", ha="left")
    fig.text(0.735, 0.965, labels[2], fontsize=9.5, fontweight="bold", va="top", ha="left")
    return fig


if __name__ == "__main__":
    for tag, labels in (("NC", ["a", "b", "c"]), ("ACS", ["A", "B", "C"])):
        fig = make_fig(labels)
        fig.savefig(OUT / f"FigS7_{tag}.pdf", dpi=300, bbox_inches="tight")
        fig.savefig(OUT / f"FigS7_{tag}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"saved FigS7_{tag}.pdf/.png (from {IN})")
