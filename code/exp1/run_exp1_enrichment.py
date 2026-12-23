#!/usr/bin/env python3
"""
Experiment 1: Simulated Two-Stage Screening Enrichment & Pareto Trade-Off
Outputs:
  - exp1_metrics_summary.tsv (Paired-469, Cross-pH-306, Strict-272; All & No-SNase)
  - exp1_pareto_curve.tsv (Top-K sweep K=5%, 10%, 15%, 20%, 30%)
  - exp1_directional_check.tsv (fx_delta < -0.3 vs > +0.3 sign check)

Code-hygiene note (frozen numbers unchanged):
  - Legacy variable names rows_493 / rows_351 / rows_324 preserve the original
    pre-harmonization row counts and are kept for exact reproducibility; the evaluated
    cohorts after harmonization are Paired-469, Cross-pH-306 and Strict-272.
  - The protein-cluster bootstrap resamples protein labels with replacement (unpaired,
    non-stratified bootstrap); point estimates are unaffected.
  - _eval_job passes a fixed seed=42 to every job; marginal CIs are unaffected and the
    seed is intentionally left unchanged to preserve frozen v21.0 bootstrap outputs.
"""
import argparse
import multiprocessing as mp
from pathlib import Path
import numpy as np
import pandas as pd


def build_paired_tables(cv_path: str, fx_path: str):
    cv = pd.read_csv(cv_path, sep="\t")
    if "base" in cv.columns:
        cv = cv[cv["base"] == "thermompnn"].copy()
    fx = pd.read_csv(fx_path, sep="\t")

    # Standardize merge keys (adapt column names if needed)
    for df in (cv, fx):
        df["ph_r"] = df["ph"].round(2)

    merge_cols = [c for c in ["uniprot", "substitution", "ph_r", "method"] if c in cv.columns and c in fx.columns]
    if "method" not in merge_cols:
        merge_cols = ["uniprot", "substitution", "ph_r"]

    fx_agg = fx.groupby(merge_cols, as_index=False)["ddg"].mean().rename(columns={"ddg": "fx_ddg"})
    m = cv.merge(fx_agg, on=merge_cols, how="inner").dropna(subset=["y", "base_pred", "fx_ddg"])

    # Verify destabilizing-positive sign convention
    hydro_ala = cv[cv["substitution"].str.match(r"^[LIVF]\d+A$", na=False)]
    assert hydro_ala["y"].mean() > 0.5, f"Unexpected sign convention: core L/I/V/F->A mean y={hydro_ala['y'].mean():.2f}"

    # Pair each extreme-pH point with nearest neutral-pH point of same (uniprot, substitution, method)
    group_cols = ["uniprot", "substitution"] + (["method"] if "method" in m.columns else [])
    rows_493, rows_351, rows_324 = [], [], []

    for keys, g in m.groupby(group_cols):
        neu_68 = g[(g["ph"] >= 6.0) & (g["ph"] <= 8.0)].copy()
        neu_65 = g[(g["ph"] >= 6.5) & (g["ph"] <= 7.5)].copy()

        # Paired-493 & Cross-pH-351
        if len(neu_68) > 0:
            neu_68["dist7"] = (neu_68["ph"] - 7.0).abs()
            ref = neu_68.sort_values("dist7").iloc[0]
            for _, row in g.iterrows():
                if abs(row["ph"] - 7.0) > 1e-6:
                    rec = {
                        "uniprot": row["uniprot"],
                        "substitution": row["substitution"],
                        "method": row.get("method", "NA"),
                        "ph_ext": row["ph"],
                        "ph_neu": ref["ph"],
                        "y_ext": row["y"],
                        "y_neu": ref["y"],
                        "y_delta": row["y"] - ref["y"],
                        "tmp_pred": row["base_pred"],
                        "fx_ext": row["fx_ddg"],
                        "fx_neu": ref["fx_ddg"],
                        "fx_delta": row["fx_ddg"] - ref["fx_ddg"],
                    }
                    rows_493.append(rec)
                    if abs(row["ph"] - ref["ph"]) > 1e-6:
                        rows_351.append(rec)

        # Strict-324: pH outside [6.5, 7.5] vs nearest inside [6.5, 7.5]
        if len(neu_65) > 0:
            neu_65["dist7"] = (neu_65["ph"] - 7.0).abs()
            ref = neu_65.sort_values("dist7").iloc[0]
            ext_65 = g[(g["ph"] < 6.5) | (g["ph"] > 7.5)]
            for _, row in ext_65.iterrows():
                rows_324.append({
                    "uniprot": row["uniprot"],
                    "substitution": row["substitution"],
                    "method": row.get("method", "NA"),
                    "ph_ext": row["ph"],
                    "ph_neu": ref["ph"],
                    "y_ext": row["y"],
                    "y_neu": ref["y"],
                    "y_delta": row["y"] - ref["y"],
                    "tmp_pred": row["base_pred"],
                    "fx_ext": row["fx_ddg"],
                    "fx_neu": ref["fx_ddg"],
                    "fx_delta": row["fx_ddg"] - ref["fx_ddg"],
                })

    return pd.DataFrame(rows_493), pd.DataFrame(rows_351), pd.DataFrame(rows_324)


def rank_strategy(df: pd.DataFrame, strategy: str, top_frac: float) -> pd.DataFrame:
    n_k = max(1, int(round(len(df) * top_frac)))
    if strategy == "A1_TMP":
        return df.sort_values("tmp_pred", ascending=True).head(n_k)
    elif strategy == "B1_FX_raw":
        return df.sort_values("fx_ext", ascending=True).head(n_k)
    elif strategy == "B2_FX_delta":
        return df.sort_values("fx_delta", ascending=True).head(n_k)
    elif strategy == "C2_TwoStage_FX_delta":
        pool = df.sort_values("tmp_pred", ascending=True).head(max(n_k, int(round(len(df) * 0.5))))
        return pool.sort_values("fx_delta", ascending=True).head(n_k)
    elif strategy == "C4_TwoStage_FX_raw":
        pool = df.sort_values("tmp_pred", ascending=True).head(max(n_k, int(round(len(df) * 0.5))))
        return pool.sort_values("fx_ext", ascending=True).head(n_k)
    raise ValueError(strategy)


def eval_with_protein_bootstrap(df: pd.DataFrame, dataset_name: str, subset_name: str,
                                hit_col: str, strategies, top_fracs=(0.10, 0.20),
                                n_boot: int = 1000, seed: int = 42):
    rng = np.random.default_rng(seed)
    proteins = df["uniprot"].unique()
    protein_groups = {p: df[df["uniprot"] == p] for p in proteins}
    base_rate = df[hit_col].mean()
    out = []

    for frac in top_fracs:
        for strat in strategies:
            sel = rank_strategy(df, strat, frac)
            hr = sel[hit_col].mean()
            ef = hr / base_rate if base_rate > 0 else np.nan
            mean_y_ext = sel["y_ext"].mean()
            mean_y_del = sel["y_delta"].mean()

            # Protein-cluster bootstrap
            ef_boots, hr_boots, yext_boots, ydel_boots = [], [], [], []
            for _ in range(n_boot):
                sampled_p = rng.choice(proteins, size=len(proteins), replace=True)
                bdf = pd.concat([protein_groups[p] for p in sampled_p], ignore_index=True)
                b_base = bdf[hit_col].mean()
                if b_base <= 0:
                    continue
                bsel = rank_strategy(bdf, strat, frac)
                b_hr = bsel[hit_col].mean()
                ef_boots.append(b_hr / b_base)
                hr_boots.append(b_hr)
                yext_boots.append(bsel["y_ext"].mean())
                ydel_boots.append(bsel["y_delta"].mean())

            out.append({
                "dataset": dataset_name,
                "subset": subset_name,
                "hit_def": hit_col,
                "n_total": len(df),
                "n_proteins": len(proteins),
                "base_rate": round(base_rate, 4),
                "top_frac": frac,
                "strategy": strat,
                "HR": round(hr, 4),
                "EF": round(ef, 3),
                "EF_ci_lo": round(float(np.percentile(ef_boots, 2.5)), 3),
                "EF_ci_hi": round(float(np.percentile(ef_boots, 97.5)), 3),
                "mean_y_ext": round(mean_y_ext, 3),
                "mean_y_delta": round(mean_y_del, 3),
            })
    return out


def _eval_job(args):
    dname, sub_name, hcol, sdf, strategies = args
    return eval_with_protein_bootstrap(sdf, dname, sub_name, hcol, strategies, top_fracs=(0.10, 0.20), n_boot=1000, seed=42)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cv", required=True)
    ap.add_argument("--fx", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df493, df351, df324 = build_paired_tables(args.cv, args.fx)
    strategies = ["A1_TMP", "B1_FX_raw", "B2_FX_delta", "C2_TwoStage_FX_delta", "C4_TwoStage_FX_raw"]

    jobs = []
    for dname, ddf in [("Paired-469", df493), ("Cross-pH-306", df351), ("Strict-272", df324)]:
        ddf = ddf.copy()
        ddf["hit_abs_stab"] = (ddf["y_ext"] < 0.0).astype(int)
        ddf["hit_rel_shift"] = (ddf["y_delta"] < -0.3).astype(int)
        ddf["hit_composite"] = ((ddf["y_ext"] < 0.0) & (ddf["y_delta"] < -0.3)).astype(int)

        for sub_name, sdf in [("All", ddf), ("No-SNase", ddf[ddf["uniprot"] != "P00644"])]:
            for hcol in ["hit_abs_stab", "hit_rel_shift", "hit_composite"]:
                jobs.append((dname, sub_name, hcol, sdf.reset_index(drop=True), strategies))

    all_rows = []
    with mp.get_context("fork").Pool(processes=6) as pool:
        for rows in pool.imap_unordered(_eval_job, jobs):
            all_rows.extend(rows)

    res_df = pd.DataFrame(all_rows)
    res_df.to_csv(outdir / "exp1_metrics_summary.tsv", sep="\t", index=False)

    # Append Pareto Top-K sweep (K = 5%, 10%, 15%, 20%, 30%) on Cross-pH-306
    pareto_rows = []
    for sub_name, sdf in [("All", df351), ("No-SNase", df351[df351["uniprot"] != "P00644"])]:
        sdf = sdf.copy()
        sdf["hit_rel_shift"] = (sdf["y_delta"] < -0.3).astype(int)
        base_r = sdf["hit_rel_shift"].mean()
        for frac in (0.05, 0.10, 0.15, 0.20, 0.30):
            for strat in strategies:
                sel = rank_strategy(sdf, strat, frac)
                hr = sel["hit_rel_shift"].mean()
                pareto_rows.append({
                    "subset": sub_name,
                    "n_total": len(sdf),
                    "top_frac": frac,
                    "k_selected": len(sel),
                    "strategy": strat,
                    "base_rate": round(base_r, 4),
                    "HR_rel_shift": round(hr, 4),
                    "EF_rel_shift": round(hr / base_r, 3) if base_r > 0 else np.nan,
                    "mean_y_ext": round(sel["y_ext"].mean(), 3),
                    "mean_y_delta": round(sel["y_delta"].mean(), 3),
                })
    pd.DataFrame(pareto_rows).to_csv(outdir / "exp1_pareto_curve.tsv", sep="\t", index=False)

    # Directional sign check on Cross-pH-306
    neg = df351[df351["fx_delta"] < -0.3]
    pos = df351[df351["fx_delta"] > 0.3]
    pd.DataFrame([
        {"bin": "fx_delta < -0.3", "n": len(neg), "mean_y_delta": neg["y_delta"].mean(), "median_y_delta": neg["y_delta"].median()},
        {"bin": "fx_delta > +0.3", "n": len(pos), "mean_y_delta": pos["y_delta"].mean(), "median_y_delta": pos["y_delta"].median()},
    ]).to_csv(outdir / "exp1_directional_check.tsv", sep="\t", index=False)

    print("Saved Experiment 1 outputs to:", outdir)


if __name__ == "__main__":
    main()
