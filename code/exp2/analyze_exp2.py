#!/usr/bin/env python3
"""Experiment 2 — RC2 five-tier physical ladder on the locked 45-mutation /
220-point Golden Cohort (SNase + T4L).

RC2 tiers (non-reference main metrics; incl-ref kept as sensitivity columns):
  L0_UnfoldedNull         pure unfolded-state Thurlkill pKa0 Wyman-Tanford null
  L1_PROPKA3              empirical single-site pKa (WT + mutant structures)
  L2_KaML                 KaML-CBtree ML pKa (PKAD-3 in-distribution reference)
  L3_FoldX                FoldX 5.1 BuildModel pH-dependent ddG
  L4a_PypKa_eps4          continuum PB rigid backbone (Wyman-Tanford, eps=4)
  L4b_PypKa_eps10         continuum PB rigid backbone (Wyman-Tanford, eps=10)
  L5a_RelaxPB_eps4        PyRosetta local 10 A FastRelax + repaired PypKa eps=4
  L5b_RelaxPB_eps10       PyRosetta local 10 A FastRelax + repaired PypKa eps=10

Outputs (in --outdir):
  exp2_predictions_all_tiers.tsv
  exp2_five_tier_summary.tsv
  exp2_tier_pairwise_wilcoxon.tsv
  exp2_winwin_decision.json
  exp2_foldx_coverage.tsv
"""
import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon, pearsonr

R_KCAL = 0.00198720425864083
TEMP_K = 298.15
AA1_TO_3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
    "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
    "Y": "TYR", "V": "VAL",
}
THURLKILL_PKA0 = {
    "ASP": (3.67, "a"), "GLU": (4.25, "a"), "CYS": (8.55, "a"),
    "TYR": (9.84, "a"), "CTR": (3.67, "a"),
    "HIS": (6.54, "c"), "NTR": (8.00, "c"), "LYS": (10.40, "c"), "ARG": (12.00, "c"),
}
IONIZABLE_1 = set("DEHKCYR")
TIERS = [
    "L0_UnfoldedNull",
    "L1_PROPKA3", "L2_KaML", "L3_FoldX",
    "L4a_PypKa_eps4", "L4b_PypKa_eps10",
    "L5a_RelaxPB_eps4", "L5b_RelaxPB_eps10",
]


def _trapz(y, x):
    fn = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    return float(fn(y, x))


def sidechain_charge(aa1, ph, pka):
    if aa1 not in IONIZABLE_1 or pka is None:
        return 0.0
    aa3 = AA1_TO_3.get(aa1)
    if aa3 not in THURLKILL_PKA0:
        return 0.0
    stype = THURLKILL_PKA0[aa3][1]
    theta = 1.0 / (1.0 + 10.0 ** (ph - pka))
    return theta if stype == "c" else -(1.0 - theta)


def unfolded_charge(aa1, ph):
    if aa1 not in IONIZABLE_1:
        return 0.0
    aa3 = AA1_TO_3.get(aa1)
    if aa3 not in THURLKILL_PKA0:
        return 0.0
    pka0, stype = THURLKILL_PKA0[aa3]
    theta = 1.0 / (1.0 + 10.0 ** (ph - pka0))
    return theta if stype == "c" else -(1.0 - theta)


def single_site_wt_ddg(wt, mt, pka_wt, pka_mt, ph_ref, ph_target):
    if wt in IONIZABLE_1 and pka_wt is None:
        return np.nan
    if mt in IONIZABLE_1 and pka_mt is None:
        return np.nan

    def ddq(ph):
        qf_w = sidechain_charge(wt, ph, pka_wt)
        qf_m = sidechain_charge(mt, ph, pka_mt)
        qu_w = unfolded_charge(wt, ph)
        qu_m = unfolded_charge(mt, ph)
        return (qf_m - qu_m) - (qf_w - qu_w)

    grid = np.linspace(ph_ref, ph_target, 401)
    vals = np.array([ddq(float(x)) for x in grid])
    return 2.303 * R_KCAL * TEMP_K * _trapz(vals, grid)


def unfolded_null_wt_ddg(wt, mt, ph_ref, ph_target):
    """Pure unfolded-state null: q_folded = 0; ddG = -2.303 RT int (Q_U,mut-Q_U,wt)."""
    grid = np.linspace(ph_ref, ph_target, 401)
    vals = np.array([-(unfolded_charge(mt, float(x)) - unfolded_charge(wt, float(x)))
                     for x in grid])
    return 2.303 * R_KCAL * TEMP_K * _trapz(vals, grid)


def pypka_wt_ddg(mut_rec, wt_rec, ph_ref, ph_target):
    if mut_rec is None or wt_rec is None:
        return np.nan
    ph = np.asarray(mut_rec["ph_grid"], dtype=float)
    dq_mut = np.asarray(mut_rec["q_folded"], dtype=float) - np.asarray(mut_rec["q_unfolded"], dtype=float)
    dq_wt = np.asarray(wt_rec["q_folded"], dtype=float) - np.asarray(wt_rec["q_unfolded"], dtype=float)
    ddq = dq_mut - dq_wt
    grid = np.linspace(ph_ref, ph_target, 401)
    vals = np.interp(grid, ph, ddq)
    return 2.303 * R_KCAL * TEMP_K * _trapz(vals, grid)


def load_pypka(path):
    recs = {}
    if not path.exists():
        return recs
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                r = json.loads(line)
            except json.JSONDecodeError as exc:
                print(f"[WARN] skipping malformed JSONL line in {path}: {exc}", file=sys.stderr)
                continue
            if "q_folded" not in r or "q_unfolded" not in r or "ph_grid" not in r:
                continue
            status = str(r.get("status", "ok"))
            if status.startswith("error"):
                continue
            key = (str(r["key"]), round(float(r["eps_in"]), 1))
            recs[key] = r
    return recs


def parse_dif_fxout(path):
    if not path.exists():
        return None
    for line in open(path, encoding="utf-8", errors="ignore"):
        if line.startswith("Pdb") or not line.strip():
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) > 1:
            try:
                return float(cols[1])
            except ValueError:
                continue
    return None


def load_foldx(root, extra_dir, extra_tsv=None):
    fx = pd.read_csv(root / "results" / "foldx_raw.tsv", sep="\t")
    fx = fx[fx["pdb"].isin(["1A2T", "107L"])].copy()
    extra_rows = []
    if extra_dir.exists():
        for ph in (7.0, 8.8, 9.6):
            dif = extra_dir / f"out_{ph:g}" / "Dif_rep.fxout"
            val = parse_dif_fxout(dif)
            if val is not None:
                extra_rows.append({
                    "pdb": "1A2T", "uniprot": "P00644", "substitution": "V66M",
                    "ph": ph, "ddg": val, "status": "ok",
                })
    if extra_tsv is not None and Path(extra_tsv).exists():
        ex = pd.read_csv(extra_tsv, sep="\t")
        for r in ex.to_dict("records"):
            extra_rows.append({
                "pdb": str(r["pdb"]), "uniprot": str(r["uniprot"]),
                "substitution": str(r["substitution"]), "ph": float(r["ph"]),
                "ddg": float(r["ddg"]), "status": str(r.get("status", "ok")),
            })
    if extra_rows:
        fx = pd.concat([fx, pd.DataFrame(extra_rows)], ignore_index=True)
    fx["ph"] = fx["ph"].astype(float).round(2)
    fx = fx[fx["status"] == "ok"].copy()
    fx["ddg"] = pd.to_numeric(fx["ddg"], errors="coerce")
    fx = fx.dropna(subset=["ddg"])
    grp = fx.groupby(["pdb", "substitution", "ph"], as_index=False)["ddg"].mean()
    return grp, extra_rows


def build_foldx_predictions(cohort, fx):
    curves = {}
    for (pdb, sub), g in fx.groupby(["pdb", "substitution"]):
        g = g.sort_values("ph")
        curves[(pdb, sub)] = (g["ph"].to_numpy(float), g["ddg"].to_numpy(float))
    pred = {}
    coverage = []
    for r in cohort.itertuples():
        pdb, sub, ph = r.pdb, r.substitution, round(float(r.ph), 2)
        key = (pdb, sub)
        if key not in curves:
            pred[(pdb, sub, ph)] = (np.nan, "missing")
            coverage.append({"pdb": pdb, "substitution": sub, "ph": ph, "status": "missing", "source": "missing"})
            continue
        xs, ys = curves[key]
        exact = np.where(np.isclose(xs, ph, atol=0.005))[0]
        if len(exact):
            val = float(ys[exact[0]])
            src = "measured"
        elif xs.min() - 1e-6 <= ph <= xs.max() + 1e-6:
            val = float(np.interp(ph, xs, ys))
            src = "interpolated"
        else:
            idx = int(np.argmin(np.abs(xs - ph)))
            val = float(ys[idx])
            src = "nearest_pH"
        pred[(pdb, sub, ph)] = (val, src)
        coverage.append({"pdb": pdb, "substitution": sub, "ph": ph, "status": "ok", "source": src})
    return pred, pd.DataFrame(coverage)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(Path(__file__).resolve().parents[3]))
    ap.add_argument("--upgrade", default=str(Path(__file__).resolve().parents[1]))
    ap.add_argument("--outdir", default=str(Path(__file__).resolve().parent))
    ap.add_argument("--rigid-curves", default=None)
    ap.add_argument("--relaxed-curves", default=None)
    ap.add_argument("--cohort", default=None,
                    help="golden-cohort points TSV (default: <upgrade>/02_cohort/exp2_golden_cohort_points.tsv)")
    ap.add_argument("--features", default=None,
                    help="L1/L2 pKa feature TSV (default: <outdir>/l1_l2_pka_features.tsv)")
    ap.add_argument("--foldx-extra", default=None,
                    help="optional TSV of extra FoldX rows (pdb, uniprot, substitution, ph, ddg, status)")
    ap.add_argument("--boot", type=int, default=2000)
    args = ap.parse_args()
    root = Path(args.root)
    up = Path(args.upgrade)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rigid_path = Path(args.rigid_curves) if args.rigid_curves else up / "03_continuum_pb" / "pypka_out" / "pypka_curves.jsonl"
    relaxed_path = Path(args.relaxed_curves) if args.relaxed_curves else up / "04_pyrosetta_ph" / "pypka_relaxed_curves_rc21.jsonl"

    cohort_path = Path(args.cohort) if args.cohort else up / "02_cohort" / "exp2_golden_cohort_points.tsv"
    feats_path = Path(args.features) if args.features else outdir / "l1_l2_pka_features.tsv"
    cohort = pd.read_csv(cohort_path, sep="\t")
    feats = pd.read_csv(feats_path, sep="\t")

    ref_rows = {}
    for (pdb, sub), g in cohort.groupby(["pdb", "substitution"]):
        g = g.copy()
        g["_dist7"] = (g["ph"].astype(float) - 7.0).abs()
        idx = g.sort_values(["_dist7", "ph"]).index[0]
        ref_rows[(pdb, sub)] = idx
    cohort["is_ref"] = False
    for key, idx in ref_rows.items():
        cohort.loc[idx, "is_ref"] = True
    ref_map = {key: (float(cohort.loc[idx, "ph"]), float(cohort.loc[idx, "y_exp"])) for key, idx in ref_rows.items()}
    cohort["ph_ref"] = [ref_map[(r.pdb, r.substitution)][0] for r in cohort.itertuples()]
    cohort["y_ref"] = [ref_map[(r.pdb, r.substitution)][1] for r in cohort.itertuples()]
    cohort["exp_delta"] = cohort["y_exp"] - cohort["y_ref"]

    # ---- L0 pure unfolded-state null ---------------------------------------
    l0 = np.full(len(cohort), np.nan)
    for i, r in enumerate(cohort.itertuples()):
        l0[i] = unfolded_null_wt_ddg(r.substitution[0], r.substitution[-1],
                                     float(r.ph_ref), float(r.ph))
    cohort["L0_UnfoldedNull"] = l0

    # ---- L1 / L2 single-site pKa -------------------------------------------
    feat_map = {(r.pdb, r.substitution): r for r in feats.itertuples()}
    l1 = np.full(len(cohort), np.nan)
    l2 = np.full(len(cohort), np.nan)
    for i, r in enumerate(cohort.itertuples()):
        fr = feat_map[(r.pdb, r.substitution)]
        ph_ref = float(r.ph_ref)
        ph = float(r.ph)

        def val(v):
            return None if pd.isna(v) else float(v)

        l1[i] = single_site_wt_ddg(
            r.substitution[0], r.substitution[-1],
            val(fr.pka_wt_propka), val(fr.pka_mt_propka), ph_ref, ph)
        l2[i] = single_site_wt_ddg(
            r.substitution[0], r.substitution[-1],
            val(fr.pka_wt_kaml), val(fr.pka_mt_kaml), ph_ref, ph)
    cohort["L1_PROPKA3"] = l1
    cohort["L2_KaML"] = l2

    # ---- L3 FoldX -----------------------------------------------------------
    fx, extra_rows = load_foldx(root, up / "02_cohort" / "foldx_v66m", args.foldx_extra)
    fx_pred, fx_cov = build_foldx_predictions(cohort, fx)
    l3 = np.full(len(cohort), np.nan)
    fx_src = []
    for i, r in enumerate(cohort.itertuples()):
        ph_ref = round(float(r.ph_ref), 2)
        ph = round(float(r.ph), 2)
        v_ref, _ = fx_pred[(r.pdb, r.substitution, ph_ref)]
        v, src = fx_pred[(r.pdb, r.substitution, ph)]
        fx_src.append(src)
        if np.isfinite(v_ref) and np.isfinite(v):
            l3[i] = v - v_ref
    cohort["L3_FoldX"] = l3
    cohort["L3_FoldX_source"] = fx_src
    fx_cov.to_csv(outdir / "exp2_foldx_coverage.tsv", sep="\t", index=False)

    # ---- L4 rigid PypKa -----------------------------------------------------
    pypka_rigid = load_pypka(rigid_path)
    for label, eps in (("L4a_PypKa_eps4", 4.0), ("L4b_PypKa_eps10", 10.0)):
        arr = np.full(len(cohort), np.nan)
        for i, r in enumerate(cohort.itertuples()):
            mrec = pypka_rigid.get((f"{r.pdb}_{r.substitution}", eps))
            wrec = pypka_rigid.get((f"WT_{r.pdb}", eps))
            arr[i] = pypka_wt_ddg(mrec, wrec, float(r.ph_ref), float(r.ph))
        cohort[label] = arr

    # ---- L5 Relax+PB PypKa (matched-shell WT relaxation -> repaired PypKa) --
    # RC2.1 energy-symmetry check: |E_mut - E_WT_shell| < 80 REU (45/45)
    shell_sum_path = up / "04_pyrosetta_ph" / "l5_wt_shell_relax_summary_rc21.jsonl"
    mut_sum_path = up / "04_pyrosetta_ph" / "l5_relax" / "relax_summary.jsonl"
    sym_rows = []
    if shell_sum_path.exists() and mut_sum_path.exists():
        shell_scores = {}
        for line in open(shell_sum_path):
            if line.strip():
                r = json.loads(line)
                shell_scores[r["key"]] = r.get("best_score")
        mut_scores = {}
        for line in open(mut_sum_path):
            if line.strip():
                r = json.loads(line)
                mut_scores[Path(r["pdb_out"]).name] = r.get("best_score")
        for u in cohort[["pdb", "substitution", "pos"]].drop_duplicates().itertuples():
            mkey = f"{u.pdb}_{u.substitution}_relax.pdb"
            wskey = f"WT_{u.pdb}_shell_{int(u.pos)}"
            em = mut_scores.get(mkey)
            ew = shell_scores.get(wskey)
            if em is not None and ew is not None:
                diff = abs(float(em) - float(ew))
                sym_rows.append({"pdb": u.pdb, "substitution": u.substitution, "pos": int(u.pos),
                                 "E_mut_REU": float(em), "E_wt_shell_REU": float(ew), "abs_diff_REU": diff})
        sym_df = pd.DataFrame(sym_rows)
        sym_df.to_csv(outdir / "exp2_l5_energy_symmetry.tsv", sep="\t", index=False)
        if len(sym_df) == 45:
            bad = sym_df[sym_df["abs_diff_REU"] >= 80.0]
            if len(bad):
                raise AssertionError(f"RC2.1 energy symmetry failed (>=80 REU) for {len(bad)} mutations: "
                                     + ", ".join(f"{r.substitution}={r.abs_diff_REU:.1f}" for r in bad.itertuples()))
            print(f"RC2.1 L5 energy symmetry PASS: max |E_mut - E_WT_shell| = {sym_df['abs_diff_REU'].max():.2f} REU")
        else:
            print(f"WARNING: energy symmetry rows={len(sym_df)} (expected 45)")

    pypka_relax = load_pypka(relaxed_path)
    for label, eps in (("L5a_RelaxPB_eps4", 4.0), ("L5b_RelaxPB_eps10", 10.0)):
        arr = np.full(len(cohort), np.nan)
        for i, r in enumerate(cohort.itertuples()):
            mrec = pypka_relax.get((f"{r.pdb}_{r.substitution}", eps))
            wrec = pypka_relax.get((f"WT_{r.pdb}_shell_{int(r.pos)}", eps))
            arr[i] = pypka_wt_ddg(mrec, wrec, float(r.ph_ref), float(r.ph))
        cohort[label] = arr

    out_cols = [
        "stratum", "uniprot", "pdb", "chain", "pos", "substitution", "method",
        "ph", "ph_ref", "is_ref", "y_exp", "y_ref", "exp_delta", "tmp_pred",
        "wt_rsa", "burial_class",
        "L0_UnfoldedNull", "L1_PROPKA3", "L2_KaML", "L3_FoldX", "L3_FoldX_source",
        "L4a_PypKa_eps4", "L4b_PypKa_eps10",
        "L5a_RelaxPB_eps4", "L5b_RelaxPB_eps10",
    ]
    cohort[out_cols].to_csv(outdir / "exp2_predictions_all_tiers.tsv", sep="\t", index=False)
    print(f"Wrote point-level predictions: {len(cohort)} rows, tiers={len(TIERS)}")

    # ---- group definitions --------------------------------------------------
    def group_mask(name):
        if name == "Pooled_All":
            return np.ones(len(cohort), dtype=bool)
        if name == "Pooled_Buried":
            return (cohort["stratum"] != "CTRL") & (cohort["burial_class"] == "buried")
        if name == "Pooled_Exposed":
            return (cohort["stratum"] != "CTRL") & (cohort["burial_class"] == "exposed")
        if name == "Pooled_CTRL":
            return cohort["stratum"] == "CTRL"
        if name.startswith("SNase_"):
            base = cohort["pdb"] == "1A2T"
        elif name.startswith("T4L_"):
            base = cohort["pdb"] == "107L"
        else:
            raise ValueError(name)
        if name.endswith("_All"):
            return base & (cohort["stratum"] != "CTRL")
        if name.endswith("_Buried"):
            return base & (cohort["stratum"] != "CTRL") & (cohort["burial_class"] == "buried")
        if name.endswith("_Exposed"):
            return base & (cohort["stratum"] != "CTRL") & (cohort["burial_class"] == "exposed")
        if name.endswith("_CTRL"):
            return base & (cohort["stratum"] == "CTRL")
        raise ValueError(name)

    groups = [
        "Pooled_All", "Pooled_Buried", "Pooled_Exposed", "Pooled_CTRL",
        "SNase_All", "SNase_Buried", "SNase_Exposed", "SNase_CTRL",
        "T4L_All", "T4L_Buried", "T4L_Exposed", "T4L_CTRL",
    ]

    def _core_metrics(x, y):
        rho = np.nan
        if len(x) >= 3 and np.std(x) > 0 and np.std(y) > 0:
            rho = float(spearmanr(x, y).statistic)
        pr = np.nan
        if len(x) >= 3 and np.std(x) > 0 and np.std(y) > 0:
            pr = float(pearsonr(x, y).statistic)
        beta1 = beta0 = r2 = np.nan
        if len(x) >= 2 and np.var(x) > 0:
            beta1, beta0 = np.polyfit(x, y, 1)
            yhat = beta0 + beta1 * x
            ss_res = float(np.sum((y - yhat) ** 2))
            ss_tot = float(np.sum((y - np.mean(y)) ** 2))
            r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
        rmse = float(np.sqrt(np.mean((y - x) ** 2))) if len(x) else np.nan
        mae = float(np.mean(np.abs(y - x))) if len(x) else np.nan
        return rho, pr, beta1, beta0, r2, rmse, mae

    def metrics(df, pred_col):
        finite = np.isfinite(df[pred_col].astype(float)) & np.isfinite(df["exp_delta"].astype(float))
        sub_all = df[finite]
        sub = sub_all[~sub_all["is_ref"].astype(bool)]
        if len(sub) == 0:
            return None
        x = sub["exp_delta"].to_numpy(float)
        y = sub[pred_col].to_numpy(float)
        rho, pr, beta1, beta0, r2, rmse, mae = _core_metrics(x, y)
        per = []
        for (pdb, mut), g in sub.groupby(["pdb", "substitution"]):
            d = g[pred_col].to_numpy(float) - g["exp_delta"].to_numpy(float)
            if len(d):
                per.append((float(np.sqrt(np.mean(d ** 2))), float(np.mean(np.abs(d)))))
        per = np.array(per) if per else np.empty((0, 2))
        # incl-ref sensitivity
        xa = sub_all["exp_delta"].to_numpy(float)
        ya = sub_all[pred_col].to_numpy(float)
        rho_a, pr_a, beta1_a, beta0_a, r2_a, rmse_a, mae_a = _core_metrics(xa, ya)
        return {
            "n_mutations": int(sub[["pdb", "substitution"]].drop_duplicates().shape[0]),
            "n_points": int(len(sub)),
            "n_points_incl_ref": int(len(sub_all)),
            "spearman_rho": rho,
            "pearson_r": pr,
            "beta1": float(beta1) if np.isfinite(beta1) else np.nan,
            "beta0": float(beta0) if np.isfinite(beta0) else np.nan,
            "compression_C": (1.0 / float(beta1)) if (np.isfinite(beta1) and beta1 > 0) else np.nan,
            "r2": float(r2) if np.isfinite(r2) else np.nan,
            "RMSE": rmse,
            "MAE": mae,
            "median_mut_RMSE": float(np.median(per[:, 0])) if len(per) else np.nan,
            "mean_mut_RMSE": float(np.mean(per[:, 0])) if len(per) else np.nan,
            "median_mut_MAE": float(np.median(per[:, 1])) if len(per) else np.nan,
            "mean_mut_MAE": float(np.mean(per[:, 1])) if len(per) else np.nan,
            "spearman_rho_incl_ref": rho_a,
            "pearson_r_incl_ref": pr_a,
            "beta1_incl_ref": float(beta1_a) if np.isfinite(beta1_a) else np.nan,
            "beta0_incl_ref": float(beta0_a) if np.isfinite(beta0_a) else np.nan,
            "compression_C_incl_ref": (1.0 / float(beta1_a)) if (np.isfinite(beta1_a) and beta1_a > 0) else np.nan,
            "r2_incl_ref": float(r2_a) if np.isfinite(r2_a) else np.nan,
            "RMSE_incl_ref": rmse_a,
            "MAE_incl_ref": mae_a,
        }

    def bootstrap_metrics(sub, pred_col, point_beta1, B, seed=20261219):
        """Protein-stratified mutation-cluster bootstrap (non-reference points)."""
        finite = np.isfinite(sub[pred_col].astype(float)) & np.isfinite(sub["exp_delta"].astype(float))
        sub = sub[finite & (~sub["is_ref"].astype(bool))].copy()
        if len(sub) == 0:
            return {}
        clusters = []
        for (pdb, mut), g in sub.groupby(["pdb", "substitution"]):
            clusters.append({
                "pdb": pdb, "mut": mut,
                "x": g["exp_delta"].to_numpy(float),
                "y": g[pred_col].to_numpy(float),
            })
        if len(clusters) < 2:
            return {}
        by_pdb = defaultdict(list)
        for cl in clusters:
            by_pdb[cl["pdb"]].append(cl)
        pdbs = sorted(by_pdb)
        rng = np.random.default_rng(seed)
        draws = defaultdict(list)
        b1_draws = []
        for _ in range(B):
            xs, ys = [], []
            for p in pdbs:
                clist = by_pdb[p]
                idxs = rng.integers(0, len(clist), size=len(clist))
                for j in idxs:
                    xs.append(clist[j]["x"])
                    ys.append(clist[j]["y"])
            x = np.concatenate(xs)
            y = np.concatenate(ys)
            rho, pr, beta1, _, _, rmse, mae = _core_metrics(x, y)
            if np.isfinite(rho):
                draws["spearman_rho"].append(rho)
            if np.isfinite(pr):
                draws["pearson_r"].append(pr)
            if np.isfinite(beta1):
                draws["beta1"].append(beta1)
                b1_draws.append(float(beta1))
            draws["RMSE"].append(rmse)
            draws["MAE"].append(mae)
        out = {}
        for k, v in draws.items():
            if len(v) >= 10:
                out[f"{k}_ci_lo"] = float(np.percentile(v, 2.5))
                out[f"{k}_ci_hi"] = float(np.percentile(v, 97.5))
            else:
                out[f"{k}_ci_lo"] = np.nan
                out[f"{k}_ci_hi"] = np.nan
        # RC2 compression-C CI hygiene: no absurd positive CI when beta1 <= 0
        if len(b1_draws) >= 10:
            neg_frac = float(np.mean(np.asarray(b1_draws) <= 0.0))
            if (not np.isfinite(point_beta1)) or point_beta1 <= 0.0 or neg_frac > 0.05:
                c_lo = c_hi = np.nan
            else:
                pos_c = [1.0 / b for b in b1_draws if b > 0.0]
                if len(pos_c) >= 10:
                    c_lo, c_hi = float(np.percentile(pos_c, 2.5)), float(np.percentile(pos_c, 97.5))
                else:
                    c_lo = c_hi = np.nan
        else:
            c_lo = c_hi = np.nan
        out["compression_C_ci_lo"] = c_lo
        out["compression_C_ci_hi"] = c_hi
        out["C_ci_lo"] = c_lo
        out["C_ci_hi"] = c_hi
        return out

    # ---- summary table ------------------------------------------------------
    summary_rows = []
    cache = {}
    for gname in groups:
        mask = group_mask(gname)
        gdf = cohort[mask].copy()
        if len(gdf) == 0:
            continue
        for tier in TIERS:
            m = metrics(gdf, tier)
            if m is None:
                continue
            ci = bootstrap_metrics(gdf, tier, m.get("beta1", np.nan), args.boot)
            row = {"group": gname, "tier": tier, **m, **ci}
            summary_rows.append(row)
            cache[(gname, tier)] = m
        print(f"Summary {gname}: done")
    summ = pd.DataFrame(summary_rows)
    summ.to_csv(outdir / "exp2_five_tier_summary.tsv", sep="\t", index=False)
    print(f"Wrote summary: {len(summ)} rows")

    # ---- paired Wilcoxon + per-group BH-FDR --------------------------------
    def bh_fdr(pvals):
        p = np.asarray(pvals, float)
        q = np.full_like(p, np.nan)
        ok = np.isfinite(p)
        if ok.sum() == 0:
            return q
        pp = p[ok]
        order = np.argsort(pp)
        ranked = pp[order]
        m = len(ranked)
        qs = ranked * m / np.arange(1, m + 1)
        qs = np.minimum.accumulate(qs[::-1])[::-1]
        qs = np.clip(qs, 0, 1)
        tmp = np.empty_like(qs)
        tmp[order] = qs
        q[ok] = tmp
        return q

    pair_rows = []
    for gname in groups:
        mask = group_mask(gname)
        gdf = cohort[mask].copy()
        gdf = gdf[~gdf["is_ref"].astype(bool)].copy()
        if len(gdf) == 0:
            continue
        for i, ta in enumerate(TIERS):
            for tb in TIERS[i + 1:]:
                ma = gdf[np.isfinite(gdf[ta].astype(float))]
                mb = gdf[np.isfinite(gdf[tb].astype(float))]
                keys = set(zip(ma["pdb"], ma["substitution"])) & set(zip(mb["pdb"], mb["substitution"]))
                if len(keys) < 3:
                    continue
                ra, rae, rb, rbe = [], [], [], []
                for key in sorted(keys):
                    ga = ma[(ma["pdb"] == key[0]) & (ma["substitution"] == key[1])]
                    gb = mb[(mb["pdb"] == key[0]) & (mb["substitution"] == key[1])]
                    da = ga[ta].to_numpy(float) - ga["exp_delta"].to_numpy(float)
                    db = gb[tb].to_numpy(float) - gb["exp_delta"].to_numpy(float)
                    ra.append(float(np.sqrt(np.mean(da ** 2))))
                    rae.append(float(np.mean(np.abs(da))))
                    rb.append(float(np.sqrt(np.mean(db ** 2))))
                    rbe.append(float(np.mean(np.abs(db))))
                ra, rae, rb, rbe = map(np.asarray, (ra, rae, rb, rbe))
                diff = ra - rb
                diff_mae = rae - rbe

                def wp(d):
                    if len(d) < 3:
                        return np.nan
                    if np.allclose(d, 0):
                        return 1.0
                    try:
                        return float(wilcoxon(d, alternative="two-sided", zero_method="wilcox").pvalue)
                    except Exception as exc:
                        print(f"[WARN] wilcoxon failed for {ta} vs {tb} ({gname}): {exc}", file=sys.stderr)
                        return np.nan

                pair_rows.append({
                    "group": gname, "tier_A": ta, "tier_B": tb,
                    "n_mutations": int(len(keys)),
                    "median_RMSE_A": float(np.median(ra)),
                    "median_RMSE_B": float(np.median(rb)),
                    "median_RMSE_diff_A_minus_B": float(np.median(diff)),
                    "p_wilcoxon_RMSE": wp(diff),
                    "median_MAE_A": float(np.median(rae)),
                    "median_MAE_B": float(np.median(rbe)),
                    "median_MAE_diff_A_minus_B": float(np.median(diff_mae)),
                    "p_wilcoxon_MAE": wp(diff_mae),
                })
    pw = pd.DataFrame(pair_rows)
    if len(pw):
        pw["q_BH_RMSE"] = np.nan
        pw["q_BH_MAE"] = np.nan
        for grp, gdf in pw.groupby("group"):
            pw.loc[gdf.index, "q_BH_RMSE"] = bh_fdr(gdf["p_wilcoxon_RMSE"].to_numpy())
            pw.loc[gdf.index, "q_BH_MAE"] = bh_fdr(gdf["p_wilcoxon_MAE"].to_numpy())
        pw["q_BH_scope"] = "within_group"
    pw.to_csv(outdir / "exp2_tier_pairwise_wilcoxon.tsv", sep="\t", index=False)
    print(f"Wrote pairwise tests: {len(pw)} rows (per-group BH-FDR)")

    # ---- Win-Win decision tree ---------------------------------------------
    def getm(group, tier):
        return cache.get((group, tier), {})

    def safe(d, k):
        v = d.get(k, np.nan)
        return None if (v is None or not np.isfinite(v)) else float(v)

    dec = {
        "primary_group": "Pooled_Buried",
        "primary_metric_scope": "non-ref points (is_ref == False), matching RC2",
        "group_definition": "non-CTRL mutations with wt_rsa < 0.20; SNase and T4L combined",
        "metrics": {},
        "thresholds": {
            "case_A_rho_gain_over_L3": 0.15,
            "case_A_compression_target_lo": 1.0,
            "case_A_compression_target_hi": 3.0,
            "poor_rho": 0.25,
            "poor_compression_C": 4.0,
            "case_B1_rho_gain": 0.12,
            "case_B1_mae_reduction": 0.20,
            "case_C_eps4_beta1_gt": 1.3,
            "case_C_eps10_beta1_range": [0.7, 1.3],
        },
    }
    for tier in TIERS:
        m = getm("Pooled_Buried", tier)
        dec["metrics"][tier] = {
            "rho": safe(m, "spearman_rho"),
            "pearson_r": safe(m, "pearson_r"),
            "beta1": safe(m, "beta1"),
            "compression_C": safe(m, "compression_C"),
            "MAE": safe(m, "MAE"),
            "RMSE": safe(m, "RMSE"),
            "rho_incl_ref": safe(m, "spearman_rho_incl_ref"),
            "beta1_incl_ref": safe(m, "beta1_incl_ref"),
            "n_mutations": m.get("n_mutations"),
            "n_points": m.get("n_points"),
        }
    mb = dec["metrics"]
    r3 = mb["L3_FoldX"]["rho"]
    results = {}
    case_a_tiers = []
    for t in ("L4a_PypKa_eps4", "L4b_PypKa_eps10", "L5a_RelaxPB_eps4", "L5b_RelaxPB_eps10"):
        r = mb[t]["rho"]
        c = mb[t]["compression_C"]
        gain = (r - r3) if (r is not None and r3 is not None) else None
        ok = (gain is not None and gain >= 0.15 and c is not None and 1.0 <= c <= 3.0)
        if ok:
            case_a_tiers.append(t)
        dec[f"case_A_{t}"] = {"rho_gain_over_L3": gain, "compression_C": c, "passes": bool(ok)}
    results["Case_A"] = bool(case_a_tiers)
    results["Case_A_tiers"] = case_a_tiers

    def poor(t):
        m = mb[t]
        r, c = m["rho"], m["compression_C"]
        weak = (r is not None and r < 0.25)
        comp = (c is not None and c > 4.0)
        return bool(weak or comp)

    l5b_rho = mb["L5b_RelaxPB_eps10"]["rho"]
    l5a_rho = mb["L5a_RelaxPB_eps4"]["rho"]
    l5b_mae = mb["L5b_RelaxPB_eps10"]["MAE"]
    l5a_mae = mb["L5a_RelaxPB_eps4"]["MAE"]
    rho_gain_l5b = (l5b_rho - l5a_rho) if (l5b_rho is not None and l5a_rho is not None) else None
    mae_cut_l5b = ((l5a_mae - l5b_mae) / l5a_mae) if (l5b_mae is not None and l5a_mae not in (None, 0)) else None
    static_poor = all(poor(t) for t in ("L4a_PypKa_eps4", "L4b_PypKa_eps10", "L5a_RelaxPB_eps4"))
    results["Case_B1"] = bool(
        static_poor and (
            (rho_gain_l5b is not None and rho_gain_l5b >= 0.12) or
            (mae_cut_l5b is not None and mae_cut_l5b >= 0.20)
        )
    )
    results["Case_B2"] = bool(
        poor("L4a_PypKa_eps4") and poor("L4b_PypKa_eps10") and poor("L5b_RelaxPB_eps10")
    )
    results["Case_C"] = bool(
        mb["L4a_PypKa_eps4"]["beta1"] is not None and mb["L4a_PypKa_eps4"]["beta1"] > 1.3
        and mb["L4b_PypKa_eps10"]["beta1"] is not None
        and 0.7 <= mb["L4b_PypKa_eps10"]["beta1"] <= 1.3
    )
    dec["case_B1_details"] = {
        "static_poor_all": bool(static_poor),
        "rho_gain_L5b_over_L5a": rho_gain_l5b,
        "mae_reduction_L5b_over_L5a": mae_cut_l5b,
    }
    dec["case_B2_details"] = {
        "poor_L4a": poor("L4a_PypKa_eps4"),
        "poor_L4b": poor("L4b_PypKa_eps10"),
        "poor_L5b": poor("L5b_RelaxPB_eps10"),
    }
    dec["case_C_details"] = {
        "beta1_L4a_eps4": mb["L4a_PypKa_eps4"]["beta1"],
        "beta1_L4b_eps10": mb["L4b_PypKa_eps10"]["beta1"],
    }
    dec["triggered_cases"] = results
    (outdir / "exp2_winwin_decision.json").write_text(json.dumps(dec, indent=2))
    print("Win-Win triggers:", json.dumps(results))


if __name__ == "__main__":
    main()
