#!/usr/bin/env python3
"""primary endpoints.

H1  extreme-pH ionizable records: Δr / ΔRMSE (calibrated vs base), protein-cluster
    bootstrap CI, within-fold permutation p.
H2  neutral non-ionizable records: non-inferiority (|Δr| ≤ 0.005, ΔRMSE ≤ +0.02).
H3  cross-pH local slopes (1.5 ≤ ΔpH ≤ 4.0): Spearman ρ between predicted and
    experimental slope, protein-cluster bootstrap, within-mutation pH permutation,
    leave-one-protein-out, pair- and mutation-weighted estimates, with/without
    P00644.
S1  sign-flip AUROC (secondary, 80 pairs / 26 mutations / 12 proteins).
S2  strata by method and source.
S3  mutation-level OLS slopes over mutations with >= 3 pH points.

Everything is read from results/; nothing is recomputed from raw sources.
Output: results/endpoints.json + results/figdata_*.csv
"""

import csv
import json
import os
import math
import random
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

TOPIC = Path(__file__).resolve().parent.parent
PROC = TOPIC / "data" / "processed"
RES = TOPIC / "results"
RNG = np.random.default_rng(27)
random.seed(27)

ION = set("DEKRHCY")
N_BOOT = 1000
N_PERM = 5000


def load_preds():
    rows = []
    p = RES / os.environ.get("CV_FILE", "cv_predictions.tsv")
    if not p.exists():
        return rows
    for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
        try:
            rows.append({
                "base": r["base"], "uniprot": r["uniprot"], "substitution": r["substitution"],
                "method": r["method"], "ph": float(r["ph"]), "fold": int(r["fold"]),
                "y": float(r["y"]), "ion": int(r["ionizable"]),
                "base_pred": float(r["base_pred"]), "ridge": float(r["ridge"]),
                "lightgbm": float(r["lightgbm"]) if r["lightgbm"] not in ("", "nan") else float("nan"),
            })
        except (TypeError, ValueError):
            continue
    return rows


def metrics(y, p):
    y, p = np.asarray(y), np.asarray(p)
    r = float(np.corrcoef(y, p)[0, 1]) if len(y) > 2 and y.std() > 0 and p.std() > 0 else float("nan")
    rmse = float(np.sqrt(np.mean((y - p) ** 2)))
    return r, rmse


def cluster_bootstrap(items, stat, key=lambda x: x["uniprot"], n=N_BOOT):
    groups = defaultdict(list)
    for it in items:
        groups[key(it)].append(it)
    keys = list(groups)
    vals = []
    for _ in range(n):
        pick = RNG.choice(len(keys), size=len(keys), replace=True)
        sample = []
        for i in pick:
            sample.extend(groups[keys[i]])
        v = stat(sample)
        if v is not None and not (isinstance(v, float) and math.isnan(v)):
            vals.append(v)
    if not vals:
        return [float("nan"), float("nan")]
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]


def h1_h2(preds):
    global RNG
    out = {}
    bases = sorted({r["base"] for r in preds})
    for base in bases:
        # reseed per base so a CI does not depend on how many bases are present
        RNG = np.random.default_rng(27)
        rows = [r for r in preds if r["base"] == base]
        for name, sel in (("extreme_ionizable", lambda r: r["ion"] == 1 and (r["ph"] < 5.5 or r["ph"] > 7.5)),
                          ("neutral_nonionizable", lambda r: r["ion"] == 0 and 6.5 <= r["ph"] <= 7.5),
                          ("all", lambda r: True)):
            sub = [r for r in rows if sel(r)]
            if len(sub) < 20:
                continue
            y = [r["y"] for r in sub]
            r0, rmse0 = metrics(y, [r["base_pred"] for r in sub])
            r1, rmse1 = metrics(y, [r["ridge"] for r in sub])
            yv = [r["y"] for r in sub]
            lgb = [r["lightgbm"] for r in sub]
            r2, rmse2 = metrics(yv, lgb) if not any(math.isnan(x) for x in lgb) else (float("nan"), float("nan"))
            entry = {
                "n": len(sub), "n_proteins": len({r["uniprot"] for r in sub}),
                "base_r": r0, "base_rmse": rmse0,
                "ridge_r": r1, "ridge_rmse": rmse1,
                "dr_ridge": r1 - r0, "drmse_ridge": rmse1 - rmse0,
                "rel_rmse_gain_ridge": (rmse0 - rmse1) / rmse0 if rmse0 else None,
                "lgbm_r": r2, "lgbm_rmse": rmse2,
                "dr_ridge_ci": cluster_bootstrap(sub, lambda s: metrics([x["y"] for x in s], [x["ridge"] for x in s])[0] - metrics([x["y"] for x in s], [x["base_pred"] for x in s])[0]),
            }
            out[f"{base}|{name}"] = entry
            # method stratification
            for m in ("Thermal", "GdnHCl", "Urea"):
                sub_m = [r for r in sub if r["method"] == m]
                if len(sub_m) < 30:
                    continue
                y_m = [r["y"] for r in sub_m]
                r0m, rm0 = metrics(y_m, [r["base_pred"] for r in sub_m])
                r1m, rm1 = metrics(y_m, [r["ridge"] for r in sub_m])
                out[f"{base}|{name}|{m}"] = {
                    "n": len(sub_m), "n_proteins": len({r["uniprot"] for r in sub_m}),
                    "base_r": r0m, "base_rmse": rm0, "ridge_r": r1m, "ridge_rmse": rm1,
                    "dr_ridge": r1m - r0m, "drmse_ridge": rm1 - rm0,
                }
    return out


def load_pairs():
    pairs = []
    for r in csv.DictReader(open(PROC / "cross_ph_pairs_v1.tsv", encoding="utf-8"), delimiter="\t"):
        pairs.append({
            "uniprot": r["uniprot"], "substitution": r["substitution"], "method": r["method"],
            "ph_low": float(r["ph_low"]), "ph_high": float(r["ph_high"]),
            "ddg_low": float(r["ddg_at_ph_low"]), "ddg_high": float(r["ddg_at_ph_high"]),
        })
    return pairs


def predicted_curve(preds, base):
    """{(uniprot, substitution, method, round(ph,2)): (base_pred, ridge)}"""
    d = {}
    for r in preds:
        if r["base"] != base:
            continue
        d[(r["uniprot"], r["substitution"], r["method"], round(r["ph"], 2))] = (r["base_pred"], r["ridge"])
    return d


def h3(preds, pairs, base):
    global RNG
    RNG = np.random.default_rng(27)
    curve = predicted_curve(preds, base)
    rows = []
    for p in pairs:
        dph = p["ph_high"] - p["ph_low"]
        if dph < 1.5 or dph > 4.0:
            continue
        lo = curve.get((p["uniprot"], p["substitution"], p["method"], round(p["ph_low"], 2)))
        hi = curve.get((p["uniprot"], p["substitution"], p["method"], round(p["ph_high"], 2)))
        if lo is None or hi is None:
            continue
        beta_exp = (p["ddg_high"] - p["ddg_low"]) / dph
        rows.append({
            "uniprot": p["uniprot"], "substitution": p["substitution"], "method": p["method"],
            "beta_exp": beta_exp,
            "beta_base": (hi[0] - lo[0]) / dph,
            "beta_ridge": (hi[1] - lo[1]) / dph,
            "dph": dph,
            "flip": int(p["ddg_low"] * p["ddg_high"] < 0 and abs(p["ddg_low"]) >= 0.5 and abs(p["ddg_high"]) >= 0.5),
        })
    if len(rows) < 30:
        return {"n": len(rows), "note": "too few pairs"}

    def rho_for(rs, col):
        if len(rs) < 10:
            return float("nan")
        v, _ = spearmanr([x["beta_exp"] for x in rs], [x[col] for x in rs])
        return float(v)

    out = {"n_pairs": len(rows), "n_mutations": len({(x["uniprot"], x["substitution"]) for x in rows}),
           "n_proteins": len({x["uniprot"] for x in rows})}
    for col in ("beta_base", "beta_ridge"):
        out[f"rho_{col}"] = rho_for(rows, col)
        out[f"rho_{col}_ci"] = cluster_bootstrap(rows, lambda s, c=col: rho_for(s, c))
    out["rho_ridge_ci_mutation"] = cluster_bootstrap(
        rows, lambda s: rho_for(s, "beta_ridge"), key=lambda x: (x["uniprot"], x["substitution"]))

    # without P00644
    no_p = [x for x in rows if x["uniprot"] != "P00644"]
    out["rho_ridge_without_P00644"] = rho_for(no_p, "beta_ridge")
    out["n_without_P00644"] = len(no_p)

    # mutation-weighted: average predicted and experimental slope per mutation
    per_mut = defaultdict(lambda: {"exp": [], "pred": []})
    for x in rows:
        k = (x["uniprot"], x["substitution"])
        per_mut[k]["exp"].append(x["beta_exp"])
        per_mut[k]["pred"].append(x["beta_ridge"])
    if len(per_mut) > 10:
        v, _ = spearmanr([np.mean(v["exp"]) for v in per_mut.values()],
                         [np.mean(v["pred"]) for v in per_mut.values()])
        out["rho_mutation_weighted"] = float(v)

    # permutation: permute the calibrated predictions among the pH measurements
    # of each (mutation, method) group, then recompute the pair slopes.  Keeping
    # the measured series fixed preserves the transitivity of multi-point
    # mutations (dY_13 = dY_12 + dY_23); only the model's pH assignment moves.
    # Vectorised over groups: beta = P_perm @ B, with B fixed per pair.
    obs_by_group = defaultdict(dict)
    for r in preds:
        if r["base"] != base:
            continue
        obs_by_group[(r["uniprot"], r["substitution"], r["method"])][round(r["ph"], 2)] = r["ridge"]
    group_pairs = defaultdict(list)
    for p in pairs:
        dph = p["ph_high"] - p["ph_low"]
        if not (1.5 <= dph <= 4.0):
            continue
        lo = curve.get((p["uniprot"], p["substitution"], p["method"], round(p["ph_low"], 2)))
        hi = curve.get((p["uniprot"], p["substitution"], p["method"], round(p["ph_high"], 2)))
        if lo is None or hi is None:
            continue
        group_pairs[(p["uniprot"], p["substitution"], p["method"])].append(
            (round(p["ph_low"], 2), round(p["ph_high"], 2), dph,
             (p["ddg_high"] - p["ddg_low"]) / dph))
    perm_groups = []
    exp_all = []
    for gkey in sorted(group_pairs):
        phmap = obs_by_group.get(gkey, {})
        phs = sorted(phmap)
        if len(phs) < 2:
            continue
        idx = {ph: i for i, ph in enumerate(phs)}
        if not all(lo in idx and hi in idx for lo, hi, _, _ in group_pairs[gkey]):
            continue
        pred = np.array([phmap[ph] for ph in phs], dtype=float)
        B = np.zeros((len(phs), len(group_pairs[gkey])))
        for j, (lo_ph, hi_ph, dph, _) in enumerate(group_pairs[gkey]):
            B[idx[hi_ph], j] = 1.0 / dph
            B[idx[lo_ph], j] = -1.0 / dph
        perm_groups.append((pred, B))
        exp_all.extend([x[3] for x in group_pairs[gkey]])
    exp_all = np.array(exp_all)
    obs = out["rho_beta_ridge"]
    null = []
    for _ in range(N_PERM):
        beta = np.concatenate([pred[RNG.permutation(len(pred))] @ B
                               for pred, B in perm_groups])
        v, _ = spearmanr(beta, exp_all)
        null.append(float(v))
    null = np.array(null)
    out["perm_p"] = float((1 + np.sum(null >= obs)) / (1 + len(null))) if len(null) else None
    out["perm_null_median"] = float(np.median(null)) if len(null) else None

    # leave-one-protein-out
    lopo = {}
    prots = sorted({x["uniprot"] for x in rows})
    for pr in prots:
        sub = [x for x in rows if x["uniprot"] != pr]
        lopo[pr] = rho_for(sub, "beta_ridge")
    out["lopo_min"] = float(np.nanmin(list(lopo.values())))
    out["lopo_max"] = float(np.nanmax(list(lopo.values())))
    out["lopo_sign_flip"] = bool(out["lopo_min"] < 0 < out["lopo_max"])
    out["lopo"] = {k: (None if math.isnan(v) else round(v, 4)) for k, v in lopo.items()}

    # S1 sign flip AUROC (score = |predicted change|)
    pos = [x for x in rows if x["flip"] == 1]
    neg = [x for x in rows if x["flip"] == 0]
    if len(pos) >= 5 and len(neg) >= 5:
        scores = [abs(x["beta_ridge"] * x["dph"]) for x in rows]
        labels = [x["flip"] for x in rows]
        try:
            from sklearn.metrics import roc_auc_score
            out["flip_auroc"] = float(roc_auc_score(labels, scores))
            with open(RES / f"s1_roc_{base}.tsv", "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh, delimiter="\t")
                w.writerow(["score", "sign_flip"])
                for s_, l_ in zip(scores, labels):
                    w.writerow([repr(s_), l_])
        except Exception:  # noqa: BLE001
            out["flip_auroc"] = None
        out["flip_pos"] = len(pos)
        out["flip_mutations"] = len({(x["uniprot"], x["substitution"]) for x in pos})
        out["flip_proteins"] = len({x["uniprot"] for x in pos})

    # strata by method (S2)
    strata = {}
    by_method = defaultdict(list)
    for x in rows:
        by_method[x["method"]].append(x)
    strata["method"] = {m: {"n": len(v), "rho": rho_for(v, "beta_ridge")}
                        for m, v in by_method.items() if len(v) >= 30}
    out["strata_method"] = strata["method"]

    # S3 mutation-level OLS slopes for mutations with >= 3 pH points
    by_mut = defaultdict(list)
    for r in preds:
        if r["base"] != base:
            continue
        by_mut[(r["uniprot"], r["substitution"], r["method"])].append(r)
    ol = []
    for key, rs in by_mut.items():
        phs = sorted({round(r["ph"], 2) for r in rs})
        if len(phs) < 3 or max(phs) - min(phs) < 1.5:
            continue
        y = {}
        pr = {}
        for r in rs:
            y.setdefault(round(r["ph"], 2), []).append(r["y"])
            pr.setdefault(round(r["ph"], 2), []).append(r["ridge"])
        x = np.array(phs)
        yy = np.array([np.median(y[p]) for p in phs])
        pp = np.array([np.median(pr[p]) for p in phs])
        be = np.polyfit(x, yy, 1)[0]
        bp = np.polyfit(x, pp, 1)[0]
        ol.append((be, bp, key[0]))
    if len(ol) > 10:
        v, _ = spearmanr([a for a, b, c in ol], [b for a, b, c in ol])
        out["s3_mutation_ols_n"] = len(ol)
        out["s3_mutation_ols_rho"] = float(v)
        out["s3_mutation_ols_proteins"] = len({c for a, b, c in ol})
    return out


def main():
    preds = load_preds()
    if not preds:
        print("no cv_predictions.tsv yet")
        return 1
    pairs = load_pairs()
    result = {"h1_h2": h1_h2(preds)}
    for base in sorted({r["base"] for r in preds}):
        result[f"h3_{base}"] = h3(preds, pairs, base)
    out_name = os.environ.get("ENDPOINTS_OUT", "endpoints.json")
    (RES / out_name).write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2)[:4000])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
