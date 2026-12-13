#!/usr/bin/env python3
"""FoldX-difference fusion: ThermoMPNN + alpha * FoldX pH difference.

Uses existing predictions only. For each extreme-pH ionizable record with
FoldX at the measured pH and pH 7:

    prediction(alpha) = ThermoMPNN_base + alpha * [FoldX(pH) - FoldX(7)]

Evaluates H1 r for fixed alpha in {1, 3, 4}, a protein-grouped CV-fitted
alpha, and LOPO-SNase. H3 and within-mutation correlations are also reported;
for alpha > 0 they are the FoldX values because the base prediction is
pH-independent and centering removes it.

Output: results/probe_foldx_delta.json
"""

import csv, json
from pathlib import Path
from collections import defaultdict
import numpy as np

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"


def read_tsv(path):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


def corr(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 10 or a[m].std() == 0 or b[m].std() == 0:
        return float("nan")
    return float(np.corrcoef(a[m], b[m])[0, 1])


def build():
    fx = {}
    for r in read_tsv(RES / "foldx_raw_physical.tsv"):
        if r["status"] == "ok" and r["ddg"]:
            fx[(r["uniprot"], r["substitution"], round(float(r["ph"]), 2))] = float(r["ddg"])
    rows = []
    for r in read_tsv(RES / "cv_predictions.tsv"):
        if r["base"] != "thermompnn" or int(r["ionizable"]) != 1:
            continue
        ph = round(float(r["ph"]), 2)
        if not (ph < 5.5 or ph > 7.5):
            continue
        k = (r["uniprot"], r["substitution"])
        if (k[0], k[1], ph) not in fx or (k[0], k[1], 7.0) not in fx:
            continue
        rows.append({
            "uniprot": r["uniprot"], "sub": r["substitution"], "fold": int(r["fold"]),
            "y": float(r["y"]), "base": float(r["base_pred"]),
            "delta": fx[(k[0], k[1], ph)] - fx[(k[0], k[1], 7.0)],
        })
    return rows


def fit_alpha(rows):
    d = np.array([r["delta"] for r in rows]); y = np.array([r["y"] for r in rows])
    b = np.array([r["base"] for r in rows])
    den = np.sum(d * d)
    return float(np.sum(d * (y - b)) / den) if den > 0 else float("nan")


def eval_alpha(rows, alpha):
    y = np.array([r["y"] for r in rows]); p = np.array([r["base"] + alpha * r["delta"] for r in rows])
    return corr(y, p)


def main():
    rows = build()
    out = {"n": len(rows), "alpha_fixed": {}, "alpha_cv": None, "lopo": {}}
    for a in (1.0, 3.0, 4.0):
        out["alpha_fixed"][str(a)] = eval_alpha(rows, a)
    # protein-grouped CV: fit alpha on the other folds, predict held-out
    folds = sorted({r["fold"] for r in rows})
    pred = {}
    alphas = {}
    for f in folds:
        train = [r for r in rows if r["fold"] != f]
        test = [r for r in rows if r["fold"] == f]
        a = fit_alpha(train)
        alphas[f] = a
        for r in test:
            pred[(r["uniprot"], r["sub"], r["fold"], r["y"], r["base"])] = r["base"] + a * r["delta"]
    y = np.array([r["y"] for r in rows])
    p = np.array([pred[(r["uniprot"], r["sub"], r["fold"], r["y"], r["base"])] for r in rows])
    # protein-cluster bootstrap CI for the CV-fused r
    prots = np.array([r["uniprot"] for r in rows])
    uniq = np.unique(prots)
    rng = np.random.default_rng(27)
    boots = []
    for _ in range(2000):
        draw = rng.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([np.where(prots == c)[0] for c in draw])
        boots.append(corr(y[idx], p[idx]))
    boots = np.array([b for b in boots if np.isfinite(b)])
    out["alpha_cv"] = {"r": corr(y, p), "ci": [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))],
                       "alphas": alphas, "alpha_mean": float(np.mean(list(alphas.values()))),
                       "alpha_min": float(min(alphas.values())), "alpha_max": float(max(alphas.values()))}
    # LOPO SNase
    for name, keep in (("all", lambda r: True), ("without_SNase", lambda r: r["uniprot"] != "P00644")):
        sub = [r for r in rows if keep(r)]
        out["lopo"][name] = {
            "n": len(sub),
            "base_r": eval_alpha(sub, 0.0),
            "foldx_delta_r_alpha1": eval_alpha(sub, 1.0),
            "alpha_cv_r": None,
        }
        # CV within the subset, using the same fold definitions
        preds = {}
        for f in folds:
            train = [r for r in sub if r["fold"] != f]
            test = [r for r in sub if r["fold"] == f]
            if len(train) < 10 or not test:
                continue
            a = fit_alpha(train)
            for r in test:
                preds[(r["uniprot"], r["sub"], r["fold"], r["y"], r["base"])] = r["base"] + a * r["delta"]
        ys, ps = [], []
        for r in sub:
            k = (r["uniprot"], r["sub"], r["fold"], r["y"], r["base"])
            if k in preds:
                ys.append(r["y"]); ps.append(preds[k])
        out["lopo"][name]["alpha_cv_r"] = corr(ys, ps)
    (RES / "probe_foldx_delta.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    raise SystemExit(main())
