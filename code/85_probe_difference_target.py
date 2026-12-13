#!/usr/bin/env python3
"""paired-difference model: train the calibrator on within-mutation pH differences.

Instead of fitting the total residual y - base, fit pairwise differences

    y(pH2) - y(pH1)  ~  [X(pH2) - X(pH1)] . w

for pairs of pH measurements of the same mutation-method group (1.5 <= dpH <= 4).
Predictions are made out-of-fold by protein group. We report the Spearman
correlation between predicted and observed local slopes, with and without
P00644, for several Ridge penalties. This model is complementary to the primary
endpoint.

Output: results/probe_difference_target.json
"""

import importlib.util
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
CAL = TOPIC / "code" / "33_calibrate.py"


def load_cal():
    spec = importlib.util.spec_from_file_location("cal33", CAL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def fit_ridge(X, y, alpha):
    sd = X.std(axis=0)
    sd[sd == 0] = 1.0
    Z = X / sd
    A = Z.T @ Z + alpha * np.eye(Z.shape[1])
    w = np.linalg.solve(A, Z.T @ y)
    return sd, w


def main():
    cal = load_cal()
    rows, _ = cal.build_rows()
    # only ionizable mutations, with at least two pH rows per mutation-method
    groups = defaultdict(list)
    for r in rows:
        if r["ionizable"] == 1:
            groups[(r["uniprot"], r["substitution"], r["method"])].append(r)
    pairs = []
    for key, v in groups.items():
        v = sorted(v, key=lambda r: r["ph"])
        for i in range(len(v)):
            for j in range(i + 1, len(v)):
                dph = v[j]["ph"] - v[i]["ph"]
                if not (1.5 <= dph <= 4.0):
                    continue
                xi = cal.physics_features(v[i], v[i]["ph"])
                xj = cal.physics_features(v[j], v[j]["ph"])
                pairs.append({
                    "uniprot": v[i]["uniprot"], "fold": v[i]["fold"],
                    "dx": xj - xi, "dy": v[j]["y"] - v[i]["y"], "dph": dph,
                })
    out = {"n_pairs": len(pairs), "by_alpha": {}}
    for alpha in (0.1, 1.0, 10.0):
        obs, pred, prot = [], [], []
        for f in range(5):
            train = [p for p in pairs if p["fold"] != f]
            test = [p for p in pairs if p["fold"] == f]
            Xtr = np.vstack([p["dx"] for p in train])
            ytr = np.array([p["dy"] for p in train])
            sd, w = fit_ridge(Xtr, ytr, alpha)
            for p in test:
                obs.append(p["dy"] / p["dph"])
                pred.append(((p["dx"] / sd) @ w) / p["dph"])
                prot.append(p["uniprot"])
        obs = np.array(obs); pred = np.array(pred); prot = np.array(prot)
        rho = float(spearmanr(obs, pred)[0])
        mask = prot != "P00644"
        rho_wo = float(spearmanr(obs[mask], pred[mask])[0])
        rng = np.random.default_rng(27)
        uniq = np.unique(prot)
        def boot_ci(keep):
            pool = sorted(set(uniq) & set(keep))
            if len(pool) < 2:
                return [float("nan"), float("nan")]
            vals = []
            for _ in range(2000):
                draw = rng.choice(pool, size=len(pool), replace=True)
                idx = np.concatenate([np.where(prot == c)[0] for c in draw])
                if len(idx) > 10:
                    v = spearmanr(obs[idx], pred[idx])[0]
                    if np.isfinite(v): vals.append(v)
            return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]
        out["by_alpha"][str(alpha)] = {
            "n": len(obs), "rho": rho, "rho_ci": boot_ci(set(uniq)),
            "n_without_SNase": int(mask.sum()), "rho_without_SNase": rho_wo,
            "rho_without_SNase_ci": boot_ci(set(uniq) - {"P00644"}),
            "n_SNase": int((prot == "P00644").sum()),
        }
    (RES / "probe_difference_target.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    raise SystemExit(main())
