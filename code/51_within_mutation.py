#!/usr/bin/env python3
"""within-mutation correlation (exploratory main result).

For each mutation-method group, subtract the group mean from both the measured
ΔΔG and the calibrated prediction, leaving only the variation across pH. The
correlation of the centred values asks whether the calibrated prediction
follows the measurement as pH changes, which no residue-level offset can fake.

Reported with a protein-cluster bootstrap (1,000 resamples) and separately for
mutations measured at >= 3 pH values.

Output: results/within_mutation.json
"""

import csv
import importlib.util
import json
from pathlib import Path

import numpy as np

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
spec = importlib.util.spec_from_file_location("c33", TOPIC / "code" / "33_calibrate.py")
c33 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c33)

RNG = np.random.default_rng(27)
N_BOOT = 1000


def build_predictions(rows, base):
    usable = [r for r in rows if not (r[base] != r[base])]
    preds = []
    for fold in range(5):
        tr = [r for r in usable if r["fold"] != fold]
        te = [r for r in usable if r["fold"] == fold]
        s_tr = np.array([r[base] for r in tr]); y_tr = np.array([r["y"] for r in tr])
        A = np.vstack([np.ones_like(s_tr), s_tr]).T
        coef, *_ = np.linalg.lstsq(A, y_tr, rcond=None)
        b_tr = coef[0] + coef[1] * s_tr
        b_te = coef[0] + coef[1] * np.array([r[base] for r in te])
        X_tr = np.vstack([c33.physics_features(r, r["ph"]) for r in tr])
        X_te = np.vstack([c33.physics_features(r, r["ph"]) for r in te])
        resid = y_tr - b_tr
        best = (None, 1e9)
        for alpha in (0.01, 0.1, 1.0, 10.0, 100.0):
            p = np.zeros_like(resid)
            for f2 in range(5):
                it = np.array([r["fold"] != f2 for r in tr]); iv = ~it
                if iv.sum() == 0:
                    continue
                m = c33.fit_ridge(X_tr[it], resid[it], alpha)
                p[iv] = c33.apply_ridge(m, X_tr[iv])
            rm = float(np.sqrt(np.mean((resid - p) ** 2)))
            if rm < best[1]:
                best = (alpha, rm)
        ridge = c33.fit_ridge(X_tr, resid, best[0])
        for r, c in zip(te, b_te + c33.apply_ridge(ridge, X_te)):
            preds.append((r, c))
    return preds


def centred(preds):
    groups = {}
    for r, c in preds:
        groups.setdefault((r["uniprot"], r["substitution"], r["method"]), []).append((r["y"], c, r["ph"], r["ionizable"]))
    out = []
    for k, v in groups.items():
        if len(v) < 2:
            continue
        my = np.mean([x[0] for x in v]); mp = np.mean([x[1] for x in v])
        n_ph = len({x[2] for x in v})
        for yy, cc, ph, ion in v:
            if ion and (ph < 5.5 or ph > 7.5):
                out.append({"protein": k[0], "mut": k, "y": yy - my, "p": cc - mp, "n_ph": n_ph})
    return out


def corr(rows):
    if len(rows) < 20:
        return float("nan")
    y = np.array([r["y"] for r in rows]); p = np.array([r["p"] for r in rows])
    if y.std() == 0 or p.std() == 0:
        return float("nan")
    return float(np.corrcoef(y, p)[0, 1])


def boot(rows, key):
    groups = {}
    for r in rows:
        groups.setdefault(key(r), []).append(r)
    keys = list(groups)
    vals = []
    for _ in range(N_BOOT):
        samp = []
        for i in RNG.choice(len(keys), len(keys), replace=True):
            samp.extend(groups[keys[i]])
        v = corr(samp)
        if not np.isnan(v):
            vals.append(v)
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))] if vals else None


def main():
    rows, _ = c33.build_rows()
    out = {}
    for base in ("thermompnn", "esm_if1"):
        preds = build_predictions(rows, base)
        cen = centred(preds)
        full = {"n_obs": len(cen), "n_mutations": len({r["mut"] for r in cen}),
                "n_proteins": len({r["protein"] for r in cen}),
                "r": corr(cen), "ci_protein": boot(cen, lambda r: r["protein"]),
                "ci_mutation": boot(cen, lambda r: r["mut"]),
                "n_by_points": {str(k): sum(1 for r in cen if r["n_ph"] == k) for k in sorted({r["n_ph"] for r in cen})}}
        sub = [r for r in cen if r["n_ph"] >= 3]
        full["three_plus"] = {"n_obs": len(sub), "n_mutations": len({r["mut"] for r in sub}),
                              "r": corr(sub), "ci_protein": boot(sub, lambda r: r["protein"])}
        out[base] = full
        print(base, json.dumps({k: v for k, v in full.items() if k != "n_by_points"}), flush=True)
    (RES / "within_mutation.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
