#!/usr/bin/env python3
"""compare FoldX 5.1 (native pH) with the calibrated pipeline.

Reads results/foldx_raw_physical.tsv from code/70 and computes:
  H1: r(experiment, FoldX at measured extreme pH) vs r(experiment, FoldX at pH 7)
      (delta_r_native), on the same records used for H1.
  H3: FoldX finite-difference slope between pair endpoints vs experimental slope.
  within: centred FoldX correlation on extreme-pH rows.

Output: results/foldx_compare.json
"""

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"


def corr(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 10 or a[m].std() == 0 or b[m].std() == 0:
        return float("nan")
    return float(np.corrcoef(a[m], b[m])[0, 1])


def main():
    fx = {}
    for r in csv.DictReader(open(RES / "foldx_raw_physical.tsv", encoding="utf-8"), delimiter="\t"):
        if r["status"] != "ok" or not r["ddg"]:
            continue
        fx[(r["uniprot"], r["substitution"], round(float(r["ph"]), 2))] = float(r["ddg"])

    preds = list(csv.DictReader(open(RES / "cv_predictions.tsv", encoding="utf-8"), delimiter="\t"))
    rows = [r for r in preds if r["base"] == "thermompnn" and int(r["ionizable"]) == 1
            and (float(r["ph"]) < 5.5 or float(r["ph"]) > 7.5)]
    y, f_ph, f_7, base, ridge, prot = [], [], [], [], [], []
    for r in rows:
        key = (r["uniprot"], r["substitution"])
        ph = round(float(r["ph"]), 2)
        if (key[0], key[1], ph) in fx and (key[0], key[1], 7.0) in fx:
            y.append(float(r["y"])); f_ph.append(fx[(key[0], key[1], ph)])
            f_7.append(fx[(key[0], key[1], 7.0)])
            base.append(float(r["base_pred"])); ridge.append(float(r["ridge"])); prot.append(r["uniprot"])
    delta = corr(y, f_ph) - corr(y, f_7)
    rng = np.random.default_rng(27)
    prots = np.array(prot)
    uniq = np.unique(prots)
    boots = []
    for _ in range(2000):
        draw = rng.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([np.where(prots == p)[0] for p in draw])
        boots.append(corr(np.array(y)[idx], np.array(f_ph)[idx]) - corr(np.array(y)[idx], np.array(f_7)[idx]))
    boots = np.array([b for b in boots if np.isfinite(b)])
    out = {"h1_n": len(y),
           "h1_foldx_measured_r": corr(y, f_ph),
           "h1_foldx_ph7_r": corr(y, f_7),
           "h1_delta_native": delta,
           "h1_delta_native_ci": [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))],
           "h1_delta_native_n_boot": len(boots),
           "h1_base_r": corr(y, base), "h1_ridge_r": corr(y, ridge)}

    pairs = list(csv.DictReader(open(TOPIC / "data" / "processed" / "cross_ph_pairs_v1.tsv", encoding="utf-8"), delimiter="\t"))
    be, bp = [], []
    for p in pairs:
        dph = float(p["ph_high"]) - float(p["ph_low"])
        if not (1.5 <= dph <= 4.0):
            continue
        lo = fx.get((p["uniprot"], p["substitution"], round(float(p["ph_low"]), 2)))
        hi = fx.get((p["uniprot"], p["substitution"], round(float(p["ph_high"]), 2)))
        if lo is None or hi is None:
            continue
        be.append((float(p["ddg_at_ph_high"]) - float(p["ddg_at_ph_low"])) / dph)
        bp.append((hi - lo) / dph)
    out["h3_n"] = len(be)
    if len(be) > 10:
        rho, _ = spearmanr(be, bp)
        out["h3_foldx_rho"] = float(rho)

    # within: centre per (mutation, method) on extreme rows
    groups = defaultdict(list)
    for r in rows:
        k = (r["uniprot"], r["substitution"], r["method"])
        groups[k].append(r)
    Y, P = [], []
    for k, v in groups.items():
        if len(v) < 2:
            continue
        ys = np.array([float(x["y"]) for x in v])
        fs = []
        ok = True
        for x in v:
            val = fx.get((x["uniprot"], x["substitution"], round(float(x["ph"]), 2)))
            if val is None:
                ok = False; break
            fs.append(val)
        if not ok:
            continue
        fs = np.array(fs)
        Y.extend(ys - ys.mean()); P.extend(fs - fs.mean())
    out["within_n"] = len(Y)
    out["within_foldx_r"] = corr(Y, P)

    # stratified capture of the measured pH change, by residue type
    ds = {}
    for r in csv.DictReader(open(TOPIC / "data" / "processed" / "dataset_v1.tsv", encoding="utf-8"), delimiter="\t"):
        ds[(r["uniprot"].split(";")[0], r["substitution"])] = (r["wt"], r["mt"])
    def rtype(w, m):
        s = set(w + m)
        if "H" in s: return "His"
        if "C" in s: return "Cys"
        if s & set("DE"): return "AspGlu"
        if s & set("KR"): return "LysArg"
        return "other"
    per = defaultdict(list)
    groups = defaultdict(dict)
    for r in rows:
        groups[(r["uniprot"], r["substitution"])][round(float(r["ph"]), 2)] = float(r["y"])
    for key, phs in groups.items():
        fxvals = {ph: fx.get((key[0], key[1], ph)) for ph in phs}
        if any(v is None for v in fxvals.values()) or len(phs) < 2:
            continue
        meas = max(phs.values()) - min(phs.values())
        pred = max(fxvals.values()) - min(fxvals.values())
        w, m = ds.get(key, ("?", "?"))
        per[rtype(w, m)].append((abs(meas), abs(pred)))
    out["capture_by_type"] = {}
    for t, v in per.items():
        if len(v) < 5:
            continue
        meas = np.array([x[0] for x in v]); pred = np.array([x[1] for x in v])
        ratio = pred / np.where(meas > 0, meas, np.nan)
        out["capture_by_type"][t] = {
            "n": len(v), "median_measured": float(np.nanmedian(meas)),
            "median_foldx": float(np.nanmedian(pred)),
            "median_ratio": float(np.nanmedian(ratio)),
            "corr": float(np.corrcoef(meas, pred)[0, 1]) if len(v) > 5 else float("nan"),
        }

    (RES / "foldx_compare.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    raise SystemExit(main())
