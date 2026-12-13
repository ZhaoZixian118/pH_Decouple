#!/usr/bin/env python3
"""GeoDDG-3D pH evaluation.

Compares GeoDDG-3D predictions at each measured pH with the same prediction
at pH 7.0, using the experimental ΔΔG rows already used by the calibration.
The model is an external end-to-end baseline, so its native Δr is
r(pH_meas) - r(pH 7); no post-hoc calibration is applied.

Outputs
  results/geoddg_eval.json
  results/geoddg_leakage.json
"""

import csv
import json
import math
import os
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
PROC = TOPIC / "data" / "processed"


def read(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


def corr(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 3 or a[m].std() == 0 or b[m].std() == 0:
        return float("nan")
    return float(np.corrcoef(a[m], b[m])[0, 1])


def boot(rows, stat, key=lambda r: r["uniprot"], n=1000, seed=27):
    rng = np.random.default_rng(seed)
    g = defaultdict(list)
    for r in rows:
        g[key(r)].append(r)
    keys = sorted(g)
    vals = []
    for _ in range(n):
        s = []
        for i in rng.choice(len(keys), len(keys), replace=True):
            s.extend(g[keys[i]])
        v = stat(s)
        if np.isfinite(v):
            vals.append(float(v))
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))] if vals else [None, None]



def rtype(w, m):
    aa = set(w + m)
    if "H" in aa:
        return "His"
    if "C" in aa:
        return "Cys"
    if aa & set("DE"):
        return "AspGlu"
    if aa & set("KR"):
        return "LysArg"
    return "other"


def compression_group(exp, pred, extreme_only=True, min_meas=0.05):
    """Group-level predicted/measured pH-shift ratio aligned with FoldX within grouping."""
    groups = defaultdict(dict)
    for r in exp:
        if r["ion"] != 1:
            continue
        if extreme_only and not (r["ph"] < 5.5 or r["ph"] > 7.5):
            continue
        ph = round(r["ph"], 2)
        if (r["uniprot"], r["substitution"], ph) not in pred:
            continue
        groups[(r["uniprot"], r["substitution"], r["method"])][ph] = r["y"]

    per = defaultdict(list)
    for (u, sub, _method), ys in groups.items():
        if len(ys) < 2:
            continue
        phs = sorted(ys)
        ph_lo, ph_hi = phs[0], phs[-1]
        if ph_hi <= ph_lo:
            continue
        meas_span = ys[ph_hi] - ys[ph_lo]
        pred_span = pred[(u, sub, ph_hi)] - pred[(u, sub, ph_lo)]
        if abs(meas_span) < min_meas:
            continue
        per[rtype(sub[0], sub[-1])].append((abs(meas_span), abs(pred_span),
                                            abs(pred_span / meas_span)))

    out = {}
    for t, v in per.items():
        if len(v) < 5:
            continue
        meas = np.array([x[0] for x in v])
        pv = np.array([x[1] for x in v])
        ratio = np.array([x[2] for x in v])
        out[t] = {"n": len(v),
                  "median_measured": float(np.nanmedian(meas)),
                  "median_pred": float(np.nanmedian(pv)),
                  "median_abs_ratio": float(np.nanmedian(ratio))}
    return out

def h3_simple(preds, pairs):
    curve = {}
    for r in preds:
        curve[(r["uniprot"], r["substitution"], r["method"],
               round(r["ph"], 2))] = r
    recs = []
    for p in pairs:
        dph = p["ph_high"] - p["ph_low"]
        if not (1.5 <= dph <= 4.0):
            continue
        lo = curve.get((p["uniprot"], p["substitution"], p["method"],
                        round(p["ph_low"], 2)))
        hi = curve.get((p["uniprot"], p["substitution"], p["method"],
                        round(p["ph_high"], 2)))
        if lo is None or hi is None:
            continue
        recs.append({"uniprot": p["uniprot"], "substitution": p["substitution"],
                     "method": p["method"], "mt": p["substitution"][-1], "ion": lo["ion"],
                     "be": (p["ddg_high"] - p["ddg_low"]) / dph,
                     "bp": (hi["ridge"] - lo["ridge"]) / dph,
                     "dph": dph})
    def rho(rs):
        if len(rs) < 10:
            return float("nan")
        return float(spearmanr([r["be"] for r in rs], [r["bp"] for r in rs])[0])
    ion = [r for r in recs if r["ion"] == 1]
    no = [r for r in recs if r["uniprot"] != "P00644"]
    out = {"n_pairs": len(recs), "rho": rho(recs),
           "rho_ci": boot(recs, rho),
           "n_ionizable": len(ion),
           "rho_ionizable": rho(ion),
           "rho_ionizable_ci": boot(ion, rho),
           "rho_without_snase": rho(no),
           "n_without_snase": len(no),
           "rho_without_snase_ci": boot(no, rho)}
    per_mut = defaultdict(lambda: {"e": [], "p": []})
    for r in recs:
        per_mut[(r["uniprot"], r["substitution"])]["e"].append(r["be"])
        per_mut[(r["uniprot"], r["substitution"])]["p"].append(r["bp"])
    def mw(rs):
        pm = defaultdict(lambda: {"e": [], "p": []})
        for r in rs:
            pm[(r["uniprot"], r["substitution"])]["e"].append(r["be"])
            pm[(r["uniprot"], r["substitution"])]["p"].append(r["bp"])
        if len(pm) < 10:
            return float("nan")
        return float(spearmanr([np.mean(v["e"]) for v in pm.values()],
                               [np.mean(v["p"]) for v in pm.values()])[0])
    out["rho_mutation_weighted"] = mw(recs)
    out["rho_mutation_weighted_ci"] = boot(recs, mw)
    out["method_rho"] = {}
    for meth in ("Thermal", "GdnHCl", "Urea"):
        sub = [r for r in recs if r["method"] == meth]
        if len(sub) >= 30:
            out["method_rho"][meth] = {"n": len(sub), "rho": rho(sub)}
    # pair-level compression (kept for comparison), group-level below
    comp = {}
    for name, aa in (("Asp/Glu", "DE"), ("His", "H"), ("Lys/Arg", "KR")):
        cls = {"Asp/Glu": "AspGlu", "His": "His", "Lys/Arg": "LysArg"}[name]
        rs = [r for r in recs if r["ion"] == 1 and rtype(r["substitution"][0], r["substitution"][-1]) == cls
              and abs(r["be"]) > 0.05]
        if rs:
            comp[name] = {
                "n": len(rs),
                "median_abs_ratio": float(np.median(
                    [abs(r["bp"] / r["be"]) for r in rs])),
            }
    out["compression_pair"] = comp
    signed = {}
    for name, aa in (("Asp/Glu", "DE"), ("His", "H"), ("Lys/Arg", "KR")):
        cls = {"Asp/Glu": "AspGlu", "His": "His", "Lys/Arg": "LysArg"}[name]
        rs = [r for r in recs if r["ion"] == 1 and rtype(r["substitution"][0], r["substitution"][-1]) == cls]
        if rs:
            signed[name] = {"n": len(rs),
                            "median_pred": float(np.median([r["bp"] for r in rs])),
                            "median_exp": float(np.median([r["be"] for r in rs]))}
    out["signed_slope"] = signed
    return out


def within(preds):
    """Within-mutation r on extreme-pH ionizable records only, groups >=2,
    centered within the extreme-pH subset (same definition as FoldX)."""
    groups = defaultdict(list)
    for r in preds:
        if r["ion"] != 1 or not (r["ph"] < 5.5 or r["ph"] > 7.5):
            continue
        groups[(r["uniprot"], r["substitution"], r["method"])].append(r)
    Y, P = [], []
    byp = defaultdict(lambda: {"y": [], "p": []})
    for v in groups.values():
        if len(v) < 2:
            continue
        ys = np.array([r["y"] for r in v])
        ps = np.array([r["ridge"] for r in v])
        for i, r in enumerate(v):
            Y.append(ys[i] - ys.mean())
            P.append(ps[i] - ps.mean())
            byp[r["uniprot"]]["y"].append(ys[i] - ys.mean())
            byp[r["uniprot"]]["p"].append(ps[i] - ps.mean())
    rng = np.random.default_rng(27)
    keys = sorted(byp)
    if len(keys) < 5:
        return {"n": len(Y), "r": corr(Y, P), "ci": [None, None],
                "n_proteins": len(keys)}
    vals = []
    for _ in range(1000):
        YY, PP = [], []
        for i in rng.choice(len(keys), len(keys), replace=True):
            YY.extend(byp[keys[i]]["y"]); PP.extend(byp[keys[i]]["p"])
        v = corr(YY, PP)
        if np.isfinite(v):
            vals.append(v)
    ci = [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))] if vals else [None, None]
    return {"n": len(Y), "r": corr(Y, P), "ci": ci, "n_proteins": len(keys)}


def metrics_slice(rows, pairs, exp, pred, keep):
    sub = [r for r in rows if (r["uniprot"], r["substitution"]) in keep]
    if not sub:
        return {"n": 0}
    ext = [r for r in sub if r["ion"] == 1 and (r["ph"] < 5.5 or r["ph"] > 7.5)]
    y = [r["y"] for r in ext]
    out = {"n_rows": len(sub), "n_extreme": len(ext)}
    if len(ext) >= 20:
        out["r_at_measured"] = corr(y, [r["ridge"] for r in ext])
        out["r_at_pH7"] = corr(y, [r["base_pred"] for r in ext])
        out["delta_r"] = corr(y, [r["ridge"] for r in ext]) - corr(y, [r["base_pred"] for r in ext])
        out["delta_r_ci"] = boot(ext, lambda s: corr([x["y"] for x in s], [x["ridge"] for x in s])
                                 - corr([x["y"] for x in s], [x["base_pred"] for x in s]))
    ps = [p for p in pairs if (p["uniprot"], p["substitution"]) in keep]
    h = h3_simple(sub, ps)
    out["rho"] = h.get("rho")
    out["rho_ci"] = h.get("rho_ci")
    out["rho_without_snase"] = h.get("rho_without_snase")
    out["within"] = within(sub)
    out["compression"] = compression_group(
        [r for r in exp if (r["uniprot"], r["substitution"]) in keep], pred)
    return out


def main():
    pred = {}
    for r in read(RES / os.environ.get("GEO_PRED_IN", "geoddg_predictions.tsv")):
        if r["status"] != "ok" or not r["ph"]:
            continue
        pred.setdefault((r["uniprot"], r["substitution"], round(float(r["ph"]), 2)),
                        float(r["ddg"]))
    phys_path = RES / "foldx_phys_map.json"
    phys = json.load(open(phys_path, encoding="utf-8")) if phys_path.exists() else {}
    def canon(u, sub):
        return phys.get(f"{u}|{sub}", sub)
    fx_keys = set()
    fx_path = RES / "foldx_raw_physical.tsv"
    if fx_path.exists():
        for r in read(fx_path):
            if r["status"] == "ok" and r["ddg"]:
                fx_keys.add((r["uniprot"], canon(r["uniprot"], r["substitution"]),
                             round(float(r["ph"]), 2)))
    raw_exp = []
    for r in read(RES / "cv_predictions.tsv"):
        if r["base"] != "thermompnn":
            continue
        raw_exp.append({"uniprot": r["uniprot"],
                        "substitution": canon(r["uniprot"], r["substitution"]),
                        "method": r["method"], "ph": float(r["ph"]),
                        "y": float(r["y"]), "ion": int(r["ionizable"]),
                        "fold": int(r["fold"])})
    # Collapse numbering aliases to one physical mutation-condition row.
    eg = defaultdict(list)
    for r in raw_exp:
        eg[(r["uniprot"], r["substitution"], r["method"], round(r["ph"], 2))].append(r)
    exp = []
    for k, v in eg.items():
        q = dict(v[0]); q["y"] = float(np.median([x["y"] for x in v])); exp.append(q)
    rows = []
    for r in exp:
        d = pred.get((r["uniprot"], r["substitution"], round(r["ph"], 2)))
        d7 = pred.get((r["uniprot"], r["substitution"], 7.0))
        if d is None or d7 is None:
            continue
        q = dict(r)
        q.update({"ddg_meas": d, "ddg7": d7})
        rows.append(q)
    # Shared FoldX-matched evaluation set: both the measured-pH and pH-7.0
    # FoldX values must exist.  Without this, FoldX-matched and GeoDDG-matched
    # n_extreme / n_pairs / within.n differ by coverage alone.
    if fx_keys:
        rows = [r for r in rows
                if (r["uniprot"], r["substitution"], round(r["ph"], 2)) in fx_keys
                and (r["uniprot"], r["substitution"], 7.0) in fx_keys]
    ext = [r for r in rows if r["ion"] == 1 and (r["ph"] < 5.5 or r["ph"] > 7.5)]
    sign_r = corr([r["y"] for r in ext], [r["ddg_meas"] for r in ext])
    sign = -1.0 if sign_r < -0.2 else 1.0
    for r in rows:
        r["base_pred"] = sign * r["ddg7"]
        r["ridge"] = sign * r["ddg_meas"]
    # h1 Δr
    y = [r["y"] for r in ext]
    r7 = corr(y, [r["base_pred"] for r in ext])
    rm = corr(y, [r["ridge"] for r in ext])
    dr = rm - r7
    dr_ci = boot(ext, lambda s: corr([x["y"] for x in s], [x["ridge"] for x in s])
                 - corr([x["y"] for x in s], [x["base_pred"] for x in s]))
    method = {}
    for m in ("Thermal", "GdnHCl", "Urea"):
        sub = [r for r in ext if r["method"] == m]
        if len(sub) >= 30:
            method[m] = {"n": len(sub), "delta_r": corr([r["y"] for r in sub], [r["ridge"] for r in sub])
                         - corr([r["y"] for r in sub], [r["base_pred"] for r in sub])}
    pairs = []
    seen_pairs = set()
    for p in read(PROC / "cross_ph_pairs_v1.tsv"):
        sub = canon(p["uniprot"], p["substitution"])
        key = (p["uniprot"], sub, p["method"], round(float(p["ph_low"]), 2),
               round(float(p["ph_high"]), 2))
        if key in seen_pairs:
            continue
        seen_pairs.add(key)
        q = dict(p); q["substitution"] = sub
        q["ph_low"] = float(p["ph_low"]); q["ph_high"] = float(p["ph_high"])
        q["ddg_low"] = float(p["ddg_at_ph_low"]); q["ddg_high"] = float(p["ddg_at_ph_high"])
        pairs.append(q)
    if fx_keys:
        pairs = [p for p in pairs
                 if (p["uniprot"], p["substitution"], round(p["ph_low"], 2)) in fx_keys
                 and (p["uniprot"], p["substitution"], round(p["ph_high"], 2)) in fx_keys]
    ge_in = read(RES / os.environ.get("GEO_INPUTS", "geoddg_inputs.tsv"))
    umap = {(r["uniprot"], r["substitution"]): f"{r['pdb']}_{r['chain']}"
            for r in ge_in if r["status"] == "ok"}
    leakp = RES / os.environ.get("GEO_LEAK_OUT", "geoddg_leakage.json")
    nonhom = set()
    if leakp.exists():
        nonhom = set(json.load(open(leakp, encoding="utf-8")).get("non_homologous_all", []))
    keep_nonhom = {k for k, v in umap.items() if v in nonhom}
    out = {
        "n_rows": len(rows), "n_extreme": len(ext),
        "sign_r": sign_r, "sign_flip": sign < 0,
        "native_delta_r": dr, "native_delta_r_ci": dr_ci,
        "r_at_measured": rm, "r_at_pH7": r7,
        "method_strata": method,
        "h3": h3_simple(rows, pairs),
        "compression_by_type": compression_group(rows, pred),
        "within": within(rows),
        "leakage": (json.load(open(leakp, encoding="utf-8")) if leakp.exists() else {}),
        "independent_lt30": metrics_slice(rows, pairs, exp, pred, keep_nonhom),
    }
    (RES / os.environ.get("GEO_EVAL_OUT", "geoddg_eval.json")).write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
