#!/usr/bin/env python3
"""matched comparison of FoldX and the calibrated models.

All comparisons use exactly the physical records or pairs for which FoldX 5.1
has a value, so the FoldX and calibrated numbers share the same evaluation set.

  H1: r(experiment, FoldX at measured pH), r(experiment, base_pred) and
      r(experiment, ridge) on the FoldX-covered extreme-pH records.
  H3: Spearman rho of experimental vs predicted cross-pH slope on the
      FoldX-covered pairs (ridge predictions; base_pred has no pH term).
  within: centred correlation on FoldX-covered mutation-method groups that
      contain at least two extreme-pH records.

Output: results/foldx_matched.json
"""

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
BASES = ("thermompnn", "esm_if1", "esm2")


def read_tsv(path):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


def corr(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 10 or a[m].std() == 0 or b[m].std() == 0:
        return float("nan")
    return float(np.corrcoef(a[m], b[m])[0, 1])


def protein_bootstrap_corr(recs, xkey, ykey, n=1000, seed=27):
    """Pearson r bootstrap by protein (for within-mutation r CIs)."""
    groups = defaultdict(list)
    for r in recs:
        groups[r["uniprot"]].append(r)
    keys = sorted(groups)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n):
        sample = []
        for i in rng.choice(len(keys), size=len(keys), replace=True):
            sample.extend(groups[keys[i]])
        if len(sample) < 10:
            continue
        x = np.asarray([r[xkey] for r in sample], float)
        y = np.asarray([r[ykey] for r in sample], float)
        if x.std() == 0 or y.std() == 0:
            continue
        v = float(np.corrcoef(x, y)[0, 1])
        if np.isfinite(v):
            vals.append(v)
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))] if vals else None


def protein_bootstrap_rho(recs, xkey, ykey, n=1000, seed=27):
    groups = defaultdict(list)
    for r in recs:
        groups[r["uniprot"]].append(r)
    keys = sorted(groups)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n):
        sample = []
        for i in rng.choice(len(keys), size=len(keys), replace=True):
            sample.extend(groups[keys[i]])
        if len(sample) < 10:
            continue
        x = [r[xkey] for r in sample]
        y = [r[ykey] for r in sample]
        if np.std(x) == 0 or np.std(y) == 0:
            continue
        v = spearmanr(x, y)[0]
        if np.isfinite(v):
            vals.append(float(v))
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))] if vals else None


def main():
    fx = {}
    for r in read_tsv(RES / "foldx_raw_physical.tsv"):
        if r["status"] == "ok" and r["ddg"]:
            fx[(r["uniprot"], r["substitution"], round(float(r["ph"]), 2))] = float(r["ddg"])

    rows = read_tsv(RES / "cv_predictions.tsv")
    by_base = defaultdict(list)
    for r in rows:
        by_base[r["base"]].append(r)

    # Shared evaluation set with GeoDDG-3D: keep only conditions for which the
    # external model has both a measured-pH and a pH-7.0 prediction.  This makes
    # n_extreme / h3.n_pairs / within.n identical across the two baselines.
    ge_keys = set()
    ge_path = RES / "geoddg_predictions.tsv"
    if ge_path.exists():
        for r in read_tsv(ge_path):
            if r["status"] == "ok" and r["ph"]:
                ge_keys.add((r["uniprot"], r["substitution"], round(float(r["ph"]), 2)))
    def matched(u, sub, ph):
        return (not ge_keys) or ((u, sub, round(float(ph), 2)) in ge_keys
                                 and (u, sub, 7.0) in ge_keys)

    out = {"h1": {}, "h3": {}, "within": {}}
    for b in BASES:
        rs = [r for r in by_base[b] if int(r["ionizable"]) == 1
              and (float(r["ph"]) < 5.5 or float(r["ph"]) > 7.5)]
        y, f, base, ridge = [], [], [], []
        for r in rs:
            k = (r["uniprot"], r["substitution"])
            ph = round(float(r["ph"]), 2)
            if (k[0], k[1], ph) in fx and (k[0], k[1], 7.0) in fx and matched(k[0], k[1], ph):
                y.append(float(r["y"])); f.append(fx[(k[0], k[1], ph)])
                base.append(float(r["base_pred"])); ridge.append(float(r["ridge"]))
        out["h1"][b] = {"n": len(y), "r_foldx": corr(y, f),
                        "r_base": corr(y, base), "r_ridge": corr(y, ridge)}

    pairs = read_tsv(TOPIC / "data" / "processed" / "cross_ph_pairs_v1.tsv")
    fp = []
    for p in pairs:
        dph = float(p["ph_high"]) - float(p["ph_low"])
        if not (1.5 <= dph <= 4.0):
            continue
        lo = fx.get((p["uniprot"], p["substitution"], round(float(p["ph_low"]), 2)))
        hi = fx.get((p["uniprot"], p["substitution"], round(float(p["ph_high"]), 2)))
        if lo is None or hi is None:
            continue
        if not (matched(p["uniprot"], p["substitution"], p["ph_low"])
                and matched(p["uniprot"], p["substitution"], p["ph_high"])):
            continue
        fp.append((p, dph))
    exp_slope = [(float(p["ddg_at_ph_high"]) - float(p["ddg_at_ph_low"])) / d for p, d in fp]
    fx_slope = []
    for p, d in fp:
        lo = fx[(p["uniprot"], p["substitution"], round(float(p["ph_low"]), 2))]
        hi = fx[(p["uniprot"], p["substitution"], round(float(p["ph_high"]), 2))]
        fx_slope.append((hi - lo) / d)
    out["h3"]["foldx"] = {"n": len(fp), "rho": float(spearmanr(exp_slope, fx_slope)[0])}
    for b in BASES:
        lut = {(r["uniprot"], r["substitution"], r["method"], round(float(r["ph"]), 2)): float(r["ridge"])
               for r in by_base[b]}
        pred = []
        recs = []
        for p, d in fp:
            lo = lut.get((p["uniprot"], p["substitution"], p["method"], round(float(p["ph_low"]), 2)))
            hi = lut.get((p["uniprot"], p["substitution"], p["method"], round(float(p["ph_high"]), 2)))
            if lo is None or hi is None:
                continue
            recs.append({"uniprot": p["uniprot"], "exp": (float(p["ddg_at_ph_high"]) -
                                                          float(p["ddg_at_ph_low"])) / d,
                         "pred": (hi - lo) / d})
            pred.append((hi - lo) / d)
        # The prediction vector is complete because recs and pred are appended
        # together; recompute exp_slope on the same subset for the CI.
        rho = float(spearmanr([r["exp"] for r in recs], [r["pred"] for r in recs])[0])
        out["h3"][b] = {"n": len(recs), "rho_ridge": rho,
                        "rho_ridge_ci": protein_bootstrap_rho(recs, "exp", "pred")}

    for b in BASES:
        def within_subset(drop_snase=False):
            groups = defaultdict(list)
            for r in by_base[b]:
                if drop_snase and r["uniprot"] == "P00644":
                    continue
                if int(r["ionizable"]) != 1:
                    continue
                if not (float(r["ph"]) < 5.5 or float(r["ph"]) > 7.5):
                    continue
                k = (r["uniprot"], r["substitution"])
                val = fx.get((r["uniprot"], r["substitution"], round(float(r["ph"]), 2)))
                if val is not None and (k[0], k[1], 7.0) in fx \
                        and matched(k[0], k[1], r["ph"]):
                    groups[(r["uniprot"], r["substitution"], r["method"])].append(r)
            groups = {k: v for k, v in groups.items() if len(v) >= 2}
            recs = []
            for v in groups.values():
                ys = np.array([float(x["y"]) for x in v])
                ps = np.array([float(x["ridge"]) for x in v])
                fs = np.array([fx[(x["uniprot"], x["substitution"], round(float(x["ph"]), 2))]
                               for x in v])
                for i, x in enumerate(v):
                    recs.append({"uniprot": x["uniprot"], "y": ys[i] - ys.mean(),
                                 "p": ps[i] - ps.mean(), "f": fs[i] - fs.mean()})
            return groups, recs
        groups, recs = within_subset(False)
        groups_wo, recs_wo = within_subset(True)
        out["within"][b] = {
            "n": len(recs), "groups": len(groups),
            "r_foldx": corr([x["y"] for x in recs], [x["f"] for x in recs]),
            "r_ridge": corr([x["y"] for x in recs], [x["p"] for x in recs]),
            "r_ridge_ci": protein_bootstrap_corr(recs, "y", "p"),
            "n_without_P00644": len(recs_wo), "groups_without_P00644": len(groups_wo),
            "r_foldx_without_P00644": corr([x["y"] for x in recs_wo],
                                           [x["f"] for x in recs_wo]),
            "r_ridge_without_P00644": corr([x["y"] for x in recs_wo],
                                           [x["p"] for x in recs_wo]),
            "r_ridge_without_P00644_ci": protein_bootstrap_corr(recs_wo, "y", "p"),
        }

    (RES / "foldx_matched.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    raise SystemExit(main())
