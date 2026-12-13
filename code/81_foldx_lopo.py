#!/usr/bin/env python3
"""FoldX 5.1 endpoints with protein-cluster uncertainty.

Uses the corrected results/foldx_raw_physical.tsv (see code/80_rebuild_foldx_raw.py)
and reports, for the full FoldX-covered set and for the set without P00644:

  H1: r at measured pH, r at pH 7, delta_r and its protein-cluster 95% CI.
  H3: Spearman rho over cross-pH pairs and its protein-cluster 95% CI.
  within: centred correlation over extreme-pH rows, its protein-cluster
          95% CI and a one-sided permutation p (predictions shuffled among
          the pH points of each mutation-method group).

Output: results/foldx_lopo.json
"""

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
RNG = np.random.default_rng(27)
NBOOT = 2000
NPERM = 2000


def read_tsv(path):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


def corr(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 10 or a[m].std() == 0 or b[m].std() == 0:
        return float("nan")
    return float(np.corrcoef(a[m], b[m])[0, 1])


def cluster_ci(values, clusters, stat, nboot=NBOOT):
    values = np.asarray(values)
    clusters = np.asarray(clusters)
    uniq = np.unique(clusters)
    out = []
    for _ in range(nboot):
        draw = RNG.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([np.where(clusters == c)[0] for c in draw])
        v = stat(values[idx])
        if np.isfinite(v):
            out.append(v)
    return [float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))]


def calc(exclude=None):
    fx = {}
    for r in read_tsv(RES / "foldx_raw_physical.tsv"):
        if r["status"] == "ok" and r["ddg"]:
            fx[(r["uniprot"], r["substitution"], round(float(r["ph"]), 2))] = float(r["ddg"])

    rows = [r for r in read_tsv(RES / "cv_predictions.tsv")
            if r["base"] == "thermompnn" and int(r["ionizable"]) == 1
            and (float(r["ph"]) < 5.5 or float(r["ph"]) > 7.5)]
    if exclude:
        rows = [r for r in rows if r["uniprot"] != exclude]

    y, f_ph, f_7, prot = [], [], [], []
    for r in rows:
        key = (r["uniprot"], r["substitution"])
        ph = round(float(r["ph"]), 2)
        if (key[0], key[1], ph) in fx and (key[0], key[1], 7.0) in fx:
            y.append(float(r["y"]))
            f_ph.append(fx[(key[0], key[1], ph)])
            f_7.append(fx[(key[0], key[1], 7.0)])
            prot.append(r["uniprot"])
    y = np.array(y); f_ph = np.array(f_ph); f_7 = np.array(f_7); prot = np.array(prot)
    r_ph = corr(y, f_ph); r_7 = corr(y, f_7)
    delta = r_ph - r_7
    dci = cluster_ci(np.arange(len(y)), prot,
                     lambda idx: corr(y[idx], f_ph[idx]) - corr(y[idx], f_7[idx]))

    pairs = read_tsv(TOPIC / "data" / "processed" / "cross_ph_pairs_v1.tsv")
    be, bp, pp = [], [], []
    for p in pairs:
        if exclude and p["uniprot"] == exclude:
            continue
        dph = float(p["ph_high"]) - float(p["ph_low"])
        if not (1.5 <= dph <= 4.0):
            continue
        lo = fx.get((p["uniprot"], p["substitution"], round(float(p["ph_low"]), 2)))
        hi = fx.get((p["uniprot"], p["substitution"], round(float(p["ph_high"]), 2)))
        if lo is None or hi is None:
            continue
        be.append((float(p["ddg_at_ph_high"]) - float(p["ddg_at_ph_low"])) / dph)
        bp.append((hi - lo) / dph)
        pp.append(p["uniprot"])
    be = np.array(be); bp = np.array(bp); pp = np.array(pp)
    rho = float(spearmanr(be, bp)[0]) if len(be) > 10 else float("nan")
    rho_ci = cluster_ci(np.arange(len(be)), pp,
                        lambda idx: float(spearmanr(be[idx], bp[idx])[0]))

    groups = defaultdict(list)
    for r in rows:
        k = (r["uniprot"], r["substitution"], r["method"])
        val = fx.get((r["uniprot"], r["substitution"], round(float(r["ph"]), 2)))
        if val is not None:
            groups[k].append((float(r["ph"]), float(r["y"]), val))
    groups = [(k[0], v) for k, v in groups.items() if len(v) >= 2]
    Y, P, protw = [], [], []
    for prot_id, v in groups:
        ys = np.array([x[1] for x in v]); fs = np.array([x[2] for x in v])
        Y.extend(ys - ys.mean()); P.extend(fs - fs.mean())
        protw.extend([prot_id] * len(v))
    Y = np.array(Y); P = np.array(P); protw = np.array(protw)
    wr = corr(Y, P)
    wci = cluster_ci(np.arange(len(Y)), protw, lambda idx: corr(Y[idx], P[idx]))
    null = []
    for _ in range(NPERM):
        PP = []
        for _, v in groups:
            fs = np.array([x[2] for x in v])
            fs = fs[RNG.permutation(len(fs))]
            PP.extend(fs - fs.mean())
        null.append(corr(Y, PP))
    null = np.array(null)
    wp = float((1 + np.sum(null >= wr)) / (1 + len(null)))

    return {
        "h1_n": int(len(y)),
        "h1_r_measured": r_ph,
        "h1_r_ph7": r_7,
        "h1_delta": delta,
        "h1_delta_ci": dci,
        "h1_proteins": int(len(np.unique(prot))),
        "h3_n": int(len(be)),
        "h3_rho": rho,
        "h3_rho_ci": rho_ci,
        "h3_proteins": int(len(np.unique(pp))),
        "within_n": int(len(Y)),
        "within_groups": int(len(groups)),
        "within_proteins": int(len(np.unique(protw))),
        "within_r": wr,
        "within_r_ci": wci,
        "within_perm_p": wp,
    }


def main():
    out = {"full": calc(None), "without_P00644": calc("P00644")}
    (RES / "foldx_lopo.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    raise SystemExit(main())
