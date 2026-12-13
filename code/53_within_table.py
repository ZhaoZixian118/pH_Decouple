#!/usr/bin/env python3
"""consolidated within-mutation table across bases and strata.

For each base (ThermoMPNN, ESM-IF1, ESM-2) and stratum (all, k=2, k>=3):
observed correlation, permutation null (permute the mutation's predictions across
ALL its pH rows, then recompute the centred values), null SD, one-sided p,
number of observations and number of mutation-method groups.

Also reports the mutation-level intersection of the three bases, to check that
the comparison is made on the same underlying mutations.

Output: results/within_table.json
"""

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
RNG = np.random.default_rng(27)
N_PERM = 5000
BASES = ("thermompnn", "esm_if1", "esm2")


def load(base):
    groups = defaultdict(list)
    for r in csv.DictReader(open(RES / "cv_predictions.tsv", encoding="utf-8"), delimiter="\t"):
        if r["base"] != base:
            continue
        groups[(r["uniprot"], r["substitution"], r["method"])].append(
            (float(r["ph"]), float(r["y"]), float(r["ridge"]), int(r["ionizable"])))
    return groups


def analyse(groups, kfilter=None):
    G = []
    for key, v in groups.items():
        if len(v) < 2:
            continue
        k = len({x[0] for x in v})
        if kfilter is not None and not kfilter(k):
            continue
        ys = np.array([x[1] for x in v]); ps = np.array([x[2] for x in v])
        sel = [i for i, x in enumerate(v) if x[3] and (x[0] < 5.5 or x[0] > 7.5)]
        if not sel:
            continue
        G.append((ys, ps, np.array(sel)))

    def stat(permute):
        Y, P = [], []
        for ys, ps, sel in G:
            p = ps[RNG.permutation(len(ps))] if permute else ps
            Y.extend(ys[sel] - ys.mean()); P.extend(p[sel] - p.mean())
        if len(Y) < 10:
            return float("nan")
        return float(np.corrcoef(Y, P)[0, 1])

    obs = stat(False)
    null = np.array([stat(True) for _ in range(N_PERM)])
    return {"n_obs": int(sum(len(s) for _, _, s in G)), "n_groups": len(G),
            "observed_r": obs, "null_mean": float(null.mean()), "null_sd": float(null.std()),
            "excess": float(obs - null.mean()),
            "perm_p_one_sided": float((1 + np.sum(null >= obs)) / (1 + len(null)))}


def main():
    out = {}
    mutated = {}
    for base in BASES:
        g = load(base)
        out[base] = {"all": analyse(g), "k_equals_2": analyse(g, lambda k: k == 2),
                     "k_ge_3": analyse(g, lambda k: k >= 3)}
        mutated[base] = {k for k, v in g.items()
                         if any(x[3] and (x[0] < 5.5 or x[0] > 7.5) for x in v)}
    inter = set.intersection(*mutated.values())
    out["_intersection_mutations"] = len(inter)
    out["_mutations_with_observations"] = {b: len(s) for b, s in mutated.items()}
    (RES / "within_table.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    for base in BASES:
        for stratum in ("all", "k_equals_2", "k_ge_3"):
            v = out[base][stratum]
            print(f"{base:10s} {stratum:10s} obs {v['observed_r']:+.3f}  null {v['null_mean']:+.3f} (sd {v['null_sd']:.3f})  "
                  f"p {v['perm_p_one_sided']:.4f}  n_obs {v['n_obs']:4d}  n_groups {v['n_groups']:4d}", flush=True)
    print("intersection mutations:", out["_intersection_mutations"], out["_mutations_with_observations"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
