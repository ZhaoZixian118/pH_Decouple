#!/usr/bin/env python3
"""paired k>=3 -> k=2 downsampling for the slope endpoint.

Within the k>=3 mutation-method groups, draw two pH points (1.5 <= dpH <= 4.0)
at random, recompute each group's slope and the across-group Spearman rho, and
compare with the full k>=3 estimate. 200 draws; the paired difference is
bootstrapped over proteins (1000 resamples). This removes protein composition
as an explanation for any attenuation.

Output: results/k_downsample.json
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
N_DRAW, N_BOOT = 200, 1000
BASES = ("thermompnn", "esm_if1", "esm2")


def load(base):
    groups = defaultdict(list)
    for r in csv.DictReader(open(RES / "cv_predictions.tsv", encoding="utf-8"), delimiter="\t"):
        if r["base"] != base:
            continue
        groups[(r["uniprot"], r["substitution"], r["method"])].append(
            (float(r["ph"]), float(r["y"]), float(r["ridge"])))
    return groups


def ols_slope(x, y):
    if len(x) < 2:
        return float("nan")
    x = np.asarray(x); y = np.asarray(y)
    return float(np.polyfit(x, y, 1)[0])


def rho_of(rows):
    if len(rows) < 10:
        return float("nan")
    v, _ = spearmanr([r["exp"] for r in rows], [r["pred"] for r in rows])
    return float(v)


def main():
    out = {}
    for base in BASES:
        groups = load(base)
        full, muts = [], []
        for key, v in groups.items():
            phs = sorted({x[0] for x in v})
            if len(phs) < 3:
                continue
            # A group enters the analysis only if it can also be downsampled to
            # a pair with 1.5 <= dpH <= 4.0, so the full and downsampled
            # denominators are the same set of mutations.
            if not any(1.5 <= abs(b[0] - a[0]) <= 4.0
                       for i, a in enumerate(v) for b in v[i + 1:]):
                continue
            # experimental slope from all points (OLS)
            exp = ols_slope([x[0] for x in v], [x[1] for x in v])
            pred = ols_slope([x[0] for x in v], [x[2] for x in v])
            if np.isfinite(exp) and np.isfinite(pred):
                full.append({"prot": key[0], "exp": exp, "pred": pred})
                muts.append((key, v))
        rho_full = rho_of(full)

        draws = []
        for _ in range(N_DRAW):
            rows = []
            for key, v in muts:
                # all pairs with valid dph
                pairs = [(a, b) for i, a in enumerate(v) for b in v[i + 1:]
                         if 1.5 <= abs(b[0] - a[0]) <= 4.0]
                if not pairs:
                    continue
                a, b = pairs[RNG.integers(len(pairs))]
                dph = b[0] - a[0]
                rows.append({"prot": key[0],
                             "exp": (b[1] - a[1]) / dph, "pred": (b[2] - a[2]) / dph})
            draws.append(rho_of(rows))
        rho_down = float(np.nanmean(draws))

        # paired protein-cluster bootstrap of delta = rho_full - rho_down.
        # A cluster bootstrap must keep every draw of a protein, including
        # duplicates: use multiplicity, never set().
        prots = sorted({r["prot"] for r in full})
        full_by_prot = defaultdict(list)
        for r in full:
            full_by_prot[r["prot"]].append(r)
        muts_by_prot = defaultdict(list)
        for key, v in muts:
            muts_by_prot[key[0]].append((key, v))
        deltas = []
        for _ in range(N_BOOT):
            pick = RNG.choice(prots, size=len(prots), replace=True)
            f, rows = [], []
            for prot in pick:
                f.extend(full_by_prot[prot])
                for key, v in muts_by_prot[prot]:
                    pairs = [(a, b) for i, a in enumerate(v) for b in v[i + 1:]
                             if 1.5 <= abs(b[0] - a[0]) <= 4.0]
                    if not pairs:
                        continue
                    a, b = pairs[RNG.integers(len(pairs))]
                    dph = b[0] - a[0]
                    rows.append({"exp": (b[1] - a[1]) / dph,
                                 "pred": (b[2] - a[2]) / dph})
            deltas.append(rho_of(f) - rho_of(rows))
        deltas = np.array([d for d in deltas if np.isfinite(d)])
        out[base] = {
            "n_groups": len(full), "n_proteins": len(prots),
            "rho_full": rho_full, "rho_down_mean": rho_down,
            "delta_down": rho_full - rho_down,
            "delta_down_ci": [float(np.percentile(deltas, 2.5)), float(np.percentile(deltas, 97.5))],
            "n_draws": N_DRAW,
        }
        print(base, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in out[base].items()})
    (RES / "k_downsample.json").write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    raise SystemExit(main())
