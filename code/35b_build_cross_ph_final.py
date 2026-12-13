#!/usr/bin/env python3
"""reproduce the 741-row primary cross-pH pair table.

The primary table used throughout the paper is built deterministically from the
out-of-fold ThermoMPNN predictions: for every (UniProt, substitution, method)
group, all ordered pH pairs with 1.5 <= ΔpH <= 4.0 are retained.  This is the
table consumed by 34_endpoints.py, 81_foldx_lopo.py and the figure scripts.

Run after 33_calibrate.py:
    python code/35b_build_cross_ph_final.py
Output: data/processed/cross_ph_pairs_v1.tsv (741 rows, 528 ionizable).
"""
import csv
import itertools
from pathlib import Path

import pandas as pd

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
PROC = TOPIC / "data" / "processed"

cv = pd.read_csv(RES / "cv_predictions.tsv", sep="\t")
cv = cv[cv["base"] == "thermompnn"].copy()
cv["ph"] = cv["ph"].round(2)

rows = []
for (uniprot, substitution, method), d in cv.groupby(
        ["uniprot", "substitution", "method"], sort=False):
    d = d.sort_values("ph", kind="stable")
    for i, j in itertools.combinations(range(len(d)), 2):
        dph = round(d["ph"].iloc[j] - d["ph"].iloc[i], 2)
        if 1.5 <= dph <= 4.0:
            rows.append({
                "uniprot": uniprot,
                "substitution": substitution,
                "method": method,
                "ph_low": d["ph"].iloc[i],
                "ph_high": d["ph"].iloc[j],
                "ddg_at_ph_low": d["y"].iloc[i],
                "ddg_at_ph_high": d["y"].iloc[j],
            })

assert len(rows) == 741, f"expected 741 pairs, got {len(rows)}"
out = PROC / "cross_ph_pairs_v1.tsv"
with open(out, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print(f"wrote {out} ({len(rows)} pairs)")
