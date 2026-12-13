#!/usr/bin/env python3
"""measurement-noise floor (exploratory, post-hoc).

The primary ranking correlations are weak. Before attributing this to the model,
quantify how much pH signal the measurements themselves can resolve. For every
(uniprot, substitution, method, pH to 2 dp) with >= 2 replicate ddG values we
compute the within-condition SD; the median gives a noise floor that can be
compared with the between-pH differences the model is asked to predict.

Descriptive only — outside the primary endpoint set.

Output: results/noise_floor.json
"""

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

TOPIC = Path(__file__).resolve().parent.parent
PROC = TOPIC / "data" / "processed"
RES = TOPIC / "results"


def _norm_pub(pub):
    s = (pub or "").strip().lower()
    if not s or s in {"na", "nan", "none", "null", "-"}:
        return ""
    import re
    m = re.search(r"(?:pmid[:\s]*)?(\d{6,9})\b", s)
    if m and "10." not in s:
        return f"pmid:{m.group(1)}"
    return re.sub(r"\s+", "", s)


def main():
    pos = {}
    for r in csv.DictReader(open(RES / "position_map.tsv", encoding="utf-8"), delimiter="\t"):
        if r["status"] == "ok" and r["uniprot_position"]:
            pos[(r["uniprot"], r["source"], r["source_position"])] = int(r["uniprot_position"])

    reps = defaultdict(list)
    for r in csv.DictReader(open(PROC / "dataset_v1.tsv", encoding="utf-8"), delimiter="\t"):
        up = pos.get((r["uniprot"], r["source"], r["position"]))
        if up is None:
            continue
        try:
            d = float(r["ddg_unified"])
            ph = round(float(r["ph"]), 2)
        except (TypeError, ValueError):
            continue
        uni = r["uniprot"].split(";")[0]
        reps[(uni, up, r["wt"], r["mt"], r["method"], ph)].append(
            (_norm_pub(r.get("publication", "")), d))

    def dedup_bucket(vals):
        named = {(p, round(d, 2)): d for p, d in vals if p}
        named_vals = {round(d, 2) for _, d in named.items()}
        out_vals = list(named.values())
        seen_anon = set()
        for p, d in vals:
            if not p:
                rd = round(d, 2)
                if rd not in named_vals and rd not in seen_anon:
                    seen_anon.add(rd)
                    out_vals.append(d)
        return out_vals

    sds, cond_med = [], {}
    for k, v in reps.items():
        uv = dedup_bucket(v)
        if len(uv) >= 2:
            sds.append(float(np.std(uv, ddof=1)))
        if uv:
            cond_med[k] = float(np.median(uv))

    by_mut = defaultdict(list)
    for (u, up, wt, mt, m, ph) in cond_med:
        by_mut[(u, up, wt, mt, m)].append(ph)
    spreads = []
    for (u, up, wt, mt, m), phs in by_mut.items():
        if len(phs) >= 2:
            phs = sorted(phs)
            spreads.append(abs(cond_med[(u, up, wt, mt, m, phs[-1])]
                               - cond_med[(u, up, wt, mt, m, phs[0])]))

    med_sd = float(np.median(sds))
    med_sp = float(np.median(spreads))
    out = {
        "conditions_with_replicates": len(sds),
        "median_within_condition_sd": med_sd,
        "iqr_within_condition_sd": [float(np.percentile(sds, 25)),
                                    float(np.percentile(sds, 75))],
        "mutations_with_span": len(spreads),
        "median_abs_between_ph_change": med_sp,
        "iqr_abs_between_ph_change": [float(np.percentile(spreads, 25)),
                                      float(np.percentile(spreads, 75))],
        "ratio_change_to_noise": float(med_sp / med_sd),
        "two_point_noise": float(np.sqrt(2) * med_sd),
        "fraction_zero_sd": float(np.mean(np.array(sds) == 0)),
        "note": ("After collapsing exact publication-value duplicates and requiring the same wt/mt; "
                 "matches code/90_revision_checks.py noise_dedup()."),
    }
    (RES / "noise_floor.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
