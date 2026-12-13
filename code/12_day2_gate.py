#!/usr/bin/env python3
"""Build dataset v1 and apply dataset-quality criteria.

Usable records are single substitutions with pH, ddG, a UniProt accession and
a position. Extreme-pH records and cross-pH pairs are defined here; the summary
reports the counts used downstream.
"""

import collections
import csv
import hashlib
import itertools
import json
import sys
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
PROC = TOPIC / "data" / "processed"

IONIZABLE = set("DEKRHCY")
DPH_MIN = 1.5
DT_MAX = 5.0
PH_LOW, PH_HIGH = 5.5, 7.5
G1_RECORDS, G1_PAIRS = 600, 150


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def sha256_of(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def load():
    with open(PROC / "unified_mutations.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def is_usable(r):
    return (
        fnum(r["ddg_unified"]) is not None
        and fnum(r["ph"]) is not None
        and r["n_subs"] == "1"
        and r["position"] not in ("", None)
        and r["wt"] and r["mt"]
        and r["uniprot"]
    )


def flag_row(r):
    """Return an exclusion reason, or None."""
    if not is_usable(r):
        return "not_usable"
    ddg = fnum(r["ddg_unified"])
    if ddg == 0.0:
        return "ddg_zero"
    if r["source"].startswith("thermomutdb"):
        eff = (r["effect_label"] or "").lower()
        raw = fnum(r["ddg_raw"])
        if eff and raw is not None:
            if eff == "destabilizing" and raw > 0:
                return "tm_effect_sign_conflict"
            if eff == "stabilizing" and raw < 0:
                return "tm_effect_sign_conflict"
    return None


def ionizable(r):
    return r["wt"] in IONIZABLE or r["mt"] in IONIZABLE


def extreme(ph):
    return ph < PH_LOW or ph > PH_HIGH


def cross_ph_pairs(rows):
    groups = collections.defaultdict(list)
    for r in rows:
        t = fnum(r["temperature_K"])
        if t is None:
            continue
        groups[(r["uniprot"], r["substitution"], r["method"])].append(r)
    pairs = []
    for key, grp in groups.items():
        if len(grp) < 2:
            continue
        for a, b in itertools.combinations(grp, 2):
            ph1, ph2 = fnum(a["ph"]), fnum(b["ph"])
            t1, t2 = fnum(a["temperature_K"]), fnum(b["temperature_K"])
            if abs(ph1 - ph2) < DPH_MIN:
                continue
            if abs(t1 - t2) > DT_MAX:
                continue
            d1, d2 = fnum(a["ddg_unified"]), fnum(b["ddg_unified"])
            pairs.append({
                "uniprot": key[0],
                "substitution": key[1],
                "method": key[2],
                "ph_low": min(ph1, ph2),
                "ph_high": max(ph1, ph2),
                "ddg_at_ph_low": d1 if ph1 <= ph2 else d2,
                "ddg_at_ph_high": d2 if ph1 <= ph2 else d1,
                "dT_K": round(abs(t1 - t2), 2),
                "source_low": a["source"] if ph1 <= ph2 else b["source"],
                "source_high": b["source"] if ph1 <= ph2 else a["source"],
            })
    return pairs


def main():
    rows = load()
    reasons = collections.Counter()
    kept = []
    for r in rows:
        why = flag_row(r)
        if why:
            reasons[why] += 1
        else:
            kept.append(r)

    ion = [r for r in kept if ionizable(r)]
    ext = [r for r in ion if extreme(fnum(r["ph"]))]
    pairs = cross_ph_pairs(kept)
    pair_muts = {(p["uniprot"], p["substitution"]) for p in pairs}

    # the same pair count restricted to FireProtDB alone
    fp_kept = [r for r in kept if r["source"].startswith("fireprotdb")]
    fp_pairs = cross_ph_pairs(fp_kept)

    gate_pass = len(ext) >= G1_RECORDS and len(pairs) >= G1_PAIRS

    # write dataset v1
    v1 = PROC / "dataset_v1.tsv"
    fields = list(rows[0].keys())
    with open(v1, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in kept:
            w.writerow(r)
    pair_file = PROC / "cross_ph_pairs_raw_gate.tsv"
    with open(pair_file, "w", newline="", encoding="utf-8") as fh:
        if pairs:
            w = csv.DictWriter(fh, fieldnames=list(pairs[0].keys()), delimiter="\t")
            w.writeheader()
            for p in pairs:
                w.writerow(p)

    summary = {
        "input_rows": len(rows),
        "exclusions": dict(reasons),
        "kept_rows": len(kept),
        "kept_by_source": dict(collections.Counter(r["source"] for r in kept)),
        "ionizable_records": len(ion),
        "extreme_ph_ionizable_records": len(ext),
        "extreme_ph_ionizable_by_source": dict(collections.Counter(r["source"] for r in ext)),
        "extreme_ph_ionizable_unique_mutations": len({(r["uniprot"], r["substitution"]) for r in ext}),
        "cross_ph_pairs": len(pairs),
        "cross_ph_pairs_fireprotdb_only": len(fp_pairs),
        "cross_ph_unique_mutations": len(pair_muts),
        "cross_ph_unique_proteins": len({m[0] for m in pair_muts}),
        "cross_ph_by_method": dict(collections.Counter(p["method"] for p in pairs).most_common(8)),
        "cross_ph_dT_max": max((p["dT_K"] for p in pairs), default=None),
        "gate": {
            "criteria": f">= {G1_RECORDS} extreme-pH ionizable records AND >= {G1_PAIRS} cross-pH pairs",
            "extreme_ph": len(ext),
            "pairs": len(pairs),
            "verdict": "PASS" if gate_pass else "FAIL",
        },
        "files": {p.name: sha256_of(p) for p in (v1, pair_file)},
    }
    out = TOPIC / "logs" / "day2_gate_summary.json"
    out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
