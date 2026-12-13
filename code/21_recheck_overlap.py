#!/usr/bin/env python3
"""Check cross-database overlap using canonical positions.

Matching by raw mutation notation misses numbering-shifted proteins. This
script recomputes overlap after canonical numbering and reports shared-citation
and sign-consistency statistics.
"""

import csv
import json
import statistics
from collections import defaultdict
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
PROC = TOPIC / "data" / "processed"
RES = TOPIC / "results"


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sx = sum((x - mx) ** 2 for x in xs) ** 0.5
    sy = sum((y - my) ** 2 for y in ys) ** 0.5
    if sx == 0 or sy == 0:
        return None
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (sx * sy)


def main():
    rows = list(csv.DictReader(open(PROC / "dataset_v1.tsv", encoding="utf-8"), delimiter="\t"))
    pmap = {}
    for r in csv.DictReader(open(RES / "position_map.tsv", encoding="utf-8"), delimiter="\t"):
        pmap[(r["uniprot"], r["source"], r["source_position"])] = (
            int(r["uniprot_position"]) if r["uniprot_position"] else None,
            r["status"])

    # dominant ThermoMutDB offset per protein (for stratification)
    off_by_protein = defaultdict(list)
    for r in csv.DictReader(open(RES / "position_map.tsv", encoding="utf-8"), delimiter="\t"):
        if r["source"].startswith("thermomutdb") and r["offset"]:
            off_by_protein[r["uniprot"]].append(int(r["offset"]))

    def dominant_offset(acc):
        vals = off_by_protein.get(acc)
        return statistics.mode(vals) if vals else 0

    # key = (uniprot, canonical position, wt, mt); value = list of raw ddG per source
    by_key = defaultdict(lambda: {"fireprotdb": [], "thermomutdb": []})
    pubs_by_key = defaultdict(lambda: {"fireprotdb": set(), "thermomutdb": set()})
    status_seen = defaultdict(set)
    for r in rows:
        uni, src = r["uniprot"], r["source"]
        pos, status = pmap.get((uni, src, r["position"]), (None, "unmapped"))
        if pos is None:
            continue
        key = (uni, pos, r["wt"], r["mt"])
        bucket = "fireprotdb" if src.startswith("fireprotdb") else "thermomutdb"
        try:
            raw = float(r["ddg_raw"])
        except (TypeError, ValueError):
            continue
        by_key[key][bucket].append(raw)
        pub = (r.get("publication") or "").strip()
        if pub:
            pubs_by_key[key][bucket].add(pub)
        status_seen[key].add(status)

    shared = [k for k, v in by_key.items() if v["fireprotdb"] and v["thermomutdb"]]
    xs, ys = [], []
    strata = {"offset0": ([], []), "shifted": ([], [])}
    for k in shared:
        fp = statistics.median(by_key[k]["fireprotdb"])
        tm = statistics.median(by_key[k]["thermomutdb"])
        xs.append(fp)
        ys.append(tm)
        grp = "offset0" if dominant_offset(k[0]) == 0 else "shifted"
        strata[grp][0].append(fp)
        strata[grp][1].append(tm)

    with open(RES / "overlap_points.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["uniprot", "fireprotdb_raw_ddg", "thermomutdb_raw_ddg", "stratum"])
        for k in shared:
            fp = statistics.median(by_key[k]["fireprotdb"])
            tm = statistics.median(by_key[k]["thermomutdb"])
            w.writerow([k[0], round(fp, 3), round(tm, 3),
                        "offset 0" if dominant_offset(k[0]) == 0 else "shifted"])
    # Literature provenance: does each shared mutation trace to the same
    # publication (PubMed ID) in both databases?  This is the number quoted as
    # "98.9% (3,576/3,615) of the cross-database overlap is the same literature".
    shared_citation = [k for k in shared
                       if pubs_by_key[k]["fireprotdb"] & pubs_by_key[k]["thermomutdb"]]
    out = {
        "shared_mutations_canonical": len(shared),
        "n_total_overlap": len(shared),
        "n_shared_citations": len(shared_citation),
        "shared_citation_pct": (100.0 * len(shared_citation) / len(shared)
                                if shared else None),
        "pearson_raw": pearson(xs, ys),
        "pearson_after_flipping_thermomutdb": pearson(xs, [-y for y in ys]),
        "n_with_absddg_gt_0_5": sum(1 for x, y in zip(xs, ys) if abs(x) > 0.5 and abs(y) > 0.5),
        "opposite_signs_absddg_gt_0_5": sum(
            1 for x, y in zip(xs, ys) if abs(x) > 0.5 and abs(y) > 0.5 and x * y < 0),
        "strata": {
            name: {
                "n": len(v[0]),
                "pearson_raw": pearson(v[0], v[1]),
                "proteins": sorted({k[0] for k in shared
                                    if (dominant_offset(k[0]) == 0) == (name == "offset0")}),
            }
            for name, v in strata.items()
        },
        "note": "raw ddG per source (FireProtDB destabilising-positive, ThermoMutDB stabilising-positive)",
    }
    RES.mkdir(exist_ok=True)
    (RES / "overlap_recheck.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
