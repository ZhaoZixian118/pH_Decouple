#!/usr/bin/env python3
"""rebuild foldx_raw.tsv from the existing FoldX work dirs.

The original code/70_foldx_arm.py parsed every row of Dif_*.fxout and zipped
them with the mutation group.  BuildModel appends a block to Dif_*.fxout each
time it is invoked in the same output directory, so for 19 (pdb, pH) groups
whose directory had been used before, the file contains an older block plus
the current block.  The old parser used the first block, which for 1A2T pH 5.0
came from a different mutation list and misassigned rows.

This script keeps the row membership and order recorded in the original
foldx_raw.tsv (the group order written to individual_list.txt), takes the
LAST len(group) rows of the Dif file (the invocation that produced the rep
PDBs on disk), and rewrites ddg.  No FoldX runs are performed.

Outputs:
  results/foldx_raw.tsv            (corrected; original in results/archive/)
  results/foldx_raw_rebuild.json   (per-group change summary)

The generator code/70_foldx_arm.py is patched to use a clean output directory
and the last block, so a future rerun reproduces this behaviour.
"""

import csv
import json
from collections import defaultdict
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
WORK = Path("work/foldx_runs")


def parse_dif(path):
    rows = []
    for line in open(path, encoding="utf-8", errors="ignore"):
        if line.startswith("Pdb") or not line.strip():
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) > 1:
            try:
                rows.append((cols[0], float(cols[1])))
            except ValueError:
                pass
    return rows


def main():
    raw = list(csv.DictReader(open(RES / "foldx_raw.tsv", encoding="utf-8"), delimiter="\t"))
    groups = defaultdict(list)
    for r in raw:
        groups[(r["pdb"], r["ph"])].append(r)

    changed = []
    missing = []
    new_ddg = {}
    for (pdb, ph), rows in groups.items():
        od = WORK / pdb / f"out_{ph}"
        difs = sorted(od.glob("Dif_*.fxout"), key=lambda p: p.stat().st_mtime)
        if not difs:
            missing.append((pdb, ph, len(rows), 0))
            continue
        parsed = parse_dif(difs[-1])
        if len(parsed) < len(rows):
            missing.append((pdb, ph, len(rows), len(parsed)))
            continue
        use = parsed[-len(rows):]
        for r, (_, ddg) in zip(rows, use):
            key = id(r)
            new_ddg[key] = ddg
            if abs(float(r["ddg"]) - ddg) > 1e-4:
                changed.append({
                    "pdb": pdb, "ph": ph, "substitution": r["substitution"],
                    "old": float(r["ddg"]), "new": ddg,
                })

    if missing:
        raise SystemExit(f"cannot rebuild {len(missing)} groups: {missing[:10]}")

    out = RES / "foldx_raw.tsv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["pdb", "uniprot", "substitution", "ph", "ddg", "status"])
        for r in raw:
            key = id(r)
            ddg = new_ddg.get(key, None)
            if ddg is None:
                w.writerow([r["pdb"], r["uniprot"], r["substitution"], r["ph"], r["ddg"], r["status"]])
            else:
                w.writerow([r["pdb"], r["uniprot"], r["substitution"], r["ph"], f"{ddg:.6f}", r["status"]])

    summary = {
        "rows": len(raw),
        "groups": len(groups),
        "changed_rows": len(changed),
        "changed_groups": sorted({(c["pdb"], c["ph"]) for c in changed}),
        "max_abs_change": max((abs(c["new"] - c["old"]) for c in changed), default=0.0),
        "changed": changed,
    }
    (RES / "foldx_raw_rebuild.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({k: summary[k] for k in ("rows", "groups", "changed_rows",
                                              "changed_groups", "max_abs_change")}, indent=2))


if __name__ == "__main__":
    raise SystemExit(main())
