#!/usr/bin/env python3
"""combined physical-key FoldX/GeoDDG manifest."""

import csv
import importlib.util
import json
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
OUT = RES / "mutant_structure_manifest_foldx.tsv"
SUM = RES / "mutant_structure_manifest_foldx.json"


def load_cal():
    spec = importlib.util.spec_from_file_location("cal33", TOPIC / "code" / "33_calibrate.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    cal = load_cal()
    cal_rows, _ = cal.build_rows()
    # The calibration row is the authority for chain/PDB numbering.
    struct_of = {}
    for r in cal_rows:
        struct_of[(r["uniprot"], r["pdb"], r["substitution"])] = (
            r["chain"], int(r["pdb_resnum"]), r["wt"], r["mt"])

    built = {}
    for fn in ("mutant_structure_manifest.tsv",
               "mutant_structure_manifest_geoddg.tsv",
               "mutant_structure_manifest_missing.tsv"):
        p = RES / fn
        if not p.exists():
            continue
        for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
            if r["status"] != "ok" or not r["mutant_pdb"]:
                continue
            built[(r["uniprot"], r["pdb"], r["chain"], int(r["pdb_resnum"]),
                   r["wt"], r["mt"])] = r

    # One structural pH-7 row per physical mutation.
    fx = {}
    for r in csv.DictReader(open(RES / "foldx_raw_physical.tsv", encoding="utf-8"),
                            delimiter="\t"):
        if r["status"] != "ok":
            continue
        key = (r["uniprot"], r["pdb"], r["substitution"])
        if key not in fx or float(r["ph"]) == 7.0:
            fx[key] = r

    rows = {}
    missing = []
    alias_groups = {}
    for key in sorted(fx):
        u, pdb, sub = key
        if key not in struct_of:
            missing.append({"key": "|".join(key), "reason": "no_calibration_row"})
            continue
        chain, resnum, wt, mt = struct_of[key]
        rec = built.get((u, pdb, chain, resnum, wt, mt))
        if rec is None:
            missing.append({"key": "|".join(key), "reason": "no_built_structure",
                            "chain": chain, "pdb_resnum": resnum})
            continue
        pkey = (u, pdb, chain, resnum, wt, mt)
        q = dict(rec)
        q["substitution"] = sub
        rows[pkey] = q
        alias_groups.setdefault(pkey, []).append(sub)

    # Alias map is used by 93c to canonicalise GeoDDG outputs.  Build it from
    # the raw FoldX table, not from the collapsed physical table (which has
    # already lost the aliases).
    alias = json.loads((RES / "alias_to_physical_map.json").read_text(encoding="utf-8"))
    phys_map = {}
    for r in csv.DictReader(open(RES / "foldx_raw.tsv", encoding="utf-8"),
                            delimiter="\t"):
        if r["status"] != "ok":
            continue
        canon = alias.get(f"{r['uniprot']}|{r['substitution']}", r["substitution"])
        phys_map[f"{r['uniprot']}|{r['substitution']}"] = canon
    (RES / "foldx_phys_map.json").write_text(json.dumps(phys_map, indent=2),
                                             encoding="utf-8")

    keys = ["uniprot", "pdb", "chain", "pdb_resnum", "wt", "mt",
            "substitution", "mutant_pdb", "status", "foldx_rc",
            "foldx_seconds", "dif_rows", "job"]
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
        w.writeheader()
        for k in sorted(rows):
            w.writerow({x: rows[k].get(x, "") for x in keys})

    n_raw = len({(r["uniprot"], r["substitution"])
                 for r in csv.DictReader(open(RES / "foldx_raw.tsv", encoding="utf-8"),
                                         delimiter="\t") if r["status"] == "ok"})
    summary = {
        "foldx_raw_mutations": n_raw,
        "foldx_physical_mutations": len(fx),
        "combined_ok": len(rows),
        "collapsed_aliases": n_raw - len(fx),
        "alias_groups_with_multiple": sum(1 for v in alias_groups.values() if len(v) > 1),
        "missing": len(missing),
        "missing_examples": missing[:30],
    }
    SUM.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    if missing:
        raise SystemExit(f"98 incomplete: {len(missing)} physical mutations unmapped")


if __name__ == "__main__":
    main()
