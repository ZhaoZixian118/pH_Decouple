#!/usr/bin/env python3
"""FoldX 5.1 native pH baseline for the common mutation set.

For every mutation in the 762-mutation common set, FoldX 5.1 BuildModel is run
at each measured pH needed by H1 (extreme-pH records) and H3 (pair endpoints),
on structures repaired with FoldX RepairPDB. Output is a long table
(pdb, uniprot, substitution, pH, ddg) that code/71_foldx_compare.py turns into
H1/H3/within comparisons.

Environment:
  FOLDX   path to the FoldX executable (default: `foldx` on PATH)
  WORK    working root (default work/foldx_runs)
  PILOT   comma list of PDBs to run (optional)
  JOBS    parallel structures (default 6)
"""

import csv
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
CLEAN = TOPIC / "data" / "structures" / "clean"
FOLDX = Path(os.environ.get("FOLDX", "foldx"))
WORK = Path(os.environ.get("WORK", "work/foldx_runs"))
JOBS = int(os.environ.get("JOBS", "6"))
PILOT = {x.strip() for x in os.environ.get("PILOT", "").split(",") if x.strip()}


def load_mutations():
    rows = list(csv.DictReader(open(RES / "cv_predictions.tsv", encoding="utf-8"), delimiter="\t"))
    obs = {}
    for b in ("thermompnn", "esm_if1", "esm2"):
        obs[b] = {(r["uniprot"], r["substitution"]) for r in rows
                  if r["base"] == b and int(r["ionizable"]) == 1
                  and (float(r["ph"]) < 5.5 or float(r["ph"]) > 7.5)}
    common = set.intersection(*obs.values())
    pmap = {}
    for r in csv.DictReader(open(RES / "position_map.tsv", encoding="utf-8"), delimiter="\t"):
        pmap[(r["uniprot"], r["source"], r["source_position"])] = (r["uniprot_position"], r["status"])
    smap = {}
    for r in csv.DictReader(open(RES / "structure_map.tsv", encoding="utf-8"), delimiter="\t"):
        if r["residue_match"] == "1":
            smap[(r["uniprot"], int(r["uniprot_pos"]))] = (r["pdb"], r["chain"], int(r["pdb_resnum"]), r["wt"])
    ds = {}
    for r in csv.DictReader(open(TOPIC / "data" / "processed" / "dataset_v1.tsv", encoding="utf-8"), delimiter="\t"):
        u = r["uniprot"].split(";")[0]
        if (u, r["substitution"]) in common:
            ds[(u, r["substitution"])] = (r["source"], r["position"], r["wt"], r["mt"])
    muts = {}
    for key in common:
        d = ds.get(key)
        if not d:
            continue
        src, pos, wt, mt = d
        up = pmap.get((key[0], src, pos))
        if not up or up[1] != "ok":
            continue
        m = smap.get((key[0], int(up[0])))
        if not m:
            continue
        muts[key] = {"pdb": m[0], "chain": m[1], "resnum": m[2], "wt": m[3], "mt": mt}
    # pH needs
    needs = defaultdict(set)
    for r in rows:
        if r["base"] != "thermompnn":
            continue
        key = (r["uniprot"], r["substitution"])
        if key not in muts:
            continue
        if int(r["ionizable"]) == 1 and (float(r["ph"]) < 5.5 or float(r["ph"]) > 7.5):
            needs[key].add(round(float(r["ph"]), 2))
    pairs = list(csv.DictReader(open(TOPIC / "data" / "processed" / "cross_ph_pairs_v1.tsv", encoding="utf-8"), delimiter="\t"))
    for p in pairs:
        key = (p["uniprot"], p["substitution"])
        if key not in muts:
            continue
        dph = float(p["ph_high"]) - float(p["ph_low"])
        if 1.5 <= dph <= 4.0:
            needs[key].add(round(float(p["ph_low"]), 2))
            needs[key].add(round(float(p["ph_high"]), 2))
    for key in muts:
        needs[key].add(7.0)   # neutral-pH control for the native baseline
    return muts, needs


def run(cmd, cwd, timeout=1800):
    p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=timeout)
    return p.returncode, p.stdout.decode("utf-8", "ignore")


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


def do_pdb(pdb, items):
    """items: list of (key, meta, ph). Returns list of rows."""
    wd = WORK / pdb
    wd.mkdir(parents=True, exist_ok=True)
    src = CLEAN / f"{pdb}.pdb"
    if not src.exists():
        src = TOPIC / "data" / "structures" / "raw" / f"{pdb}.pdb"
    wt = wd / "wt.pdb"
    if not wt.exists():
        shutil.copy2(src, wt)
    rep = wd / "rep.pdb"
    if not rep.exists():
        rc, out = run([str(FOLDX), "--command=RepairPDB", "--pdb=wt.pdb", "--output-dir=./"], wd)
        cand = sorted(wd.glob("*_Repair.pdb"))
        if not cand:
            return [(k, m, ph, None, f"repair_fail:{rc}") for k, m, ph in items]
        shutil.copy2(cand[-1], rep)
    out_rows = []
    by_ph = defaultdict(list)
    for k, m, ph in items:
        by_ph[ph].append((k, m))
    for ph, group in sorted(by_ph.items()):
        mf = wd / "individual_list.txt"
        with open(mf, "w", encoding="utf-8") as fh:
            for k, m in group:
                fh.write(f"{m['wt']}{m['chain']}{m['resnum']}{m['mt']};\n")
        od = wd / f"out_{ph}"
        # BuildModel appends to an existing Dif_*.fxout; a reused output
        # directory therefore mixes blocks from earlier invocations with
        # different mutation lists.  Always start from a clean directory.
        if od.exists():
            shutil.rmtree(od)
        od.mkdir()
        rc, out = run([str(FOLDX), "--command=BuildModel", "--pdb=rep.pdb",
                       "--mutant-file=individual_list.txt", f"--pH={ph}",
                       "--temperature=298", "--numberOfRuns=1", f"--output-dir=./out_{ph}"], wd)
        difs = sorted(od.glob("Dif_*.fxout"), key=lambda p: p.stat().st_mtime)
        if not difs:
            for k, m in group:
                out_rows.append((k, m, ph, None, f"build_fail:{rc}"))
            continue
        parsed = parse_dif(difs[-1])
        if len(parsed) < len(group):
            for k, m in group:
                out_rows.append((k, m, ph, None, f"short_dif:{len(parsed)}<{len(group)}"))
            continue
        # Use the last block (the invocation just run); earlier blocks may
        # come from appends with a different list.  Rows within a block are
        # in individual_list order, which is the group order.
        parsed = parsed[-len(group):]
        for (k, m), (name, ddg) in zip(group, parsed):
            out_rows.append((k, m, ph, ddg, "ok"))
    return out_rows


def main():
    muts, needs = load_mutations()
    by_pdb = defaultdict(list)
    for key, m in muts.items():
        for ph in sorted(needs.get(key, [])):
            by_pdb[m["pdb"]].append((key, m, ph))
    pdbs = sorted(by_pdb)
    if PILOT:
        pdbs = [p for p in pdbs if p in PILOT]
    print(f"mutations {len(muts)} pdbs {len(pdbs)} jobs {JOBS}", flush=True)
    WORK.mkdir(parents=True, exist_ok=True)
    all_rows = []
    with ProcessPoolExecutor(max_workers=JOBS) as ex:
        futs = {ex.submit(do_pdb, pdb, by_pdb[pdb]): pdb for pdb in pdbs}
        for i, f in enumerate(as_completed(futs), 1):
            pdb = futs[f]
            try:
                rows = f.result()
            except Exception as exc:  # noqa: BLE001
                print(pdb, "ERROR", exc, flush=True)
                continue
            all_rows.extend(rows)
            print(f"[{i}/{len(pdbs)}] {pdb} rows {len(rows)}", flush=True)
    out = RES / ("foldx_raw_pilot.tsv" if PILOT else "foldx_raw.tsv")
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["pdb", "uniprot", "substitution", "ph", "ddg", "status"])
        for (k, m, ph, ddg, status) in all_rows:
            w.writerow([m["pdb"], k[0], k[1], ph, "" if ddg is None else f"{ddg:.6f}", status])
    print("wrote", out, len(all_rows))


if __name__ == "__main__":
    sys.exit(main())
