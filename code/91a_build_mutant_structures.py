#!/usr/bin/env python3
"""FoldX 5.1 mutant structures at pH 7.0.

Builds, for every unique structural mutation in the 8,201-row calibration
table whose *mutant* residue is ionizable, a FoldX BuildModel model started
from a pH-independent RepairPDB structure.  All BuildModel calls use
pH 7.0, 298 K, ionic strength 0.05 M and numberOfRuns=1, so the same mutation
has exactly one static mutant structure across every measured-pH row.  This is
the anti-leakage invariant required by the mutant-state PROPKA3 arm.

The crystallographic chain used for the WT PROPKA features is isolated before
RepairPDB/BuildModel.  This keeps the FoldX model on the same chain as the
calibration features and avoids repairing large crystal contacts or NMR
ensembles that are irrelevant to the mutation site.

Outputs
  work/mutpka/mutants/<id>.pdb              mutant models (one per mutation)
  results/mutant_structure_manifest.tsv     mutation -> model + QC status
  results/mutant_structure_build.json       counts and failures

The script is resumable: completed manifest rows with an existing model are
skipped, and completed chain-isolated RepairPDB caches are reused.  Existing
pH 7 caches under tools/foldx5.1/runs/27 and work/mutpka/wt/<pdb>/ are read
only; nothing in those trees is modified.
"""

import csv
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import time
import traceback
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
WORK = TOPIC / "work" / "mutpka"
FOLDX = Path(os.environ.get(
    "FOLDX", "foldx"))
OLD_RUNS = Path("work/foldx_runs")
RAW = TOPIC / "data" / "structures" / "raw"
CHUNK = int(os.environ.get("CHUNK", "20"))
JOBS = int(os.environ.get("JOBS", "4"))
FORCE = os.environ.get("FORCE", "") == "1"
PILOT = {x.strip() for x in os.environ.get("PILOT", "").split(",") if x.strip()}
MODE = os.environ.get("MODE", "mt")
MANIFEST_OUT = os.environ.get("MANIFEST_OUT", "mutant_structure_manifest.tsv")
SUMMARY_OUT = os.environ.get("SUMMARY_OUT", "mutant_structure_build.json")

AA3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
    "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
    "Y": "TYR", "V": "VAL",
}


def load_cal():
    spec = importlib.util.spec_from_file_location(
        "cal33", TOPIC / "code" / "33_calibrate.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def inventory():
    cal = load_cal()
    rows, _ = cal.build_rows()
    smap = cal.load_structure_map()
    # structure_map carries the WT identity at the mapped PDB position; a
    # dataset row whose WT disagrees is a numbering error, not a mutation.
    smwt = {}
    for r in csv.DictReader(open(RES / "structure_map.tsv", encoding="utf-8"),
                            delimiter="\t"):
        if r["residue_match"] == "1":
            smwt[(r["uniprot"], int(r["uniprot_pos"]))] = r["wt"]
    if MODE == "missing":
        out = {}
        for r in csv.DictReader(open(RES / os.environ["MISSING_FILE"], encoding="utf-8"),
                                delimiter="\t"):
            key = (r["uniprot"], r["pdb"], r["chain"], int(r["pdb_resnum"]),
                   r["wt"], r["mt"])
            out[key] = {"uniprot": r["uniprot"], "pdb": r["pdb"], "chain": r["chain"],
                        "resnum": int(r["pdb_resnum"]), "wt": r["wt"], "mt": r["mt"],
                        "mut": f"{r['wt']}{r['chain']}{int(r['pdb_resnum'])}{r['mt']}"}
        return out
    foldx_keys = None
    if MODE == "foldx_wt":
        foldx_keys = set()
        for q in csv.DictReader(open(RES / "foldx_raw_physical.tsv", encoding="utf-8"),
                                delimiter="\t"):
            if q["status"] == "ok":
                foldx_keys.add((q["uniprot"], q["pdb"], q["substitution"]))
    out = {}
    for r in rows:
        if MODE == "foldx_wt":
            if (r["uniprot"], r["pdb"], r["substitution"]) not in foldx_keys:
                continue
            if r["mt"] in cal.IONIZABLE or r["wt"] not in cal.IONIZABLE:
                continue
        elif r["mt"] not in cal.IONIZABLE:
            continue
        pdb, chain, resnum = smap[(r["uniprot"], r["uniprot_pos"])]
        if smwt.get((r["uniprot"], r["uniprot_pos"]), r["wt"]) != r["wt"]:
            continue
        key = (r["uniprot"], pdb, chain, int(resnum), r["wt"], r["mt"])
        out[key] = {
            "uniprot": r["uniprot"], "pdb": pdb, "chain": chain,
            "resnum": int(resnum), "wt": r["wt"], "mt": r["mt"],
            "substitution": r["substitution"],
            "mut": f"{r['wt']}{chain}{int(resnum)}{r['mt']}",
        }
    return out


def pdb_residue_ok(path, m):
    """Check that the intended WT residue is present in the FoldX model."""
    try:
        import gemmi
        st = gemmi.read_structure(str(path))
        if not st:
            return False, "unreadable"
        model = st[0]
        if m["chain"] not in [c.name for c in model]:
            return False, "chain_missing"
        for res in model[m["chain"]]:
            if res.seqid.num == m["resnum"] and not res.seqid.icode.strip():
                got = res.name.strip().upper()
                if got == AA3[m["wt"]]:
                    return True, ""
                return False, f"wt_mismatch:{got}!={AA3[m['wt']]}"
        return False, "residue_missing"
    except Exception as exc:  # noqa: BLE001
        return False, f"check_error:{type(exc).__name__}"


def model_id(m):
    return f"{m['pdb']}_{m['chain']}_{m['resnum']}_{m['wt']}{m['mt']}"


def run(cmd, cwd, timeout=7200):
    t0 = time.time()
    p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=timeout)
    return p.returncode, p.stdout.decode("utf-8", "ignore"), time.time() - t0


def extract_chain(src, dst, chain):
    """Write model 0 of one chain, dropping hetero groups and waters."""
    import gemmi
    st = gemmi.read_structure(str(src))
    if not st or len(st) == 0:
        raise RuntimeError("unreadable")
    model = st[0]
    if chain not in [c.name for c in model]:
        raise RuntimeError(f"chain {chain} missing")
    out = gemmi.Structure()
    out.spacegroup_hm = st.spacegroup_hm or "P 1"
    out.cell = st.cell
    nm = gemmi.Model("1")
    nc = gemmi.Chain(chain)
    n = 0
    for res in model[chain]:
        if res.het_flag == "H":
            continue
        if res.name.strip().upper() not in AA3.values():
            continue
        nc.add_residue(res)
        n += 1
    if n == 0:
        raise RuntimeError("no standard residues")
    nm.add_chain(nc)
    out.add_model(nm)
    out.write_pdb(str(dst))


def ensure_wt(pdb, chain):
    """Return a chain-isolated, repaired WT structure."""
    wt_dir = WORK / "wt" / f"{pdb}_{chain}"
    wt_dir.mkdir(parents=True, exist_ok=True)
    dst = wt_dir / "rep.pdb"
    if dst.exists() and not FORCE:
        return dst, "cache"
    # Completed full-structure repairs from the earlier (pre-chain-isolation)
    # run, and the official pH-7 FoldX caches, can be reused by extracting the
    # requested chain; no new RepairPDB is needed.
    legacy = [
        WORK / "wt" / pdb / "rep.pdb",
        OLD_RUNS / pdb / "rep.pdb",
        OLD_RUNS / pdb / "wt_Repair.pdb",
    ]
    for cand in legacy:
        if cand.exists():
            try:
                extract_chain(cand, dst, chain)
                return dst, "reused_cache"
            except Exception:  # noqa: BLE001
                continue
    src = RAW / f"{pdb}.pdb"
    if not src.exists():
        raise FileNotFoundError(f"no raw structure for {pdb}")
    # Repair only the chain used by the calibration, not the full crystal
    # complex or every model of an NMR ensemble.
    extract_chain(src, wt_dir / "wt.pdb", chain)
    rc, out, secs = run([str(FOLDX), "--command=RepairPDB", "--pdb=wt.pdb",
                         "--output-dir=./"], wt_dir)
    cand = sorted(wt_dir.glob("*_Repair.pdb"))
    if not cand:
        raise RuntimeError(f"RepairPDB failed rc={rc}: {out[-400:]}")
    shutil.copy2(cand[-1], dst)
    return dst, f"repaired:{secs:.0f}s"


def build_chunk(task):
    """Run one FoldX BuildModel batch; return manifest rows."""
    (pdb, chain), wt_path, items = task
    tag = (f"{pdb}_{chain}_{items[0]['resnum']}_"
           f"{items[-1]['resnum']}_{len(items)}")
    jd = WORK / "jobs" / tag
    jd.mkdir(parents=True, exist_ok=True)
    rep = jd / "rep.pdb"
    if not rep.exists():
        shutil.copy2(wt_path, rep)
    with open(jd / "individual_list.txt", "w", encoding="utf-8") as fh:
        for m in items:
            fh.write(f"{m['mut']};\n")
    od = jd / "out_7.0"
    if od.exists():
        shutil.rmtree(od)
    od.mkdir()
    rc, out, secs = run([
        str(FOLDX), "--command=BuildModel", "--pdb=rep.pdb",
        "--mutant-file=individual_list.txt", "--pH=7.0",
        "--temperature=298", "--ionStrength=0.05", "--numberOfRuns=1",
        "--output-dir=./out_7.0",
    ], jd)
    rows = []
    dif = od / "Dif_rep.fxout"
    parsed = 0
    if dif.exists():
        parsed = sum(1 for ln in open(dif, encoding="utf-8", errors="ignore")
                     if ln.strip() and not ln.startswith("Pdb"))
    for i, m in enumerate(items, 1):
        src = od / f"rep_{i}.pdb"
        dst = WORK / "mutants" / f"{model_id(m)}.pdb"
        dst.parent.mkdir(parents=True, exist_ok=True)
        status = "ok" if src.exists() else f"missing_rep:{rc}"
        if src.exists():
            shutil.copy2(src, dst)
        rows.append({
            "uniprot": m["uniprot"], "pdb": m["pdb"], "chain": m["chain"],
            "pdb_resnum": m["resnum"], "wt": m["wt"], "mt": m["mt"],
            "substitution": m.get("substitution", f"{m['wt']}{m['resnum']}{m['mt']}"),
            "mutant_pdb": str(dst) if src.exists() else "",
            "status": status, "foldx_rc": rc, "foldx_seconds": round(secs, 1),
            "dif_rows": parsed, "job": tag,
        })
    return rows


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    (WORK / "mutants").mkdir(exist_ok=True)
    inv = inventory()
    if PILOT:
        inv = {k: m for k, m in inv.items() if m["pdb"] in PILOT}
    print(f"unique mutant-ionizable structural mutations: {len(inv)}", flush=True)

    man_path = RES / MANIFEST_OUT
    done = {}
    if man_path.exists() and not FORCE:
        for r in csv.DictReader(open(man_path, encoding="utf-8"), delimiter="\t"):
            if r["status"] == "ok" and Path(r["mutant_pdb"]).exists():
                done[(r["uniprot"], r["pdb"], r["chain"], int(r["pdb_resnum"]),
                      r["wt"], r["mt"])] = r
    todo = [m for k, m in inv.items() if k not in done]
    print(f"already done {len(done)}; todo {len(todo)}", flush=True)

    by_struct = defaultdict(list)
    for m in todo:
        by_struct[(m["pdb"], m["chain"])].append(m)

    tasks = []
    invalid_rows = []
    # Repair missing WT structures in parallel.  Chain isolation keeps peak
    # memory low even for large crystal contacts.
    wt_map = {}
    with ProcessPoolExecutor(max_workers=JOBS) as ex:
        futs = {ex.submit(ensure_wt, pdb, chain): (pdb, chain)
                for pdb, chain in sorted(by_struct)}
        for k, f in enumerate(as_completed(futs), 1):
            key = futs[f]
            try:
                wt_map[key] = f.result()[0]
            except Exception:  # noqa: BLE001
                print(f"WT {key}: ERROR {traceback.format_exc()[-300:]}", flush=True)
            if k % 20 == 0:
                print(f"  WT {k}/{len(futs)}", flush=True)

    for key, items in sorted(by_struct.items()):
        items = sorted(items, key=lambda x: (x["resnum"], x["mt"]))
        wt_path = wt_map.get(key)
        if wt_path is None:
            for m in items:
                invalid_rows.append({
                    "uniprot": m["uniprot"], "pdb": m["pdb"], "chain": m["chain"],
                    "pdb_resnum": m["resnum"], "wt": m["wt"], "mt": m["mt"],
                    "substitution": m.get("substitution", f"{m['wt']}{m['resnum']}{m['mt']}"),
                    "mutant_pdb": "", "status": "wt_repair_failed",
                    "foldx_rc": -1, "foldx_seconds": 0, "dif_rows": 0,
                    "job": "repair",
                })
            continue
        print(f"WT {key}: ready", flush=True)
        valid = []
        for m in items:
            ok, reason = pdb_residue_ok(wt_path, m)
            if ok:
                valid.append(m)
            else:
                invalid_rows.append({
                    "uniprot": m["uniprot"], "pdb": m["pdb"], "chain": m["chain"],
                    "pdb_resnum": m["resnum"], "wt": m["wt"], "mt": m["mt"],
                    "substitution": m.get("substitution", f"{m['wt']}{m['resnum']}{m['mt']}"),
                    "mutant_pdb": "", "status": f"wt_check:{reason}",
                    "foldx_rc": -1, "foldx_seconds": 0, "dif_rows": 0,
                    "job": "precheck",
                })
        if len(valid) < len(items):
            print(f"  {key}: {len(items)-len(valid)} precheck rejects", flush=True)
        for i in range(0, len(valid), CHUNK):
            tasks.append((key, wt_path, valid[i:i + CHUNK]))
    print(f"FoldX jobs: {len(tasks)} (chunk={CHUNK}, workers={JOBS})", flush=True)

    rows = list(done.values()) + invalid_rows
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=JOBS) as ex:
        futs = {ex.submit(build_chunk, t): t for t in tasks}
        for k, f in enumerate(as_completed(futs), 1):
            key, _, items = futs[f]
            try:
                got = f.result()
            except Exception:  # noqa: BLE001
                err = traceback.format_exc()[-500:]
                got = [{
                    "uniprot": m["uniprot"], "pdb": m["pdb"], "chain": m["chain"],
                    "pdb_resnum": m["resnum"], "wt": m["wt"], "mt": m["mt"],
                    "substitution": m.get("substitution", f"{m['wt']}{m['resnum']}{m['mt']}"),
                    "mutant_pdb": "", "status": "error", "foldx_rc": -1,
                    "foldx_seconds": 0, "dif_rows": 0, "job": err,
                } for m in items]
            rows.extend(got)
            ok = sum(1 for r in got if r["status"] == "ok")
            print(f"[{k}/{len(tasks)}] {key} {ok}/{len(got)} ok "
                  f"({time.time()-t0:.0f}s)", flush=True)

    # Deduplicate by mutation key (last write wins), then write atomically.
    dedup = {}
    for r in rows:
        key = (r["uniprot"], r["pdb"], r["chain"], int(r["pdb_resnum"]),
               r["wt"], r["mt"])
        dedup[key] = r
    keys = ["uniprot", "pdb", "chain", "pdb_resnum", "wt", "mt",
            "substitution", "mutant_pdb", "status", "foldx_rc",
            "foldx_seconds", "dif_rows", "job"]
    tmp = man_path.with_suffix(".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
        w.writeheader()
        for k in sorted(dedup, key=lambda x: (x[1], x[2], x[3], x[5])):
            w.writerow(dedup[k])
    tmp.replace(man_path)

    ok = sum(1 for r in dedup.values() if r["status"] == "ok")
    summary = {
        "inventory_mutations": len(inv),
        "manifest_mutations": len(dedup),
        "ok": ok,
        "failed": len(dedup) - ok,
        "coverage": ok / len(inv) if inv else 0.0,
        "pdbs": len({k[1] for k in inv}),
        "structures": len(by_struct),
        "jobs": len(tasks),
        "wall_seconds": round(time.time() - t0, 1),
        "failures": [r for r in dedup.values() if r["status"] != "ok"][:50],
    }
    (RES / SUMMARY_OUT).write_text(
        json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "failures"},
                     indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
