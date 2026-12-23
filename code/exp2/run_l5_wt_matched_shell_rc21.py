#!/usr/bin/env python3
"""
RC2.1 Surgical Fix: Matched 10.0 A local-shell FastRelax + repaired PypKa for WT structures.

Adapted to the local repository layout:
  * Uses the exact same `_relax_one()` protocol as the 45 mutant relaxations
    (talaris2014 + restore_talaris_behavior, 10 A NeighborhoodResidueSelector,
    RestrictToRepacking + IncludeCurrent + PreventRepackingRLT outside, 2 repeats,
    lowest-energy pose) to guarantee WT/mutant symmetry.
  * Reuses all 90 already-relaxed mutant PypKa curves; computes only
    `WT_{pdb}_shell_{pos}_relax.pdb` for each unique (pdb, pos) site in the cohort
    and runs the RC2-patched PypKa (His fix) at eps=4, 10 in isolated working
    directories.
  * Launches PyRosetta relaxation under the PyRosetta env; the PypKa phase is
    executed in a child process under the topic-local `pb_pypka310` venv so both
    compiled stacks remain isolated.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[3]
WORK = REPO / "work/UPGRADE_v21_JCIM_JCTC"
COHORT_TSV = WORK / "02_cohort/exp2_golden_cohort_points.tsv"
RELAX_DIR = WORK / "04_pyrosetta_ph/l5_relax"
WT_SHELL_SUMMARY = WORK / "04_pyrosetta_ph/l5_wt_shell_relax_summary_rc21.jsonl"
WT_CURVES_CKPT = WORK / "04_pyrosetta_ph/pypka_relaxed_wt_shell_rc21_raw.jsonl"
RIGID_PYPKA_SCRIPT = WORK / "03_continuum_pb/run_pypka_wt_mut.py"
ORIG_RELAX_CURVES = WORK / "03_continuum_pb/pypka_relaxed_out/pypka_relaxed_curves.jsonl"
RC21_RAW_CURVES = WORK / "04_pyrosetta_ph/pypka_relaxed_curves_rc21_raw.jsonl"
RC21_FIXED_CURVES = WORK / "04_pyrosetta_ph/pypka_relaxed_curves_rc21.jsonl"
RC21_NONE_TSV = WORK / "04_pyrosetta_ph/pypka_relaxed_none_site_resolution_rc21.tsv"
FIX_SCRIPT = WORK / "05_analysis_figs/fix_pypka_charge_curves.py"
WT_PDB_MAP = {
    "1A2T": REPO / "work/mutpka/wt/1A2T_A/rep.pdb",
    "107L": REPO / "work/mutpka/wt/107L_A/rep.pdb",
}
PB_PYTHON = WORK / "00_env/pb_pypka310/bin/python"
PB_LIB = WORK / "00_env/pb_pypka310/lib"


def _parse_pos(sub: str) -> int:
    m = re.match(r"^[A-Z](\d+)[A-Z]$", sub.strip())
    if not m:
        raise ValueError(f"Cannot parse position from substitution: {sub}")
    return int(m.group(1))


def _relax_wt_task(args):
    pdb_id, pos, wt_pdb_str, out_pdb_str, seed = args
    t0 = time.time()
    out_pdb = Path(out_pdb_str)
    if out_pdb.exists() and out_pdb.stat().st_size > 1000:
        return {"key": f"WT_{pdb_id}_shell_{pos}", "pdb": pdb_id, "pos": pos,
                "status": "cached", "out_pdb": out_pdb_str}
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from run_l5_relax_pb import _relax_one
    res = _relax_one((wt_pdb_str, int(pos), out_pdb_str, 2, int(seed)))
    return {
        "key": f"WT_{pdb_id}_shell_{pos}", "pdb": pdb_id, "pos": int(pos),
        "status": res.get("status", "ok"), "best_score": res.get("best_score"),
        "elapsed_s": res.get("elapsed_s", round(time.time() - t0, 2)),
        "out_pdb": res.get("pdb_out", out_pdb_str),
    }


def _pypka_one(key, pdb_path, eps_in, ncpus, outjson):
    """Standalone PypKa child entry (run in its own OS process)."""
    import traceback
    sys.path.insert(0, str(RIGID_PYPKA_SCRIPT.parent))
    t0 = time.time()
    try:
        import run_pypka_wt_mut as rpw
        curve = rpw.compute_pypka_charge_curve(str(pdb_path), eps_in=float(eps_in), ncpus=int(ncpus))
        rec = {"key": key, "eps_in": float(eps_in), "status": "ok",
               "elapsed_s": round(time.time() - t0, 1), **curve}
    except Exception as exc:  # noqa: BLE001
        rec = {"key": key, "eps_in": float(eps_in),
               "status": f"error: {type(exc).__name__}: {exc}",
               "traceback": traceback.format_exc()[-2000:],
               "elapsed_s": round(time.time() - t0, 1)}
    Path(outjson).write_text(json.dumps(rec))


def _launch_pypka_subprocess(task, env):
    key, pdb_path, eps_in, ncpus, work_root = task
    wd = Path(work_root) / f"{key}_eps{eps_in:g}"
    wd.mkdir(parents=True, exist_ok=True)
    outjson = wd / "result.json"
    cmd = [
        str(PB_PYTHON), str(Path(__file__).resolve()),
        "--pypka-one", "--key", key, "--pdb", pdb_path,
        "--eps", str(eps_in), "--ncpus", str(ncpus),
        "--outjson", str(outjson),
    ]
    t0 = time.time()
    with open(wd / "pypka.log", "w") as lf:
        r = subprocess.run(cmd, cwd=str(wd), env=env, stdout=lf, stderr=subprocess.STDOUT)
    if outjson.exists():
        return json.loads(outjson.read_text())
    return {"key": key, "eps_in": float(eps_in),
            "status": f"error: subprocess rc={r.returncode} (no result.json)",
            "elapsed_s": round(time.time() - t0, 1)}


def run_relax_phase(unique_sites):
    RELAX_DIR.mkdir(parents=True, exist_ok=True)
    tasks = []
    for pdb_id, pos in unique_sites:
        wt_pdb = WT_PDB_MAP[pdb_id]
        assert wt_pdb.exists(), f"Missing WT PDB: {wt_pdb}"
        out_pdb = RELAX_DIR / f"WT_{pdb_id}_shell_{pos}_relax.pdb"
        tasks.append((pdb_id, pos, str(wt_pdb), str(out_pdb), 2000 + pos))
    print(f"[RC2.1][RELAX] {len(tasks)} WT matched-shell tasks (4 workers)", flush=True)
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    summaries = []
    with ProcessPoolExecutor(max_workers=4, mp_context=ctx) as ex:
        futs = [ex.submit(_relax_wt_task, t) for t in tasks]
        for fut in as_completed(futs):
            rec = fut.result()
            summaries.append(rec)
            print(f"  [RELAX] {rec['key']}: {rec['status']} score={rec.get('best_score')}", flush=True)
    with open(WT_SHELL_SUMMARY, "w", encoding="utf-8") as f:
        for rec in sorted(summaries, key=lambda x: x["key"]):
            f.write(json.dumps(rec) + "\n")
    print(f"[RC2.1][RELAX] wrote {WT_SHELL_SUMMARY}", flush=True)


def run_pypka_phase(unique_sites, workers=4, ncpus=4):
    WT_CURVES_CKPT.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if WT_CURVES_CKPT.exists():
        for line in open(WT_CURVES_CKPT):
            line = line.strip()
            if not line:
                continue
            try:
                r = json.loads(line)
                if not str(r.get("status", "ok")).startswith("error"):
                    done.add((r["key"], round(float(r["eps_in"]), 1)))
            except json.JSONDecodeError:
                pass
    work_root = RELAX_DIR.parent / "rc21_pypka_work"
    tasks = []
    for pdb_id, pos in unique_sites:
        key = f"WT_{pdb_id}_shell_{pos}"
        out_pdb = RELAX_DIR / f"{key}_relax.pdb"
        assert out_pdb.exists(), f"Missing relaxed WT shell PDB: {out_pdb}"
        for eps in (4.0, 10.0):
            if (key, eps) not in done:
                tasks.append((key, str(out_pdb), eps, int(ncpus), str(work_root)))
    print(f"[RC2.1][PYPKA] queued {len(tasks)} tasks across {workers} subprocess workers (ncpus={ncpus} each)", flush=True)
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = str(PB_LIB) + (":" + env["LD_LIBRARY_PATH"] if env.get("LD_LIBRARY_PATH") else "")
    if tasks:
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futs = {ex.submit(_launch_pypka_subprocess, t, env): t for t in tasks}
            for k, fut in enumerate(as_completed(futs), 1):
                rec = fut.result()
                with open(WT_CURVES_CKPT, "a", encoding="utf-8") as f:
                    f.write(json.dumps(rec) + "\n")
                if rec.get("status") == "ok":
                    print(f"  [PYPKA {k}/{len(tasks)}] {rec['key']} eps={rec['eps_in']:g} "
                          f"sites={len(rec.get('site_pkas', {}))} ({rec.get('elapsed_s')}s)", flush=True)
                else:
                    print(f"  [PYPKA {k}/{len(tasks)}] ERROR {rec['key']} eps={rec['eps_in']:g}: {rec.get('status')}", flush=True)
    wt_curves = []
    for line in open(WT_CURVES_CKPT):
        line = line.strip()
        if not line:
            continue
        rec = json.loads(line)
        if str(rec.get("status", "ok")).startswith("error"):
            continue
        wt_curves.append(rec)
    dedup = {}
    for rec in wt_curves:
        dedup[(rec["key"], round(float(rec["eps_in"]), 1))] = rec
    wt_curves = list(dedup.values())
    print(f"[RC2.1][MERGE] WT shell curves: {len(wt_curves)}", flush=True)

    kept_mut_curves = []
    with open(ORIG_RELAX_CURVES, "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            rec = json.loads(line)
            if not str(rec["key"]).startswith("WT_"):
                kept_mut_curves.append(rec)
    assert len(kept_mut_curves) == 90, f"Expected 90 relaxed mutant curves, got {len(kept_mut_curves)}"
    all_curves = sorted(kept_mut_curves + wt_curves, key=lambda x: (x["key"], float(x["eps_in"])))
    with open(RC21_RAW_CURVES, "w", encoding="utf-8") as f:
        for rec in all_curves:
            f.write(json.dumps(rec) + "\n")
    print(f"[RC2.1][MERGE] wrote {len(all_curves)} raw curves to {RC21_RAW_CURVES}", flush=True)

    subprocess.run([
        sys.executable, str(FIX_SCRIPT),
        "--input", str(RC21_RAW_CURVES),
        "--output", str(RC21_FIXED_CURVES),
        "--audit-tsv", str(RC21_NONE_TSV),
    ], check=True)
    print(f"[RC2.1] charge fix complete -> {RC21_FIXED_CURVES}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pypka-only", action="store_true", help="run only the PypKa phase (must use pb_pypka310 python)")
    ap.add_argument("--pypka-one", action="store_true", help="standalone single PypKa task child")
    ap.add_argument("--key", default=None)
    ap.add_argument("--pdb", default=None)
    ap.add_argument("--eps", type=float, default=None)
    ap.add_argument("--ncpus", type=int, default=4)
    ap.add_argument("--outjson", default=None)
    ap.add_argument("--relax-only", action="store_true")
    ap.add_argument("--pypka-workers", type=int, default=4)
    ap.add_argument("--pypka-ncpus", type=int, default=4)
    args = ap.parse_args()
    if args.pypka_one:
        _pypka_one(args.key, args.pdb, args.eps, args.ncpus, args.outjson)
        return 0

    df = pd.read_csv(COHORT_TSV, sep="\t")
    unique_sites = sorted({(str(r["pdb"]), _parse_pos(str(r["substitution"]))) for _, r in df.iterrows()})
    print(f"[RC2.1] unique (pdb,pos) sites: {len(unique_sites)}", flush=True)

    if args.pypka_only:
        run_pypka_phase(unique_sites, workers=args.pypka_workers, ncpus=args.pypka_ncpus)
        return 0

    run_relax_phase(unique_sites)
    if args.relax_only:
        return 0

    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = str(PB_LIB) + (":" + env["LD_LIBRARY_PATH"] if env.get("LD_LIBRARY_PATH") else "")
    cmd = [
        str(PB_PYTHON), str(Path(__file__).resolve()),
        "--pypka-only",
        "--pypka-workers", str(args.pypka_workers),
        "--pypka-ncpus", str(args.pypka_ncpus),
    ]
    print("[RC2.1] launching PypKa phase under pb_pypka310 venv", flush=True)
    subprocess.run(cmd, check=True, env=env)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
