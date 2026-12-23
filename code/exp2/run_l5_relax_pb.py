#!/usr/bin/env python3
"""
Step A4: L5_RelaxPB (Conformational Relaxation + Continuum PB Positive Control)
Phase 1: PyRosetta 2026.6 local 10A FastRelax (talaris2014, neutral pH, 2 repeats, keep lowest-energy PDB)
         for 2 WT + 45 mutant PDBs using spawn pool (workers=3, RAM ~4-6 GB).
Phase 2: Feed relaxed PDBs into patched PypKa (eps=4, 10; His enabled) -> pypka_relaxed_curves.jsonl.
"""
import argparse, json, multiprocessing as mp, time
from pathlib import Path
import pandas as pd


def _relax_one(task):
    pdb_in, pos, pdb_out, n_repeats, seed = task
    import pyrosetta
    from pyrosetta.rosetta.core.kinematics import MoveMap
    from pyrosetta.rosetta.core.pack.task import TaskFactory
    from pyrosetta.rosetta.core.pack.task.operation import (
        RestrictToRepacking, IncludeCurrent, OperateOnResidueSubset, PreventRepackingRLT
    )
    from pyrosetta.rosetta.core.select.residue_selector import (
        ResidueIndexSelector, NeighborhoodResidueSelector, NotResidueSelector
    )
    from pyrosetta.rosetta.protocols.relax import FastRelax

    pyrosetta.init(f"-corrections::restore_talaris_behavior true -run:constant_seed -run:jran {seed} -mute all")
    sfxn = pyrosetta.create_score_function("talaris2014")
    base_pose = pyrosetta.pose_from_pdb(pdb_in)

    mm = MoveMap()
    tf = TaskFactory()
    tf.push_back(RestrictToRepacking())
    tf.push_back(IncludeCurrent())

    if pos is not None:
        pose_idx = base_pose.pdb_info().pdb2pose("A", int(pos))
        center = ResidueIndexSelector(str(pose_idx))
        shell = NeighborhoodResidueSelector(center, 10.0, True)
        outside = NotResidueSelector(shell)
        tf.push_back(OperateOnResidueSubset(PreventRepackingRLT(), outside))
        mm.set_bb(False)
        mm.set_chi(False)
        sel_vec = shell.apply(base_pose)
        for i in range(1, base_pose.total_residue() + 1):
            if sel_vec[i]:
                mm.set_bb(i, True)
                mm.set_chi(i, True)
    else:
        # WT structure: gentle full-structure torsion relax
        mm.set_bb(True)
        mm.set_chi(True)

    best_score, best_pose = float("inf"), None
    t0 = time.time()
    for _ in range(n_repeats):
        p = base_pose.clone()
        relax = FastRelax(sfxn, 2)
        relax.set_movemap(mm)
        relax.set_task_factory(tf)
        relax.apply(p)
        sc = float(sfxn(p))
        if sc < best_score:
            best_score, best_pose = sc, p

    Path(pdb_out).parent.mkdir(parents=True, exist_ok=True)
    best_pose.dump_pdb(pdb_out)
    return {"status": "ok", "pdb_out": pdb_out, "best_score": round(best_score, 3), "elapsed_s": round(time.time() - t0, 1)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort-muts", required=True)
    ap.add_argument("--wt-1a2t", required=True)
    ap.add_argument("--wt-107l", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    muts = pd.read_csv(args.cohort_muts, sep="\t")

    tasks = []
    if not Path(outdir / "WT_1A2T_relax.pdb").exists():
        tasks.append((args.wt_1a2t, None, str(outdir / "WT_1A2T_relax.pdb"), 2, 2001))
    if not Path(outdir / "WT_107L_relax.pdb").exists():
        tasks.append((args.wt_107l, None, str(outdir / "WT_107L_relax.pdb"), 2, 2002))
    for idx, r in muts.iterrows():
        out_p = str(outdir / f"{r['pdb']}_{r['substitution']}_relax.pdb")
        if not Path(out_p).exists():
            tasks.append((str(r["mut_pdb"]), int(r["pos"]), out_p, 2, 2100 + idx))

    ctx = mp.get_context("spawn")
    log_path = outdir / "relax_summary.jsonl"
    print(f"[Relax] queued {len(tasks)} tasks across {args.workers} workers", flush=True)
    with ctx.Pool(processes=args.workers) as pool:
        for res in pool.imap_unordered(_relax_one, tasks):
            with open(log_path, "a") as f:
                f.write(json.dumps(res) + "\n")
            print(f"[Relax] {Path(res['pdb_out']).name}: score={res['best_score']} ({res['elapsed_s']}s)", flush=True)


if __name__ == "__main__":
    main()
