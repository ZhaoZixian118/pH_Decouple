#!/usr/bin/env python3
"""Parallel KaML-CBtree batch predictor for the Experiment 2 mutant PDBs.

Loads each KaML-CBtree CatBoost model once per worker and processes a chunk of
structures.  Mirrors third_party/KaML-CBTrees/KaML-CBtree.py exactly:
acid model predicts ASP/GLU/CYS/TYR, base model predicts HIS/LYS.

Each worker runs in its own scratch directory (KaML/RIDA write temporary files
in the current directory) with symlinks to the shared patched tools directory
and model directory.  Output CSV is written to --outdir as <mid>_pka.csv.
"""
import argparse
import io
import os
import shutil
import sys
import time
from multiprocessing import get_context
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
KAML_SRC = ROOT / "third_party" / "KaML-CBTrees"

NUM_COLS = [
    'com_min_d0_polar', 'com_min_d1_polar', 'com_min_d0_nonpolar', 'com_min_d1_nonpolar',
    'com_min_d0_bb_NH', 'com_min_d1_bb_NH', 'com_min_d0_neg_O', 'com_min_d1_neg_O',
    'com_min_d0_pos_N', 'com_min_d1_pos_N', 'com_min_d0_hbond_o', 'com_min_d1_hbond_o',
    'com_min_d0_hbond_n', 'com_min_d1_hbond_n', 'com_min_d0_hbond_h', 'com_min_d1_hbond_h',
    'com_min_d0_C_SG', 'com_min_d1_C_SG', 'com_n_hv_6', 'com_n_hv_9', 'com_n_hv_12', 'com_n_hv_15',
    'com_npolar_5', 'com_npolar_10', 'com_npolar_15',
    'com_polar_5', 'com_polar_10', 'com_polar_15',
    'DA1', 'DA2', 'DD1', 'DD2', 'flexibility', 'n_sc_C', 'model_pka', 'buried_ratio', 'metal'
]
CAT_COLS = ['rss', 'rp2ss', 'rp4ss', 'rm2ss', 'rm4ss', 'charge', 'group_code']


def read_pdb(file):
    """Exact copy of KaML-CBtree.py read_pdb()."""
    titr_res = ['ASP', 'GLU', 'CYS', 'HIS', 'TYR', 'LYS']
    pdbfile = open(file, 'r')
    found_chain = False
    orig_resnm = []
    orig_resid = []
    orig_chain = []
    for line in pdbfile:
        x = line.split()
        if not x:
            continue
        if x[0] == 'ATOM':
            if len(x[4]) > 4:
                next_resid = x[4][:-4]
                chain = x[4][0]
            else:
                next_resid = x[5]
                chain = x[4]
        if x[0] == 'ATOM' and (len(orig_resid) == 0 or next_resid != orig_resid[-1]):
            orig_resnm.append(x[3])
            orig_resid.append(next_resid)
            orig_chain.append(chain)
    i = 0
    while i < len(orig_resid) - 1:
        if orig_resid[i] == orig_resid[i + 1]:
            orig_resid.pop(i)
            orig_resnm.pop(i)
        else:
            i += 1
    is_res = [resnm in titr_res for resnm in orig_resnm]
    residues = [file]
    for i in range(len(is_res)):
        if is_res[i]:
            residues.append([orig_chain[i], orig_resnm[i], orig_resid[i]])
    return residues


def run_worker(args):
    worker_id, pdbs, outdir = args
    wd = HERE / "worker_dirs" / f"w{worker_id}"
    if wd.exists():
        shutil.rmtree(wd)
    wd.mkdir(parents=True)
    (wd / "tools").symlink_to(HERE / "tools")
    (wd / "models").symlink_to(KAML_SRC / "models")
    sys.path.insert(0, str(KAML_SRC))
    os.chdir(str(wd))

    import pandas as pd
    import features
    from pycaret.regression import load_model

    model_a = load_model(str(KAML_SRC / "models" / "catboost_acid_finalized"))
    model_b = load_model(str(KAML_SRC / "models" / "catboost_base_finalized"))
    outdir = Path(outdir)
    logs = []
    for pdb in pdbs:
        pdb = str(pdb)
        mid = Path(pdb).stem
        out_csv = outdir / f"{mid}_pka.csv"
        if out_csv.exists():
            logs.append(f"{mid}\tcached")
            continue
        t0 = time.time()
        try:
            residues = read_pdb(pdb)
            feats = features.generate(residues)
            df1 = pd.read_csv(io.StringIO(feats))
            df1 = df1[NUM_COLS + CAT_COLS]
            pred_a = model_a.predict(df1)
            pred_b = model_b.predict(df1)
            lines = ["Residue, pKa"]
            for k in range(len(residues) - 1):
                resn = residues[k + 1][1]
                resid = residues[k + 1][2]
                val = pred_b[k] if resn in ("HIS", "LYS") else pred_a[k]
                lines.append(f"{resn}-{resid},{round(float(val), 3)}")
            out_csv.write_text("\n".join(lines) + "\n")
            logs.append(f"{mid}\tok\t{time.time() - t0:.1f}s")
        except Exception as exc:  # noqa: BLE001
            logs.append(f"{mid}\terror\t{type(exc).__name__}: {exc}")
        print(logs[-1], flush=True)
    return logs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb-dir", default=str(HERE / "structures"))
    ap.add_argument("--outdir", default=str(HERE / "out"))
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--batch-size", type=int, default=0,
                    help="if >0, distribute structures in chunks of this size")
    args = ap.parse_args()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    (HERE / "tools").mkdir(exist_ok=True)
    pdbs = sorted(Path(args.pdb_dir).resolve().glob("*.pdb"))
    pdbs = [p.resolve() for p in pdbs if not (outdir / f"{p.stem}_pka.csv").exists()]
    print(f"Queued {len(pdbs)} structures across {args.workers} workers", flush=True)
    if not pdbs:
        return 0
    n = args.workers
    # interleave so each worker gets a balanced mix
    chunks = [pdbs[i::n] for i in range(n)]
    tasks = [(i, [str(p) for p in chunks[i]], str(outdir)) for i in range(n) if chunks[i]]
    ctx = get_context("spawn")
    with ctx.Pool(processes=len(tasks)) as pool:
        for logs in pool.imap_unordered(run_worker, tasks):
            print(f"Worker finished {len(logs)} records", flush=True)
    print("Batch KaML complete", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
