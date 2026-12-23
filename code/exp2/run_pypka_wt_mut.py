#!/usr/bin/env python3
"""
Scheme A: Continuum Poisson-Boltzmann titration via PypKa 2.10.0
- Serial outer loop + PypKa internal ncpus=6 (NEVER nest multiprocessing!)
- Caches WT titration curve once per (pdb, eps_in)
- Checkpoints every completed mutant to JSONL for safe resume
"""
import argparse, json, os, subprocess, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from pypka import Titration

R_KCAL = 0.00198720425864083
THURLKILL_PKA0 = {
    "ASP": (3.67, "a"), "GLU": (4.25, "a"), "CYS": (8.55, "a"),
    "TYR": (9.84, "a"), "CTR": (3.67, "a"),
    "HIS": (6.54, "c"), "NTR": (8.00, "c"), "LYS": (10.40, "c"), "ARG": (12.00, "c"),
}


def _install_modern_pdb2pqr_shim():
    """PypKa 2.10 calls legacy python2.7 pdb2pqr; use installed pdb2pqr30 instead."""
    import pypka.clean.cleaning as cleaning
    p2p = Path(sys.executable).parent / "pdb2pqr30"

    def modern_mend(pdb_to_clean, pdb_cleaned, ff, ffout, logfile="LOG_pdb2pqr", hopt=True, debug=False):
        from pdbmender.utils import correct_insertion_codes
        pdb_fixed = str(pdb_to_clean).replace(".pdb", "_fixed.pdb")
        renumbered_res = correct_insertion_codes(str(pdb_to_clean), pdb_fixed)

        ff_arg = "CHARMM" if str(ff).upper().startswith("CHARMM") else str(ff).upper()
        # --with-ph=5.0 ensures His is doubly protonated (HSP with both HD1 & HE2) for PypKa integrity check
        cmd = [
            str(p2p), f"--ff={ff_arg}", f"--ffout={ff_arg}",
            "--titration-state-method=propka", "--with-ph=5.0", "--drop-water", "--keep-chain",
            *([] if hopt else ["--nodebump", "--noopt"]),
            pdb_fixed, str(pdb_cleaned),
        ]
        with open(logfile, "w") as lf:
            r = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
        if r.returncode != 0:
            raise RuntimeError(f"pdb2pqr30 failed rc={r.returncode}")

        out = []
        for ln in Path(pdb_cleaned).read_text().splitlines():
            if ln.startswith("ATOM"):
                # PDB2PQR's CHARMM output uses 4-char protonated residue names
                # on sidechain atoms (e.g. GLUP at columns 17-20 shifted left).
                # Normalise them back to the canonical 3-char residue and drop
                # the extra proton that PypKa will rebuild from its own templates.
                if len(ln) >= 21 and ln[16:20] == "GLUP":
                    if ln[12:16].strip() == "HE2":
                        continue
                    ln = ln[:16] + " GLU" + ln[20:]
                elif len(ln) >= 21 and ln[16:20] == "ASPP":
                    if ln[12:16].strip() == "HD2":
                        continue
                    ln = ln[:16] + " ASP" + ln[20:]
                an = ln[12:16].strip()
                ren = {"HT1": "H1", "HT2": "H2", "HT3": "H3"}.get(an)
                if ren:
                    ln = ln[:12] + f"{ren:>4}" + ln[16:]
                resn = ln[17:20]
                if ff_arg == "CHARMM" and resn in ("HSD", "HSE"):
                    ln = ln[:17] + "HSP" + ln[20:]
                ln = ln.replace("NTER", " NTR").replace("CTER", " CTR")
            out.append(ln)
        Path(pdb_cleaned).write_text("\n".join(out) + "\n")
        return renumbered_res

    cleaning.mend_pdb = modern_mend


def compute_pypka_charge_curve(pdb_path: str, eps_in: float, temp_k: float = 298.15, ncpus: int = 6):
    params = {
        "structure": str(pdb_path),
        "epsin": float(eps_in),
        "ionicstr": 0.15,
        "pbc_dimensions": 0,
        "ncpus": int(ncpus),
        "pH": "1.0,12.0",
        "pHstep": 0.25,
        "temp": float(temp_k),
        "clean_pdb": True,
        "ffID": "CHARMM36m",
        "ffinput": "CHARMM",
    }
    _install_modern_pdb2pqr_shim()
    tit = Titration(params)
    ph_grid = np.round(np.arange(1.0, 12.0 + 1e-6, 0.25), 2)
    q_folded = np.zeros_like(ph_grid, dtype=float)
    q_unfolded = np.zeros_like(ph_grid, dtype=float)
    site_pkas = {}

    for site in tit:
        resname = site.res_name.upper()
        stype = site.type  # 'c' or 'a'
        chain_id = getattr(site, "chain", None) or getattr(site.molecule, "chain", "A")
        site_id = f"{chain_id}_{site.res_number}_{resname}"
        site_pkas[site_id] = float(site.pK) if site.pK is not None else None

        # Folded site charge across pH grid
        for idx, ph_val in enumerate(ph_grid):
            theta = site.getAverageProt(float(ph_val))
            if theta is None or not np.isfinite(float(theta)):
                raise ValueError(
                    f"Missing/non-finite titration value for {site_id} at pH {ph_val}; "
                    "refusing silent 0.0 coercion"
                )
            theta = float(theta)
            if stype == "c":
                q_folded[idx] += theta
            else:
                q_folded[idx] -= (1.0 - theta)

        # Unfolded model charge (Henderson-Hasselbalch)
        if resname in THURLKILL_PKA0:
            pka0, utype = THURLKILL_PKA0[resname]
            theta_u = 1.0 / (1.0 + 10.0 ** (ph_grid - pka0))
            if utype == "c":
                q_unfolded += theta_u
            else:
                q_unfolded -= (1.0 - theta_u)

    return {
        "ph_grid": ph_grid.tolist(),
        "q_folded": q_folded.tolist(),
        "q_unfolded": q_unfolded.tolist(),
        "site_pkas": site_pkas,
    }


def wyman_tanford_ddg(mut_curve: dict, wt_curve: dict, ph_target: float, ph_ref: float, temp_k: float = 298.15) -> float:
    ph = np.array(mut_curve["ph_grid"])
    dq_mut = np.array(mut_curve["q_folded"]) - np.array(mut_curve["q_unfolded"])
    dq_wt = np.array(wt_curve["q_folded"]) - np.array(wt_curve["q_unfolded"])
    ddq = dq_mut - dq_wt  # Delta(Q_N - Q_U)

    # Fine trapezoidal integration between ph_ref and ph_target
    grid = np.linspace(ph_ref, ph_target, 201)
    ddq_interp = np.interp(grid, ph, ddq)
    integral = (np.trapezoid if hasattr(np, "trapezoid") else np.trapz)(ddq_interp, grid)
    # In destabilizing-positive convention:
    # d(Delta G_unfold)/d(pH) = -2.303 RT (Q_N - Q_U), so d(Delta G_fold)/d(pH) = +2.303 RT (Q_N - Q_U)
    # Destabilizing-positive DeltaDeltaG_mut(pH) - DeltaDeltaG_mut(pH_ref) = +2.303 RT * integral(ddq d(pH))
    return float(2.303 * R_KCAL * temp_k * integral)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--wt-1a2t", required=True)
    ap.add_argument("--wt-107l", required=True)
    ap.add_argument("--eps-list", nargs="+", type=float, default=[4.0, 10.0])
    ap.add_argument("--ncpus", type=int, default=6)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ckpt_path = outdir / "pypka_curves.jsonl"

    done = {}
    if ckpt_path.exists():
        with open(ckpt_path) as f:
            for line in f:
                rec = json.loads(line)
                done[(rec["key"], rec["eps_in"])] = rec

    df = pd.read_csv(args.cohort, sep="\t")
    wt_pdbs = {"1A2T": args.wt_1a2t, "107L": args.wt_107l}

    for eps in args.eps_list:
        # 1. Run WT once per PDB
        for pdb_id, wt_path in wt_pdbs.items():
            key = f"WT_{pdb_id}"
            if (key, eps) not in done:
                t0 = time.time()
                curve = compute_pypka_charge_curve(wt_path, eps_in=eps, ncpus=args.ncpus)
                rec = {"key": key, "eps_in": eps, "elapsed_s": round(time.time() - t0, 1), **curve}
                with open(ckpt_path, "a") as f:
                    f.write(json.dumps(rec) + "\n")
                done[(key, eps)] = rec

        # 2. Run 45 mutants serially (each uses ncpus=6 internally)
        for (pdb_id, mut), g in df.groupby(["pdb", "substitution"]):
            key = f"{pdb_id}_{mut}"
            if (key, eps) in done:
                continue
            mut_pdb = g["mut_pdb"].iloc[0]
            if not os.path.exists(mut_pdb):
                print(f"[SKIP] Missing PDB: {mut_pdb}")
                continue
            t0 = time.time()
            try:
                curve = compute_pypka_charge_curve(mut_pdb, eps_in=eps, ncpus=args.ncpus)
                rec = {"key": key, "eps_in": eps, "elapsed_s": round(time.time() - t0, 1), "status": "ok", **curve}
            except Exception as e:
                rec = {"key": key, "eps_in": eps, "status": f"error: {e}"}
            with open(ckpt_path, "a") as f:
                f.write(json.dumps(rec) + "\n")
            done[(key, eps)] = rec
            print(f"[PypKa eps={eps}] {key}: {rec['status']} ({rec.get('elapsed_s', 0)}s)")


if __name__ == "__main__":
    main()
