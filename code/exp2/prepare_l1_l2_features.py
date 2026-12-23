#!/usr/bin/env python3
"""Prepare L1 (PROPKA3) and L2 (KaML-CBtree) single-site pKa features for the
45-mutation / 220-point Golden Cohort (Experiment 2).

Inputs are existing v20.30 result tables for the WT and FoldX-mutant
structures, plus newly generated KaML-CBtree predictions for the 39 mutant
structures that carry an ionizable mutant residue.  The 6 CTRL mutations all
mutate to a non-ionizable residue, so no mutant-residue pKa is required.

Also prepares element-complete, chain-isolated PDB copies and mmCIF files for
the KaML-CBtree mutant runs (DSSP 4.x reads the mmCIF copy).
"""
import argparse
import shutil
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]  # analysis root (parent of the repository checkout)
RES = ROOT / "results"
HERE = Path(__file__).resolve().parent

AA1_TO_3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
    "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
    "Y": "TYR", "V": "VAL",
}
IONIZABLE_1 = set("DEHKCY")
IONIZABLE_3 = {"ASP", "GLU", "HIS", "LYS", "CYS", "TYR", "ARG"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", default=str(HERE.parent / "02_cohort" / "exp2_golden_cohort_points.tsv"))
    ap.add_argument("--outdir", default=str(HERE))
    args = ap.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    co = pd.read_csv(args.cohort, sep="\t")
    muts = co[["stratum", "uniprot", "pdb", "chain", "pos", "substitution", "method"]].drop_duplicates().copy()
    muts["wt"] = muts["substitution"].str[0]
    muts["mt"] = muts["substitution"].str[-1]
    muts = muts.sort_values(["pdb", "pos", "substitution"]).reset_index(drop=True)

    # ---- WT folded pKa tables ------------------------------------------------
    ph = pd.read_csv(RES / "physics_features.tsv", sep="\t")
    phk = pd.read_csv(RES / "physics_features_kaml.tsv", sep="\t")
    wt_prop = {
        (str(r.pdb), int(r.pdb_resnum)): (str(r.resname), r.pka_3d)
        for r in ph.itertuples()
    }
    wt_kaml = {
        (str(r.pdb), int(r.pdb_resnum)): (str(r.resname), r.pka_3d)
        for r in phk.itertuples()
    }

    # ---- Mutant folded PROPKA3 pKa -----------------------------------------
    mp = pd.read_csv(RES / "mutant_propka_features.tsv", sep="\t")
    mp_ok = mp[mp["status"] == "ok"].copy()
    mut_prop = {}
    for r in mp_ok.itertuples():
        key = (str(r.pdb), int(r.pdb_resnum), str(r.substitution))
        try:
            mut_prop[key] = (float(r.pka_mt), float(r.rsa_mt), str(r.mutant_pdb))
        except (TypeError, ValueError):
            pass

    # ---- Mutant folded KaML-CBtree pKa (if generated) ----------------------
    km_path = outdir / "kaml_mutant_pka.tsv"
    mut_kaml = {}
    if km_path.exists():
        km = pd.read_csv(km_path, sep="\t")
        for r in km.itertuples():
            if str(getattr(r, "status", "ok")) == "ok":
                try:
                    mut_kaml[(str(r.pdb), int(r.pos), str(r.substitution))] = float(r.pka)
                except (TypeError, ValueError):
                    pass

    rows = []
    missing_l1 = []
    missing_l2 = []
    for r in muts.itertuples():
        pdb, pos, sub = r.pdb, int(r.pos), r.substitution
        wt, mt = r.wt, r.mt

        # WT folded pKa
        wp_res, wp_val = wt_prop.get((pdb, pos), ("", float("nan")))
        wk_res, wk_val = wt_kaml.get((pdb, pos), ("", float("nan")))
        pka_wt_prop = float(wp_val) if pd.notna(wp_val) else None
        pka_wt_kaml = float(wk_val) if pd.notna(wk_val) else None

        # KaML-CBtree does not parameterize Arg.  Its fixed Arg pKa (12.0)
        # is identical to the unfolded-model Thurlkill pKa, so it contributes
        # zero to the folded-minus-unfolded charge difference.
        if wt == "R" and pka_wt_kaml is None:
            pka_wt_kaml = 12.0

        # Mutant folded pKa
        pka_mt_prop = None
        pka_mt_kaml = None
        if mt in IONIZABLE_1:
            hit = mut_prop.get((pdb, pos, sub))
            if hit is not None:
                pka_mt_prop = hit[0]
            else:
                missing_l1.append(sub)
            pka_mt_kaml = mut_kaml.get((pdb, pos, sub))
            if pka_mt_kaml is None:
                missing_l2.append(sub)

        rows.append({
            "stratum": r.stratum,
            "uniprot": r.uniprot,
            "pdb": pdb,
            "chain": r.chain,
            "pos": pos,
            "substitution": sub,
            "method": r.method,
            "wt": wt,
            "mt": mt,
            "wt_resname_propka": wp_res,
            "pka_wt_propka": pka_wt_prop,
            "pka_mt_propka": pka_mt_prop,
            "wt_resname_kaml": wk_res,
            "pka_wt_kaml": pka_wt_kaml,
            "pka_mt_kaml": pka_mt_kaml,
        })

    out = pd.DataFrame(rows)
    out.to_csv(outdir / "l1_l2_pka_features.tsv", sep="\t", index=False)
    print(f"Wrote {outdir / 'l1_l2_pka_features.tsv'}: {len(out)} mutations")
    print(f"Missing L1 mutant pKa: {len(missing_l1)} {missing_l1[:8]}")
    print(f"Missing L2 mutant pKa: {len(missing_l2)} {missing_l2[:8]}")

    # ---- Prepare clean PDB + mmCIF copies for the 39 KaML mutant runs ------
    km_root = outdir / "kaml_mutant"
    struct_dir = km_root / "structures"
    cif_dir = km_root / "cifs"
    struct_dir.mkdir(parents=True, exist_ok=True)
    cif_dir.mkdir(parents=True, exist_ok=True)

    from Bio.PDB import PDBParser, MMCIFIO
    n_prep = 0
    for r in muts.itertuples():
        if r.mt not in IONIZABLE_1:
            continue
        mid = f"{r.pdb}_{r.chain}_{int(r.pos)}_{r.wt}{r.mt}"
        src = ROOT / "work" / "mutpka" / "clean" / f"{mid}.pdb"
        if not src.exists():
            raise FileNotFoundError(src)
        dst_pdb = struct_dir / f"{mid}.pdb"
        if not dst_pdb.exists():
            shutil.copy2(src, dst_pdb)
        dst_cif = cif_dir / f"{mid}.cif"
        if not dst_cif.exists():
            st = PDBParser(QUIET=True).get_structure(mid, str(dst_pdb))
            io = MMCIFIO()
            io.set_structure(st)
            io.save(str(dst_cif))
        n_prep += 1
    print(f"Prepared {n_prep} KaML mutant PDB/CIF pairs in {km_root}")

    # ---- Shared KaML tools directory with local DSSP wrapper ----------------
    tools = km_root / "tools"
    tools.mkdir(exist_ok=True)
    rida = tools / "rida"
    if not rida.exists():
        rida.symlink_to(ROOT / "third_party" / "KaML-CBTrees" / "tools" / "rida")
    wrapper = tools / "mkdssp_wrapper.sh"
    wrapper.write_text(
        "#!/bin/sh\n"
        "base=$(basename \"$1\" .pdb)\n"
        "cif=\"" + str(cif_dir) + "/${base}.cif\"\n"
        "if [ -f \"$cif\" ]; then\n"
        "  exec mkdssp --output-format dssp \"$cif\"\n"
        "else\n"
        "  echo \"missing $cif\" >&2\n"
        "  exit 1\n"
        "fi\n"
    )
    wrapper.chmod(0o755)
    print(f"Prepared KaML wrapper {wrapper}")


if __name__ == "__main__":
    main()
