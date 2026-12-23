#!/usr/bin/env python3
"""
Build the locked 45-mutation (220-point) Golden Cohort table, backfill WT RSA via FreeSASA 2.2.1
(Tien et al. 2013 maxASA), verify existing 39 mutant PDBs, and emit FoldX BuildModel list for the 6 CTRL mutants.
"""
import argparse
from pathlib import Path
import pandas as pd
import freesasa

TIEN_MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}

COHORT_SPECS = [
    # (stratum, uniprot, pdb, chain, method, mutations)
    ("SNase-T1", "P00644", "1A2T", "A", "GdnHCl", [
        "V66K","A58E","V104E","A90E","G20E","I72E","I92E","L38E","T62E","V39E",
        "V74E","V99E","Y91E","A109E","A132E","F34E","L103E","L125E","L25E",
        "N100E","T41E","L37E","N118E"
    ]),
    ("SNase-T2", "P00644", "1A2T", "A", "GdnHCl", ["V66E","V66D","I92K","I92D","L25K"]),
    ("T4L-T1",   "P00720", "107L", "A", "Thermal", [
        "R96H","I3E","L133D","N116D","N144D","S38D","T115E","M102K","N144E","Q123E","S90H"
    ]),
    ("CTRL",     "P00644", "1A2T", "A", "Thermal", ["H124L"]),
    ("CTRL",     "P00644", "1A2T", "A", "GdnHCl",  ["D77A","E75A","V66M"]),
    ("CTRL",     "P00720", "107L", "A", "Thermal", ["E108V","K43A"]),
]


def compute_wt_rsa(pdb_path: str, chain: str = "A") -> dict:
    structure = freesasa.Structure(pdb_path)
    result = freesasa.calc(structure)
    res_areas = result.residueAreas()[chain]
    rsa_map = {}
    for resnum_str, area_obj in res_areas.items():
        resname = area_obj.residueType
        max_asa = TIEN_MAX_ASA.get(resname, 200.0)
        try:
            rnum = int(resnum_str.strip())
            rsa_map[rnum] = min(1.0, area_obj.total / max_asa)
        except ValueError:
            pass
    return rsa_map


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cv", required=True)
    ap.add_argument("--wt-1a2t", required=True)
    ap.add_argument("--wt-107l", required=True)
    ap.add_argument("--mut-pdb-dir", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    cv = pd.read_csv(args.cv, sep="\t")
    if "base" in cv.columns:
        cv = cv[cv["base"] == "thermompnn"].copy()

    rsa_maps = {
        "1A2T": compute_wt_rsa(args.wt_1a2t, "A"),
        "107L": compute_wt_rsa(args.wt_107l, "A"),
    }

    rows = []
    missing_pdbs = []
    for stratum, up, pdb, chain, method, muts in COHORT_SPECS:
        for mut in muts:
            wt_aa, pos, mt_aa = mut[0], int(mut[1:-1]), mut[-1]
            sub = cv[(cv["uniprot"] == up) & (cv["substitution"] == mut)]
            if "method" in cv.columns:
                sub = sub[sub["method"].str.contains(method, case=False, na=False)]
            pdb_file = Path(args.mut_pdb_dir) / f"{pdb}_{chain}_{pos}_{wt_aa}{mt_aa}.pdb"
            exists = pdb_file.exists()
            if not exists:
                missing_pdbs.append((stratum, up, pdb, chain, mut, f"{wt_aa}{chain}{pos}{mt_aa};"))
            wt_rsa = rsa_maps[pdb].get(pos, float("nan"))
            burial_class = "buried" if wt_rsa < 0.20 else "exposed"
            for _, r in sub.iterrows():
                rows.append({
                    "stratum": stratum,
                    "uniprot": up,
                    "pdb": pdb,
                    "chain": chain,
                    "substitution": mut,
                    "pos": pos,
                    "method": method,
                    "ph": r["ph"],
                    "y_exp": r["y"],
                    "tmp_pred": r["base_pred"],
                    "wt_rsa": round(wt_rsa, 4),
                    "burial_class": burial_class,
                    "mut_pdb": str(pdb_file),
                    "pdb_ready": exists,
                })

    cohort_df = pd.DataFrame(rows)
    cohort_df.to_csv(outdir / "exp2_golden_cohort_points.tsv", sep="\t", index=False)
    miss_df = pd.DataFrame(missing_pdbs, columns=["stratum", "uniprot", "pdb", "chain", "substitution", "foldx_mut_str"])
    miss_df.to_csv(outdir / "exp2_missing_pdbs_for_foldx.tsv", sep="\t", index=False)
    print(f"Cohort built: {cohort_df['substitution'].nunique()} unique mutations, {len(cohort_df)} points.")
    print(f"Missing PDBs to build via FoldX: {len(miss_df)} (expected 6 CTRL mutants).")


if __name__ == "__main__":
    main()
