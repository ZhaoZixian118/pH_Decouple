# Code

The scripts are numbered by analysis stage. They read repository-relative paths;
external paths are supplied through environment variables.

## Data assembly and features

| Script | Purpose |
|---|---|
| `10_day2_fetch.py` | Fetch the complete FireProtDB pH record set |
| `fireprotdb_api.py` | FireProtDB/ThermoMutDB search and parsing helpers |
| `11_day2_build_table.py` | Build the unified FireProtDB + ThermoMutDB mutation table |
| `12_day2_gate.py` | Build dataset v1 and report dataset-quality counts |
| `29_normalize_positions.py` | Normalize mutation positions to UniProt coordinates |
| `30_build_structures.py` | Select wild-type structures and map mutation positions |
| `31_physics_features.py` | Compute PROPKA3 pKa and FreeSASA RSA |

## Base-model scores

| Script | Purpose |
|---|---|
| `32a_score_esm2.py` | ESM-2 masked-marginal scores |
| `32b_score_esm_if1.py` | ESM-IF1 scores |
| `32c_score_thermompnn.py` | ThermoMPNN scores |

## Calibration and endpoints

| Script | Purpose |
|---|---|
| `33_calibrate.py` | Protein-grouped Ridge/LightGBM calibration |
| `35b_build_cross_ph_final.py` | Build the 741-row cross-pH pair table |
| `34_endpoints.py` | Primary endpoints, bootstrap intervals and permutations |
| `36_noise_floor.py` | Replicate-noise floor |
| `21_recheck_overlap.py` | Cross-database overlap check |

## Within-mutation and LOPO analyses

| Script | Purpose |
|---|---|
| `51_within_mutation.py` | Within-mutation correlations |
| `53_within_table.py` | Within-mutation table and permutation null |
| `66_k_downsample.py` | Two-point versus three-point downsampling |
| `79_lopo_within.py` | Leave-one-protein-out within-mutation analysis |
| `68_lopo_snase.py` | Endpoint analysis without SNase |

## FoldX and mutant-state analyses

| Script | Purpose |
|---|---|
| `70_foldx_arm.py` | Run FoldX 5.1 at measured pH and pH 7 |
| `71_foldx_compare.py` | Compare FoldX with calibrated predictions |
| `80_rebuild_foldx_raw.py` | Rebuild the parsed FoldX table from run directories |
| `81_foldx_lopo.py` | FoldX leave-one-protein-out analysis |
| `82_foldx_matched.py` | FoldX matched-subset comparison |
| `84_probe_foldx_delta.py` | FoldX pH-difference fusion sweep |
| `85_probe_difference_target.py` | Paired-difference model |
| `91a_build_mutant_structures.py` | Build FoldX mutant models |
| `91_mutant_propka.py` | Mutant-state pKa and RSA |
| `92_eval_mutant_pka_ablation.py` | Three-variant mutant-state ablation |
| `95_make_tableS13.py` | Summary table for the ablation |

## GeoDDG-3D

| Script | Purpose |
|---|---|
| `93a_geoddg_prepare_inputs.py` | Prepare chain-isolated inputs |
| `93b_geoddg_predict.py` | Run GeoDDG-3D predictions |
| `93c_geoddg_eval.py` | Evaluate matched records and pairs |
| `93d_geoddg_leakage.py` | S8754 homology/leakage analysis |

## Consolidation

| Script | Purpose |
|---|---|
| `90_revision_checks.py` | Additional robustness checks |
| `97_build_v14_data.py` | Consolidate the result files into `v14_DATA.json` |
| `97b_write_v14_ledger.py` | Write the human-readable `NUMBERS_LEDGER.md` |
| `98_combine_foldx_manifest.py` | Combine FoldX structure manifests |

## Experiment 1 — two-stage screening enrichment (`exp1/`)

| Script | Purpose |
|---|---|
| `exp1/run_exp1_enrichment.py` | Simulated two-stage top-k screening enrichment, Pareto sweep and direction check |

Run from the repository root with `--cv results/cv_predictions.tsv --fx results/foldx_raw_physical.tsv`.

## Experiment 2 — continuum Poisson–Boltzmann physical ladder (`exp2/`)

| Script | Purpose |
|---|---|
| `exp2/build_exp2_cohort.py` | Build the 45-mutation / 220-point golden cohort and WT RSA |
| `exp2/prepare_l1_l2_features.py` | Assemble L1 PROPKA3 and L2 KaML-CBtree pKa features |
| `exp2/batch_kaml.py` | Parallel KaML-CBtree mutant pKa prediction |
| `exp2/parse_kaml_mutant.py` | Parse KaML-CBtree mutant pKa CSVs into `kaml_mutant_pka.tsv` |
| `exp2/run_pypka_wt_mut.py` | Rigid-backbone PypKa charge curves (L4a/L4b) |
| `exp2/fix_pypka_charge_curves.py` | Reconstruct PypKa curves whose site pKa falls outside pH 1–12 |
| `exp2/run_l5_relax_pb.py` | PyRosetta local 10 Å FastRelax followed by PypKa (L5) |
| `exp2/run_l5_wt_matched_shell_rc21.py` | Matched 10 Å WT-shell FastRelax and repaired PypKa (L5a/L5b) |
| `exp2/analyze_exp2.py` | Eight-tier metrics, bootstrap CIs, pairwise Wilcoxon/BH-FDR and decision rules |
| `exp2/make_figS7.py` | Supplementary Figure S7 (Experiment 1) |
| `exp2/make_figS8.py` | Supplementary Figure S8 (Experiment 2) |

`analyze_exp2.py`, `make_figS7.py` and `make_figS8.py` run from the released
tables (`data/exp2/`, `results/exp1/`, `results/exp2/`); see `../REPRODUCE.md`
§11–12 for the exact commands. The upstream computation scripts expect the
original analysis-workspace layout (reference structures, FoldX-built mutant
structures, PypKa, PyRosetta, KaML-CBtree), which is not redistributed.

## Environment variables

| Variable | Used by | Meaning |
|---|---|---|
| `FOLDX` | FoldX scripts | Path to the FoldX 5.1 executable |
| `WORK` | FoldX scripts | Writable FoldX run directory |
| `MMSEQS_BIN` | `93d_geoddg_leakage.py` | Path to the MMseqs2 executable |
| `SIFTS` | `30_build_structures.py` | Path to `pdb_chain_uniprot.tsv.gz` |
| `CLUSTER_FILE` | `33_calibrate.py` | Optional MMseqs2 cluster file |

See `../REPRODUCE.md` for the stage order and required inputs.
