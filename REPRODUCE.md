# Reproducing the analysis

This repository contains the harmonized tables and the core analysis code. Raw
third-party database exports, model weights, FoldX binaries and FoldX-derived
mutant structures are not included; they must be obtained under their own
licenses. The released derived tables let you run the calibration and endpoint
analyses without re-downloading the databases.

## 1. Environment

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

External command-line tools used by optional stages:

- FoldX 5.1 (academic license) — `FOLDX=/path/to/foldx`
- MMseqs2 — `MMSEQS_BIN=/path/to/mmseqs`
- PROPKA3 3.5.1 and FreeSASA 2.2.1 — on `PATH`
- PyMOL 3.0 — only for structure inspection

Python scripts use repository-relative paths. Machine-specific locations are
passed through environment variables; no user path is hard-coded.

## 2. Rebuild the harmonized dataset from public sources

1. FireProtDB 2.0 pH records:

   ```bash
   python code/10_day2_fetch.py
   ```

   This writes `data/raw/fireprotdb/fireprotdb_ph_all.json.gz` and
   `data/processed/fireprotdb_ph_all.tsv`.

2. ThermoMutDB 2023 legacy export: download `thermomutdb.json` from
   <https://thermomutdb.chm.udel.edu/> and place it at
   `data/raw/thermomutdb/thermomutdb.json`.

3. Build the unified mutation table and dataset v1:

   ```bash
   python code/11_day2_build_table.py
   python code/12_day2_gate.py
   ```

   Output: `data/processed/dataset_v1.tsv` (6,592 rows).

4. Normalize residue numbering:

   ```bash
   python code/29_normalize_positions.py
   ```

## 3. Structures and physics features

Download the SIFTS mapping to `data/sifts/pdb_chain_uniprot.tsv.gz`, or set
`SIFTS=/path/to/pdb_chain_uniprot.tsv.gz`.

```bash
python code/30_build_structures.py
python code/31_physics_features.py
```

`30_build_structures.py` selects one wild-type structure per protein, maps
mutation positions to PDB numbering and verifies wild-type residue identity.
`31_physics_features.py` writes `results/physics_features.tsv`.

## 4. Base-model scores

Place the model weights under `third_party/weights/`:

- `esm2_t33_650M_UR50D.pt`
- `esm_if1_gvp4_t16_142M_UR50.pt`

ThermoMPNN requires its released code and weights. Then run:

```bash
python code/32a_score_esm2.py
python code/32b_score_esm_if1.py
python code/32c_score_thermompnn.py
```

The released `results/base_scores_*.tsv` files are the outputs of these steps;
they are included so the downstream calibration can be rerun without the
weights.

## 5. Calibration, pairs and endpoints

```bash
python code/33_calibrate.py
python code/35b_build_cross_ph_final.py
python code/34_endpoints.py
```

- `33_calibrate.py` → `results/cv_predictions.tsv`,
  `results/calibration_summary.json`
- `35b_build_cross_ph_final.py` → `data/processed/cross_ph_pairs_v1.tsv`
- `34_endpoints.py` → `results/endpoints.json`

## 6. Within-mutation and leave-one-protein-out analyses

```bash
python code/51_within_mutation.py
python code/53_within_table.py
python code/66_k_downsample.py
python code/79_lopo_within.py
python code/68_lopo_snase.py
```

## 7. FoldX 5.1 baseline

Set `FOLDX` to the FoldX executable and `WORK` to a writable run directory.

```bash
python code/70_foldx_arm.py
python code/71_foldx_compare.py
python code/81_foldx_lopo.py
python code/82_foldx_matched.py
python code/84_probe_foldx_delta.py
python code/85_probe_difference_target.py
```

`70_foldx_arm.py` runs BuildModel at each measured pH and at pH 7.0 on
RepairPDB-repaired wild-type structures. The released
`results/foldx_raw_physical.tsv` is the parsed output.

## 8. Mutant-state pKa ablation

```bash
python code/91a_build_mutant_structures.py
python code/91_mutant_propka.py
python code/92_eval_mutant_pka_ablation.py
python code/95_make_tableS13.py
```

`91a` builds FoldX mutant models; `91` computes mutant PROPKA3 pKa and RSA;
`92` repeats the calibration for the three model variants; `95` writes the
summary table.

## 9. GeoDDG-3D evaluation

`93a_geoddg_prepare_inputs.py`, `93b_geoddg_predict.py` and
`93c_geoddg_eval.py` expect the released GeoDDG-3D model code and weights.
`93d_geoddg_leakage.py` requires MMseqs2 (`MMSEQS_BIN`).

```bash
python code/93a_geoddg_prepare_inputs.py
python code/93b_geoddg_predict.py
python code/93c_geoddg_eval.py
python code/93d_geoddg_leakage.py
```

The canonical evaluation uses the full 1,497-evaluation prediction export and
the FoldX input list, giving 1,000 matched records, 772 extreme-pH records and
492 cross-pH pairs.

## 10. Summary tables and QC

```bash
python code/90_revision_checks.py
python code/97_build_v14_data.py
python code/97b_write_v14_ledger.py
python code/98_combine_foldx_manifest.py
```

`97_build_v14_data.py` consolidates the released result files into
`results/v14_DATA.json`; `97b_write_v14_ledger.py` writes the human-readable
`NUMBERS_LEDGER.md`.

## 11. Experiment 1 — simulated two-stage screening enrichment

`code/exp1/run_exp1_enrichment.py` builds the paired extreme-pH / neutral-pH
tables (Paired-469, Cross-pH-306, Strict-272), evaluates top-10% and top-20%
enrichment for the four strategies and sweeps the top-K Pareto curve. It reads
only files released in this repository:

```bash
python code/exp1/run_exp1_enrichment.py \
  --cv results/cv_predictions.tsv \
  --fx results/foldx_raw_physical.tsv \
  --outdir results/exp1
```

Outputs: `exp1_metrics_summary.tsv` (180 rows), `exp1_pareto_curve.tsv` (50
rows) and `exp1_directional_check.tsv`. The released values were generated with
pandas 2.3.3 / numpy 1.26.3 (the manuscript's analysis environment); top-k tie
order can shift under pandas 3.x. `code/exp2/make_figS7.py` regenerates Figure
S7 from `results/exp1/exp1_metrics_summary.tsv`.

## 12. Experiment 2 — continuum Poisson–Boltzmann physical ladder

The locked golden cohort (45 mutations / 220 points; 175 non-reference points:
141 buried, 22 exposed, 12 control) and all released intermediate tables are in
`data/exp2/` (see `data/exp2/README.md`). The tier metrics can be recomputed
from the released tables:

```bash
python code/exp2/analyze_exp2.py --root . \
  --cohort data/exp2/exp2_golden_cohort_points.tsv \
  --features data/exp2/l1_l2_pka_features.tsv \
  --rigid-curves data/exp2/pypka_rigid_curves.jsonl \
  --relaxed-curves data/exp2/pypka_relaxed_curves_rc21.jsonl \
  --foldx-extra data/exp2/exp2_foldx_v66m_extra.tsv \
  --outdir results/exp2
```

The output tables (`exp2_predictions_all_tiers.tsv`,
`exp2_five_tier_summary.tsv`, `exp2_tier_pairwise_wilcoxon.tsv`,
`exp2_winwin_decision.json`, `exp2_foldx_coverage.tsv`) reproduce the released
files. `code/exp2/make_figS8.py` regenerates Figure S8.

The upstream computation scripts are also included:

- `build_exp2_cohort.py` — build the cohort table and WT RSA
- `prepare_l1_l2_features.py`, `batch_kaml.py`, `parse_kaml_mutant.py` — L1
  PROPKA3 and L2 KaML-CBtree single-site pKa features
- `run_pypka_wt_mut.py`, `fix_pypka_charge_curves.py` — rigid-backbone PypKa
  curves (L4a/L4b) and None-site resolution
- `run_l5_relax_pb.py`, `run_l5_wt_matched_shell_rc21.py` — PyRosetta
  FastRelax and matched 10 Å WT-shell PypKa (L5a/L5b)

These scripts expect the original analysis-workspace layout (reference
structures PDB 1A2T chain A and 107L chain A, FoldX-built mutant structures,
PypKa 2.10.0, PyRosetta 2026.6, KaML-CBtree); the structures, FoldX binaries
and model pickles are not redistributed and their paths must be supplied
locally. `analyze_exp2.py` reproduces the released metrics from the tables
above without those dependencies.

## Optional environment for Experiments 1–2

The released Experiment 1 and Experiment 2 tables were produced with pandas
2.3.3 / numpy 1.26.3 (plus PROPKA3 3.5.1, FreeSASA 2.2.1 and matplotlib 3.9.2).
The continuum-PB scripts additionally require PypKa 2.10.0 (with delphi4py
1.3.0 and pdb2pqr 3.8.0), DSSP 4.x (`mkdssp`) and PyRosetta 2026.6; the
KaML-CBtree model pickles are not redistributed.

## Minimal rerun from released derived tables

If you only want to reproduce the calibration and endpoint numbers, the
released `results/` directory already contains `base_scores_*.tsv`,
`physics_features.tsv`, `structure_map.tsv`, `position_map.tsv` and
`cv_predictions.tsv`. In that case:

```bash
python code/33_calibrate.py
python code/35b_build_cross_ph_final.py
python code/34_endpoints.py
python code/51_within_mutation.py
python code/53_within_table.py
python code/90_revision_checks.py
python code/97_build_v14_data.py
```

The numerical outputs should match `results/v14_DATA.json` and the values
reported in the manuscript.
