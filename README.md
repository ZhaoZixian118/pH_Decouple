# Decoupling absolute ranking and pH sensitivity: electrostatic and benchmark requirements for protein stability prediction

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25158683.svg)](https://doi.org/10.5281/zenodo.25158683)

**pH-Decouple** is the public code and derived-data release for a pH-resolved
protein-stability benchmark. It contains the harmonized measurement table, the
core analysis scripts, the key result files, and the three main figures needed
to follow the argument.

The central observation is simple: the accuracy with which a model ranks
mutations at a fixed pH and the accuracy with which it follows the *change* in
stability across pH are different targets. They can decouple even when both are
measured on the same mutations.

<p align="center">
  <img src="figures/fig1_benchmark.png" width="88%" alt="Benchmark construction and protonation-linked stability">
</p>

*Figure 1 | From public stability records to a pH-resolved benchmark. The
benchmark separates absolute ranking at extreme pH from the directional pH
response of the same mutation.*

## Why a pH-resolved benchmark

Most stability predictors are trained and evaluated near neutral pH, but
industrial enzymes and therapeutic proteins frequently operate at pH 2–3,
pH 4–5, or pH 9–10. At those conditions, buried carboxylic acids and histidines
change protonation state, and a mutation that is neutral at pH 7 can become
strongly stabilizing or destabilizing.

Public databases contain many pH-annotated measurements, but they are not a
benchmark: the same mutation is rarely measured at more than two pH values,
records use different numbering conventions, and cross-database duplicates are
common. This release harmonizes 15,324 single-substitution records into 6,592
deduplicated mutation–condition entries, with 741 same-mutation cross-pH pairs
and 786 extreme-pH ionizable records.

## What the benchmark shows

Four modeling strategies are compared on the same mutations: static wild-type
calibration, mutant-state pKa rebuilding, the native FoldX 5.1 force field, and
the end-to-end pH-conditioned GeoDDG-3D network.

Static calibration does not improve extreme-pH ranking for any of the three
base models (ThermoMPNN, ESM-IF1, ESM-2): the pooled change in Pearson *r* is
−0.052, −0.072, and +0.005, and every 95% confidence interval includes zero.
Static and mutant-state calibration variants inflate extreme-pH RMSE by 1.9–5.3%.

FoldX 5.1 and GeoDDG-3D occupy different regions of the ranking–sensitivity
plane. FoldX preserves the direction of the pH response across proteins
(Spearman ρ = 0.194) while compressing its amplitude 2.5–4.6-fold. GeoDDG-3D
reaches the highest absolute ranking (r = 0.807) but has a cross-pH slope
correlation of only ρ = 0.068 and compresses amplitudes 11–43-fold.

<p align="center">
  <img src="figures/fig5_ranking_sensitivity.png" width="88%" alt="Ranking versus pH sensitivity for four modeling strategies">
</p>

*Figure 5 | Absolute ranking and directional pH sensitivity are distinct
targets. The upper-right target region remains unoccupied across all four
strategies.*

## An energy-scale explanation

The median within-mutation pH shift is 0.60 kcal mol⁻¹, while the cross-mutation
prediction RMSE is 2.25 kcal mol⁻¹. The pH signal is therefore only 26.7% of the
baseline error amplitude; in squared-energy terms it is 7.1% (about a 14-fold
scale gap). A correction that introduces cross-protein error larger than the pH
shift will lower global ranking even if it captures some pH direction.

<p align="center">
  <img src="figures/fig8_mechanism.png" width="88%" alt="Electrostatic coupling and energy-scale mismatch">
</p>

*Figure 8 | Electrostatic coupling, the energy-scale gap, and the RMSE penalty
of static calibration.*

This gives a practical design rule: condition-aware models must first resolve
mutant-state and unfolded-state ionization, and pH-resolved benchmarks must
measure the same mutation at three or more pH values. Pairing multi-point
titrations with protonation-coupled electrostatics moves the field from
neutral-pH pattern recognition toward predictive solution thermodynamics.

## What is released

| Path | Contents |
|---|---|
| `code/` | Core data-harmonization, calibration, FoldX/GeoDDG evaluation, within-mutation and leave-one-protein-out scripts |
| `data/processed/` | 15,324 harmonized single-substitution records (the 6,592-row benchmark is obtained after structure mapping and aggregation) and the 741-pair cross-pH table |
| `results/` | Key JSON/TSV outputs behind the figures and tables |
| `figures/` | Main Figures 1, 5 and 8 as PDF and PNG |
| `REPRODUCE.md` | Stage-by-stage reconstruction from public sources |
| `DATA_LICENSES.md` | Upstream data, model and software terms |
| `FILE_MANIFEST.tsv` | SHA-256, byte size and path for every released file |

The repository does **not** contain raw third-party database dumps, FoldX
binaries or license files, the 981 FoldX-derived mutant PDB structures, or
third-party model weights. `REPRODUCE.md` explains how to obtain or rebuild
those resources under their own licenses.

## Quick start

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# Inspect the harmonized table
python - <<'PY'
import pandas as pd
df = pd.read_csv("data/processed/dataset_v1.tsv", sep="\t")
print(df.shape)
print(df[["uniprot", "substitution", "ph", "ddg_unified", "method"]].head())
PY
```

The analysis scripts read `data/processed/` and `results/`. They use
repository-relative paths; machine-specific locations are supplied through
environment variables (`FOLDX`, `WORK`, `MMSEQS_BIN`, and optional model weight
directories described in `REPRODUCE.md`).

## Reproducing the main numbers

The shortest route is to start from the released derived tables:

```bash
python code/33_calibrate.py
python code/35b_build_cross_ph_final.py
python code/34_endpoints.py
python code/51_within_mutation.py
python code/53_within_table.py
python code/71_foldx_compare.py
python code/81_foldx_lopo.py
python code/82_foldx_matched.py
python code/90_revision_checks.py
python code/97_build_v14_data.py
```

Scripts that score ESM-2, ESM-IF1, ThermoMPNN or GeoDDG-3D require their
respective model weights and, for GeoDDG-3D, the released model code. Scripts
that run FoldX require a licensed FoldX 5.1 binary. See `REPRODUCE.md` for the
full dependency order and required environment variables.

## Data and code availability

The harmonized tables and derived result files in this repository are released
for research use. Upstream FireProtDB and ThermoMutDB records remain subject to
their own terms; see `DATA_LICENSES.md`. Code is released under the MIT License.

## Citation

The associated manuscript is under review. This release is archived on Zenodo:

- **Version DOI (v1.0.0):** [10.5281/zenodo.25158684](https://doi.org/10.5281/zenodo.25158684)
- **Concept DOI (latest version):** [10.5281/zenodo.25158683](https://doi.org/10.5281/zenodo.25158683)
- **GitHub release:** [v1.0.0](https://github.com/ZhaoZixian118/pH_Decouple/releases/tag/v1.0.0)

Please cite the version DOI for reproducibility and the concept DOI for the
latest archived version.

## Contributors

This release accompanies a manuscript by its sole author. The repository is
maintained by the same author. No other contributors are listed.

## License

MIT License. See `LICENSE`.
