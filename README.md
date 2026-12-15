# Complementary deep learning and force fields enable two-stage pH-dependent protein stability prediction

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25158683.svg)](https://doi.org/10.5281/zenodo.25158683)

**pH-Decouple** is the public code and derived-data release for a pH-resolved
protein-stability benchmark. It contains the harmonized measurement table, the
core analysis scripts, the key result files, and the three main figures needed
to follow the argument.

The central observation is simple: the accuracy with which a model ranks
mutations at a fixed pH and the accuracy with which it follows the *change* in
stability across pH are different targets. They can decouple even when both are
measured on the same mutations. A ~14-fold squared-scale separation between
cross-pH stability shifts (0.60 kcal mol⁻¹) and baseline cross-mutation error
(2.25 kcal mol⁻¹) explains why a two-stage workflow—uncalibrated Stage-1
ranking plus native FoldX 5.1 Stage-2 directional filtering—avoids single-site
pKa refitting and linear-fusion variance.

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

Uncalibrated 3D deep learning leads fixed-pH ranking: GeoDDG-3D reaches
Pearson *r* = 0.807 overall (0.623 on the <30% sequence-identity subset), and
uncalibrated ThermoMPNN reaches *r* = 0.658. Native FoldX 5.1 complements this
ranking by uniquely recovering cross-protein pH directionality
(Spearman ρ = 0.194; ρ = 0.338 without SNase) while compressing its amplitude
2.5–4.6-fold. Scalar-pH GeoDDG-3D flattens the cross-pH response
(ρ = 0.068; 11–43-fold amplitude compression). Keeping Stage-1 predictors
uncalibrated therefore avoids post-hoc static and mutant-state single-site pKa
tuning, which increases extreme-pH RMSE by 1.9–5.3%; the mutant-state pKa and
pKa+RSA ablations lower ThermoMPNN extreme-pH Δr to −0.059 (protein-cluster
95% CIs −0.080 to −0.004 and −0.080 to −0.002, excluding zero). Multi-point
(k ≥ 3) titrations exhibit threefold higher within-mutation correlation than
two-point series (ThermoMPNN 0.322 versus 0.107), setting a practical
measurement standard for coupled-electrostatic models.

These conclusions apply to retrospective reversible monomeric folding; no
prospective wet-lab titrations were performed. GeoDDG-3D shares ≥30% sequence
identity with S8754 for 86.2% of structures (17 exact matches), FoldX 5.1
compresses amplitudes 2.5–4.6-fold, and the k ≥ 3 stratification is
observational.

<p align="center">
  <img src="figures/fig5_ranking_sensitivity.png" width="88%" alt="Complementary ranking and pH-slope regimes for four modeling strategies">
</p>

*Figure 5 | Complementary ranking and pH-slope regimes. No single model spans
the upper-right target quadrant (r > 0.666, ρ > 0.25); native FoldX 5.1 retains
directional sign with compressed amplitude while GeoDDG-3D is nearly flat
across pH.*

## An energy-scale explanation

The median within-mutation pH shift is 0.60 kcal mol⁻¹, while the cross-mutation
prediction RMSE is 2.25 kcal mol⁻¹. The pH signal is therefore only 26.7% of the
baseline error amplitude; in squared-energy terms it is 7.1% (about a 14-fold
scale gap). This scale separation explains why two-stage screening avoids
single-site post-hoc pKa refitting and linear score fusion while preserving
Stage-1 ranking.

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

This repository accompanies the manuscript *Complementary deep learning and
force fields enable two-stage pH-dependent protein stability prediction*. The
v1.0.0 snapshot is archived on Zenodo:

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
