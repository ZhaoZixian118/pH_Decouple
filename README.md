# Complementary deep learning and force fields enable two-stage pH-dependent protein stability prediction

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25158683.svg)](https://doi.org/10.5281/zenodo.25158683)

Archived releases: v1.1.0 at [10.5281/zenodo.25581551](https://doi.org/10.5281/zenodo.25581551); v1.0.0 at [10.5281/zenodo.25158684](https://doi.org/10.5281/zenodo.25158684).

**pH-Decouple** is the public code and derived-data release for a pH-resolved
protein-stability benchmark. It contains the harmonized measurement table, the
core analysis scripts, the key result files, and the main figures needed to
follow the argument.

The central observation is simple: the accuracy with which a model ranks
mutations at a fixed pH and the accuracy with which it follows the *change* in
stability across pH are different targets. They can decouple even when both are
measured on the same mutations. A ~14-fold variance gap between cross-pH
stability shifts (0.60 kcal mol⁻¹) and baseline cross-mutation error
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
ranking by recovering cross-protein pH directionality
(Spearman ρ = 0.194; ρ = 0.338 without SNase) while compressing its amplitude
2.5–4.6-fold. Scalar-pH GeoDDG-3D flattens the cross-pH response
(ρ = 0.068; 11–43-fold compression). Keeping Stage-1 predictors uncalibrated
therefore avoids post-hoc static and mutant-state single-site pKa tuning:
static calibration increases extreme-pH RMSE by 1.9–5.3% across model families,
and the mutant-state pKa and pKa+RSA ablations lower ThermoMPNN extreme-pH Δr to
−0.059 (protein-cluster 95% CIs −0.080 to −0.004 and −0.080 to −0.002,
excluding zero). Multi-point (k ≥ 3) titrations show threefold higher
within-mutation correlation than two-point series (ThermoMPNN 0.322 versus
0.107), setting a practical measurement standard for coupled-electrostatic
models.

Matched protein–assay controls show that uncalibrated Stage-1 ranking is stable
across pH bins (40 matched protein–method groups: Δr = +0.078, 95%
protein-cluster CI −0.127 to +0.186, permutation *P* = 0.084), while unmatched
pH-bin differences reflect changing protein–assay composition rather than a
Stage-1 bias.

<p align="center">
  <img src="figures/fig2_matched_controls.png" width="88%" alt="Matched protein–assay controls across pH bins">
</p>

*Figure 2 | Matched protein–assay controls remove pH-bin composition bias and
support uncalibrated Stage-1 ranking.*

<p align="center">
  <img src="figures/fig5_ranking_sensitivity.png" width="88%" alt="Complementary ranking and pH-slope regimes for four modeling strategies">
</p>

*Figure 5 | Complementary ranking and pH-slope regimes. No single model spans
the upper-right target quadrant (r > 0.666, ρ > 0.25); native FoldX 5.1 retains
directional sign with compressed amplitude while GeoDDG-3D is nearly flat
across pH.*

## Two-stage screening and continuum electrostatics

Simulated two-stage screening (Supplementary Fig. S7) quantifies the practical
gain from decoupling Stage-1 ranking and Stage-2 directional filtering. On
Cross-pH-306 (n = 306, 22 proteins), top-10% relative-shift selection with the
two-stage filter raises the hit rate over ThermoMPNN alone from 0.5161 to
0.6452 (+12.91 percentage points; +8.33 pp on the No-SNase subset, n = 117,
0.5000 → 0.5833) without pKa refitting. Single-stage FoldX ΔpH reaches
HR@10 = 0.2128 on Paired-469 (n = 469, 41 proteins), and the two-stage filter
lies on the Pareto frontier of hit rate versus mean extreme-pH stability.

<p align="center">
  <img src="figures/figS7_two_stage_enrichment.png" width="88%" alt="Experiment 1 two-stage screening enrichment and Pareto trade-off">
</p>

*Figure S7 | Experiment 1: two-stage screening enrichment, Pareto trade-off and
HR@10 contrast.*

On a 45-mutation golden cohort (220 points; 175 non-reference points: 141
buried, 22 exposed, 12 control), an eight-tier continuum Poisson–Boltzmann
ladder (Supplementary Fig. S8) shows that fixed-coordinate PypKa recovers
buried-site electrostatics at ε_in = 10 (L4b: Spearman ρ = 0.779,
*C* = 1.798, MAE = 0.882 kcal mol⁻¹), whereas native FoldX 5.1 shows
19.9-fold inverse-slope damping on the same sites (L3_FoldX: ρ = 0.174,
β₁ = 0.050, *C* = 19.942, MAE = 1.515 kcal mol⁻¹); matched 10 Å local-shell
neutral-pH FastRelax before PypKa gives ρ = 0.783, *C* = 1.698, MAE = 0.896
(L5b, ε_in = 10), with no significant difference from rigid coordinates
(unclustered Wilcoxon *q*_BH = 0.825 RMSE, 0.961 MAE). The unfolded-state null
(L0) sets baseline rank (ρ = 0.810) but fails to rank exposed sites
(ρ = −0.031), and the L2 KaML tier is a PKAD-3 in-distribution reference
(ρ = 0.849). Rigid PB therefore captures buried-site electrostatics without
FastRelax overhead on this cohort.

<p align="center">
  <img src="figures/figS8_continuum_pb_ladder.png" width="88%" alt="Experiment 2 continuum Poisson–Boltzmann physical ladder">
</p>

*Figure S8 | Experiment 2: eight-tier continuum Poisson–Boltzmann physical
ladder on the 45-mutation golden cohort.*

These conclusions apply to retrospective reversible monomeric folding; no
prospective wet-lab titrations were performed. GeoDDG-3D shares ≥30% sequence
identity with S8754 for 86.2% of structures (17 exact matches), FoldX 5.1
compresses amplitudes 2.5–4.6-fold, and the k ≥ 3 stratification is
observational.

## An energy-scale explanation

The median within-mutation pH shift is 0.60 kcal mol⁻¹, while the cross-mutation
prediction RMSE is 2.25 kcal mol⁻¹. The pH signal is therefore 26.7% of the
baseline error amplitude; in squared-energy terms it is 7.1% (about a 14-fold
variance gap). This variance gap explains why two-stage screening avoids
single-site post-hoc pKa refitting and linear score fusion while preserving
Stage-1 ranking.

<p align="center">
  <img src="figures/fig8_mechanism.png" width="88%" alt="Electrostatic coupling and the 14-fold variance gap">
</p>

*Figure 8 | A 14-fold variance gap and buried-charge coupling explain decoupled
ranking and guide electrostatic modeling.*

This gives a practical design rule: condition-aware models must first resolve
mutant-state and unfolded-state ionization, and pH-resolved benchmarks must
measure the same mutation at three or more pH values. Pairing multi-point
titrations with protonation-coupled electrostatics moves the field from
neutral-pH pattern recognition toward predictive solution thermodynamics.

## What is released

| Path | Contents |
|---|---|
| `code/` | Core data-harmonization, calibration, FoldX/GeoDDG evaluation, within-mutation and leave-one-protein-out scripts; `code/exp1/` two-stage screening enrichment; `code/exp2/` continuum Poisson–Boltzmann physical ladder |
| `data/processed/` | 15,324 harmonized single-substitution records (the 6,592-row benchmark is obtained after structure mapping and aggregation) and the 741-pair cross-pH table |
| `data/exp2/` | Experiment 2 golden-cohort tables, pKa features, PypKa/FastRelax curves, coverage and symmetry tables |
| `results/` | Key JSON/TSV outputs behind the figures and tables, including `results/exp1/` and `results/exp2/` |
| `figures/` | Main Figures 1, 2, 5 and 8 and Supplementary Figures S7–S8 as PDF and PNG |
| `REPRODUCE.md` | Stage-by-stage reconstruction from public sources |
| `DATA_LICENSES.md` | Upstream data, model and software terms |
| `FILE_MANIFEST.tsv` | SHA-256, byte size and path for every released file |

The repository does **not** contain raw third-party database dumps, FoldX
binaries or license files, the 981 FoldX-derived mutant PDB structures, the
golden-cohort mutant/relaxed structures, third-party model weights, or the
KaML-CBtree model pickles. `REPRODUCE.md` explains how to obtain or rebuild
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

The analysis scripts read `data/processed/`, `data/exp2/` and `results/`. They
use repository-relative paths; machine-specific locations are supplied through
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

Experiment 1 and Experiment 2 outputs can be regenerated from the released
tables:

```bash
python code/exp1/run_exp1_enrichment.py --cv results/cv_predictions.tsv \
  --fx results/foldx_raw_physical.tsv --outdir results/exp1

python code/exp2/analyze_exp2.py --root . \
  --cohort data/exp2/exp2_golden_cohort_points.tsv \
  --features data/exp2/l1_l2_pka_features.tsv \
  --rigid-curves data/exp2/pypka_rigid_curves.jsonl \
  --relaxed-curves data/exp2/pypka_relaxed_curves_rc21.jsonl \
  --foldx-extra data/exp2/exp2_foldx_v66m_extra.tsv \
  --outdir results/exp2
```

Scripts that score ESM-2, ESM-IF1, ThermoMPNN or GeoDDG-3D require their
respective model weights and, for GeoDDG-3D, the released model code. Scripts
that run FoldX require a licensed FoldX 5.1 binary; Experiment 2 continuum-PB
and FastRelax scripts require PypKa 2.10.0, PyRosetta 2026.6 and KaML-CBtree.
See `REPRODUCE.md` for the full dependency order and required environment
variables.

## Data and code availability

The harmonized tables and derived result files in this repository are released
for research use. Upstream FireProtDB and ThermoMutDB records remain subject to
their own terms; see `DATA_LICENSES.md`. Code is released under the MIT License.

## Citation

This repository accompanies the manuscript *Complementary deep learning and
force fields enable two-stage pH-dependent protein stability prediction*. The
v1.1.0 snapshot is archived on Zenodo:

- **Version DOI (v1.1.0):** [10.5281/zenodo.25581551](https://doi.org/10.5281/zenodo.25581551)
- **Concept DOI (latest version):** [10.5281/zenodo.25158683](https://doi.org/10.5281/zenodo.25158683)
- **GitHub release:** [v1.1.0](https://github.com/ZhaoZixian118/pH_Decouple/releases/tag/v1.1.0)

The earlier v1.0.0 snapshot is archived at
[10.5281/zenodo.25158684](https://doi.org/10.5281/zenodo.25158684)
([release v1.0.0](https://github.com/ZhaoZixian118/pH_Decouple/releases/tag/v1.0.0)).

Please cite the version DOI for reproducibility and the concept DOI for the
latest archived version.

## Contributors

This release accompanies a manuscript by its sole author. The repository is
maintained by the same author. No other contributors are listed.

## License

MIT License. See `LICENSE`.
