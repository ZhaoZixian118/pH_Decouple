# Processed data

## `dataset_v1.tsv` — 15,324 harmonized single-substitution records

One row per single-substitution measurement retained after sign, temperature and numbering harmonization. The structure-mapped, deduplicated benchmark used for modeling contains 6,592 mutation–condition rows after aggregation. Key columns:

| Column | Meaning |
|---|---|
| `source` | `fireprotdb_2.0` or `thermomutdb` |
| `uniprot` | UniProt accession |
| `position` | canonical UniProt position |
| `wt`, `mt`, `substitution` | wild-type and mutant residue |
| `ph` | measured pH |
| `temperature_K` | temperature in kelvin |
| `method` | harmonized denaturation method (Thermal, GdnHCl, Urea) |
| `ddg_unified` | destabilizing-positive ΔΔG (kcal mol⁻¹) |
| `pdb` | mapped PDB entry, when available |
| `publication` | PubMed identifier of the primary record |

Rows are single substitutions with a measured pH and ΔΔG. The table contains
derived, harmonized values, not a copy of the raw upstream databases.

## `cross_ph_pairs_v1.tsv` — 741 cross-pH pairs

Ordered pairs of measurements for the same UniProt–substitution–method group
with `1.5 <= ΔpH <= 4.0`, used for the cross-pH slope analysis.

## `exp2/` — Experiment 2 golden-cohort tables

Derived tables for the 45-mutation / 220-point golden cohort used in the
continuum Poisson–Boltzmann analysis (Experiment 2). See `exp2/README.md` for
the file-by-file description.

## Licensing

See `../DATA_LICENSES.md`. Upstream FireProtDB and ThermoMutDB terms continue to
apply to the underlying measurements.
