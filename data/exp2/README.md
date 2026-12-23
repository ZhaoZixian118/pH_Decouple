# Experiment 2 — golden-cohort derived tables

Derived tables for the 45-mutation / 220-point golden cohort (SNase PDB 1A2T
chain A and T4 lysozyme PDB 107L chain A) used in the continuum
Poisson–Boltzmann physical ladder. The cohort has 175 non-reference points
(141 buried, 22 exposed, 12 control). No structure files or model files are
included; `mut_pdb` and path columns give the original analysis-workspace
locations for reference only.

| File | Contents |
|---|---|
| `exp2_golden_cohort_points.tsv` | 220 rows / 45 mutations / 175 non-reference points; columns include stratum, position, pH, experimental ΔΔG (`y_exp`), baseline prediction, WT RSA and burial class |
| `exp2_golden_cohort_mutations_unique.tsv` | 45 unique mutations with the mutant PDB filename (`mut_pdb`) |
| `exp2_foldx_coverage.tsv` | FoldX measured/interpolated coverage per cohort point |
| `exp2_foldx_v66m_extra.tsv` | Extra FoldX 5.1 rows for the V66M control at pH 8.8 and 9.6 |
| `l1_l2_pka_features.tsv` | Wild-type and mutant folded pKa for PROPKA3 (L1) and KaML-CBtree (L2) |
| `kaml_mutant_pka.tsv` | 39 ionizable-mutant KaML-CBtree pKa predictions |
| `pypka_rigid_curves.jsonl` | 94 rigid-backbone PypKa records (47 ε_in = 4 + 47 ε_in = 10) |
| `pypka_relaxed_curves_rc21.jsonl` | 166 final L5 records: 90 mutant relaxed curves + 76 WT-shell (38 unique sites × 2 ε) matched 10 Å shell curves |
| `pypka_relaxed_curves_rc21_raw.jsonl` | Raw pre-None-fix merged 166 records |
| `pypka_relaxed_wt_shell_rc21_raw.jsonl` | Raw 76 WT-shell records (same format) |
| `pypka_none_site_resolution.tsv` | 650 rigid None-site resolution audit rows |
| `pypka_relaxed_none_site_resolution.tsv` | 1,116 relaxed (166-record) None-site resolution audit rows |
| `l5_relax_summary.jsonl` | 47 original FastRelax records (max 211.239 REU) |
| `l5_wt_shell_relax_summary_rc21.jsonl` | 38 matched-shell WT FastRelax records |
| `exp2_l5_energy_symmetry.tsv` | 45 mutations: E_mut, E_wt_shell, abs diff (max 21.67 REU, all < 80 REU) |

## Exclusions

FoldX binaries/license, the 45 FoldX-derived mutant PDBs, the two wild-type
PDBs, the 85 relaxed PDBs (47 original + 38 WT shell), the KaML-CBtree model
pickles/weights, the analysis environment and raw third-party databases are
not included in this repository.

## Licensing

See `../DATA_LICENSES.md`.
