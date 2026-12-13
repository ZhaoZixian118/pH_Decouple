# Released result files

The files in this directory are the derived outputs behind the figures and
tables. They contain no raw database dumps and no model weights.

| File | Contents |
|---|---|
| `v14_DATA.json` | Consolidated result object: endpoints, FoldX matched/LOPO, GeoDDG evaluation, mutant-state ablation, noise and robustness checks |
| `endpoints.json` | Primary extreme-pH, neutral and cross-pH endpoints with bootstrap intervals |
| `foldx_matched.json` | FoldX versus calibrated ThermoMPNN on the matched subset |
| `foldx_lopo.json` | FoldX leave-one-protein-out summaries |
| `foldx_compare.json` | FoldX native pH-7 versus measured-pH comparison |
| `foldx_raw_physical.tsv` | Parsed FoldX ΔΔG rows at measured pH and pH 7 |
| `geoddg_eval_foldx.json` | GeoDDG-3D matched evaluation (772 extreme-pH records, 492 pairs) |
| `geoddg_leakage_foldx.json` | S8754 homology/leakage analysis |
| `within_mutation.json` | Within-mutation correlations, with and without SNase |
| `within_table.json` | Within-mutation table by pH coverage |
| `k_downsample.json` | Two-point versus three-point downsampling contrast |
| `noise_floor.json` | Replicate noise and median cross-pH shift |
| `revision_checks.json` | Neutral controls, empirical oracle, fine pH-bin checks |
| `mutant_pka_ablation.json` | Three mutant-state pKa model variants |
| `tableS13.tsv` | Mutant-state ablation summary table |
| `probe_difference_target.json` | Paired-difference model outputs |
| `probe_foldx_delta.json` | FoldX pH-difference fusion sweep |
| `geoddg_predictions.tsv` | GeoDDG-3D predictions (1,497 mutation–pH evaluations) |
| `tableS13.json` | Machine-readable Table S13 |
| `mutant_structure_manifest_foldx.json` | Summary of the FoldX mutant-model manifest |
| `overlap_recheck.json` | Cross-database overlap and shared-citation statistics |
| `base_scores_*.tsv` | Base-model scores used by the calibration |
| `physics_features.tsv` | PROPKA3 pKa and FreeSASA RSA per residue |
| `structure_map.tsv` | Mutation-to-structure mapping |
| `position_map.tsv` | Source-to-UniProt position mapping |
| `cv_predictions.tsv` | Out-of-fold predictions for all base models and calibrators |
| `mutant_propka_features.tsv` | Mutant-state pKa and RSA features |
| `mutant_structure_manifest_foldx.tsv` | Manifest of FoldX mutant models (structures not included) |

`v14_DATA.json` is the single consolidated file used to check the manuscript
numbers. The individual files are retained for transparency.
