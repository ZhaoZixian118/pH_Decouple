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

## Experiment 1 — two-stage screening enrichment (`exp1/`)

| File | Contents |
|---|---|
| `exp1/exp1_metrics_summary.tsv` | Top-10%/top-20% enrichment (HR, EF, bootstrap CIs, mean stability) for Paired-469, Cross-pH-306 and Strict-272 (All and No-SNase) |
| `exp1/exp1_pareto_curve.tsv` | Top-K sweep (K = 5–30%) on Cross-pH-306 for the four strategies |
| `exp1/exp1_directional_check.tsv` | FoldX ΔpH sign check on Cross-pH-306 |

Key values: Cross-pH-306 top-10% relative-shift hit rate C2 − A1 = +12.91 pp
(0.5161 → 0.6452); No-SNase (n = 117) +8.33 pp (0.5000 → 0.5833).

## Experiment 2 — continuum Poisson–Boltzmann ladder (`exp2/`)

| File | Contents |
|---|---|
| `exp2/exp2_predictions_all_tiers.tsv` | Point-level predictions for the 220 golden-cohort points across the eight tiers |
| `exp2/exp2_five_tier_summary.tsv` | Group × tier metrics (Spearman ρ, Pearson r, β₁, compression C, MAE, RMSE) with bootstrap CIs (88 rows) |
| `exp2/exp2_tier_pairwise_wilcoxon.tsv` | Pairwise Wilcoxon signed-rank tests on per-mutation RMSE/MAE with BH-FDR (280 rows) |
| `exp2/exp2_winwin_decision.json` | Win–Win decision rules (Case A triggers: L4b_PypKa_eps10, L5b_RelaxPB_eps10) |

Key values (Pooled_Buried, 31 mutations / 141 non-reference points): L4a
ρ = 0.814, C = 0.855; L4b ρ = 0.779, C = 1.798, MAE = 0.882; L5b ρ = 0.783,
C = 1.698, MAE = 0.896; L3_FoldX ρ = 0.174, β₁ = 0.050, C = 19.942,
MAE = 1.515; L0_UnfoldedNull ρ = 0.810; L1_PROPKA3 ρ = 0.729; L2_KaML ρ = 0.849.
