# Result tables

Every table is grouped by **which partition it was measured on**, because the partition decides
what a number means. Nothing in this directory mixes partitions, and nothing mixes the two
experimental protocols within a row.

| directory | partition | what the numbers mean |
|---|---|---|
| `frozen_test/` | the benchmark's own test partition | **reportable results.** 540 cells, evaluated once after the protocols were written (see `docs/CONTRIBUTIONS.md` §4 item 10 on earlier contact with this partition) |
| `development/` | validation or calibration | model selection, orientation and tuning. Never reportable as performance |
| `descriptive/` | the whole dataset | properties of the data and of the representation, not of any model |
| `external/` | independent datasets | four ADMET regression sets and published per-target baselines |
| `audit/` | the stored artefacts | verification evidence: completeness, identity of joins, size of the label leak |
| `extension/` | the independent panel and the screening pools | the extension study's aggregate tables: data audit, the five Stage 1 endpoints, the replicate-measurement arms, the graph read-outs, screening on both panels, uncertainty calibration, the native and probability arms, the per-model comparison and the estimand check |

A cell is one (family, target, protocol, seed). The frozen evaluation is 3 families × 30 targets
× 2 protocols × 3 seeds = 540 cells. Per-target values are averaged over the three seeds before
any across-target statistic is taken.

## Two protocols, never pooled

**official** is the benchmark's own train/test split and is primary. **scaffold** repartitions
the whole dataset by Murcko scaffold, so its test set holds official-train molecules and its
fitting set holds official-test molecules: it is internally leakage-free but is a **stress test,
not an independent confirmation**.

## Confidence intervals

Across-target intervals come from a cluster bootstrap over the 12 connected components the 30
targets form when they are linked by shared molecules (20 000 draws, seed 42, whole clusters
resampled, each draw size-weighted so the interval brackets the mean over targets). Naive
target-level intervals are reported alongside in the same CSVs; a comparison is called
significant only when both agree. With only 12 clusters the bootstrap is coarse, and two
scripts that resample independently can differ in the third decimal of an interval bound while
agreeing exactly on the point estimate — see `docs/KNOWN_DISCREPANCIES.md`.

---

## `frozen_test/`

| file | content |
|---|---|
| `table_frozen_ratios.csv` | cliff/non-cliff RMSE ratio, 22 predictor configurations × 2 protocols |
| `table_ratio_per_predictor.csv` | cliff RMSE, non-cliff RMSE and their ratio, per predictor and protocol |
| `table_ratio_predictor_spread.csv` | the span of each quantity across predictors, and how the ranking transfers between protocols |
| `table_ratio_paired_predictors.csv` | paired per-target ratio differences between selected predictor pairs |
| `table_affine_oracle_bound.csv` | per cell: error before and after the oracle affine recombination, by subset |
| `table_frozen_paired.csv` | paired cliff-RMSE differences, representations and fingerprint methods |
| `table_ndse_matched.csv` | the three sizing arms of the matched-size comparison, summary |
| `table_ndse_per_cell.csv` | the same, per cell |
| `ndse_sizing_sensitivity.csv` | the contrast under all seven sizing rules, with the leakage flag |
| `ndse_signal_comparison.csv` | 16 label-free signals + 1 oracle, Holm and Benjamini–Hochberg corrected |
| `ndse_predictor_robustness.csv` | the same contrast for each of 11 predictors |
| `ndse_quartile_monotonicity.csv` | per-cell quartile RMSE; pre-registered claim N1 |
| `table_frontier_statistics_{official,scaffold}.csv` | `C`, `V`, `λ*` per subset, and the oracle affine bound |
| `table_frontier_curve_{official,scaffold}.csv` | macro error against `λ`, cliff and non-cliff subsets |
| `table_frontier_no_free_lunch_{official,scaffold}.csv` | per target: no positive `λ` improves both subsets |

## `development/`

| file | content |
|---|---|
| `table_fingerprint_methods_validation.csv` | the development arm of the predictor sweep |
| `table_representations_validation.csv` | the development arm of the representation sweep |
| `table_interval_quality.csv`, `table_conformal_coverage.csv` | conformal intervals by scale, calibration partition |
| `table_signal_enrichment.csv` | does discarding by a signal concentrate cliff compounds? 21 signals |
| `table_practical_selection{,_per_target}.csv` | selective prediction and the risk–coverage curve |
| `table_difficulty_signals_v2.csv` | ranking quality of each difficulty signal |
| `table_dispersion_stratified_gap.csv` | the cliff gap stratified by dispersion quartile |
| `table_local_averaging.csv` | per target: error against deviation from the local mean |

## `descriptive/`

| file | content |
|---|---|
| `data_audit.csv` | the per-target data audit |
| `table_collision_taxonomy.csv`, `collision_taxonomy.csv` | the three-way decomposition of representation collisions |
| `table_representation_floors.csv`, `reference_floor.csv` | attainable RMSE floors, and their independent re-derivation at 1e-12 |
| `table_similarity_attribution.csv`, `cliff_selection_meta.csv` | which of the three channels flags each of the 28 628 cliff pairs |
| `cross_target_overlap.csv`, `target_clusters.csv` | shared molecules between targets; the 12 clusters |
| `dev_degree_null.csv` | the ratio predicted from the measured consensus-graph degree distribution |
| `selection_robustness_summary.csv` | the theory under ten noise-assumption sets |
| `external_noise_chembl.csv` | label noise measured from ChEMBL replicate pairs, 17 of 30 targets |
| `table_selection_null.csv` | the smooth null with no true cliffs, summarised |
| `cliff_selection_matched.csv` | the same null, per target, with its cliff-fraction match |
| `selection_inflation_theory.csv` | analytic and simulated inflation against label noise |
| `representation_floors_summary.csv` | the attainable floor per representation |

## `external/`

| file | content |
|---|---|
| `table_ndse_external_admet_v2.csv`, `..._summary.json` | the ADMET arm: matched, prospective and fixed sizing, quartile RMSE, monotonicity |
| `graphcliff_per_target.csv`, `acanet_per_target.csv` | published baselines, per target, from the authors' released results |
| `table_published_dominance.csv` | ACANet against its own fingerprint baseline |

## `audit/`

| file | content |
|---|---|
| `artifact_uniformity_summary.json` | 540/540 cells, one software environment, no reused artefact |
| `artifact_uniformity.csv` | the same verification per cell, all 540 rows |
| `join_integrity.csv`, `..._summary.json` | 180 cells × 7 identity checks on every molecule correspondence |
| `cliff_rule_reproduction.csv` | the published cliff rule rebuilt from structures, per target |
| `cliff_label_leakage.csv`, `..._summary.json` | the size of the train/test cliff-label leak, per cell |
| `nontest_cliff_fraction.csv` | leakage-free non-test cliff fractions, used for sizing |
