# Which result came from which partition, and how complete it is

Updated 2026-12-13 after the frozen evaluation closed. Every claim in `FINDINGS.md` and
`FINAL_RESEARCH_REPORT.md` must carry its row from this table.

Partitions: **fit** (70% of official train), **validation** (15%), **calibration** (15%),
**test** (the official test partition). Development results report validation or
calibration. The frozen test evaluation reports test, through `src/activity_cliff/experiments/run_frozen.py` with
hyperparameters loaded from the development audit.

## Frozen test evaluation: complete

| family | official | scaffold | reportable on test |
|---|---|---|---|
| fingerprint, 11 methods | **90/90** | **90/90** | yes |
| difficulty, 6 interval scales | **90/90** | **90/90** | yes |
| baselines, 11 representation/model combinations | **90/90** | **90/90** | yes, new this pass |
| graph, GIN/GINE/MPNN | 8/180 | — | **no. Withdrawn, `docs/protocols/PROTOCOL.md` D1** |

540 reportable cells, 30 of 30 targets, 3 seeds, both protocols, no recorded failures.
Checked: identical benchmark hash per target, identical library versions, partition sizes
agreeing across families for every cell, one split per cell shared by all families, 22 rows
per fingerprint and baselines cell and 6 per difficulty cell, no empty or all-missing table.
The seven cells destroyed by the staging-directory error (`RESEARCH_HISTORY.md` H14) were
recomputed, and the `baselines` family finished both protocols.

### One provenance defect found and repaired

Eight `fingerprint` cells (CHEMBL234_Ki, CHEMBL244_Ki, CHEMBL2835_Ki, CHEMBL287_Ki, both
protocols, seed 42) were **pilot cells reused** by `src/activity_cliff/experiments/run_frozen.py`, which verifies the data
hash and split equality before reusing but does not verify library versions. They had been
computed under scikit-learn 1.10.0, while the other 172 used the pinned 1.9.0. All eight
were recomputed in the pinned environment; the originals are kept under
`quarantine_pilot_sklearn1100/`. Effect of the version change, measured
across those 8 cells and 22 methods: the cliff/non-cliff ratio moved by at most 0.0197 in
any single cell with a mean signed shift of -0.0002, against a seed-to-seed spread of
0.085. Immaterial to every aggregate, but the environment is now uniform and the reuse
check should compare versions. See `RESEARCH_HISTORY.md` H21.

## Result-by-result provenance

| result | partition | completeness | where |
|---|---|---|---|
| data audit, cliff-label reproduction, collision taxonomy, attainable floors | whole dataset, descriptive | 30/30 targets, 48 714 molecules | `audit/` |
| independent re-derivation of the floors from raw structures | whole dataset | 30/30, asserted at 1e-12 | `results/descriptive/reference_floor.csv` |
| cliff-pair similarity attribution (2.4% at T >= 0.9, Levenshtein 77.5%) | whole dataset | 28 628 pairs, 30/30 targets | `results/descriptive/cliff_selection_meta.csv` |
| representation sweep, development arm | validation | 30/30 targets, official, seed 42 | `results_baselines_dev/` |
| **representation sweep, test arm** | **frozen test** | **180/180 cells, both protocols** | `results/frozen_test/table_frozen_paired.csv` |
| fingerprint method comparison, development arm | validation | 30/30 targets, both protocols, 3 seeds | `results_dev/` |
| **fingerprint method comparison, test arm** | **frozen test** | **180/180 cells** | `results/frozen_test/table_frozen_paired.csv` |
| **cliff/non-cliff ratio across 22 predictors** | **frozen test** | **360 method-protocol readouts** | `results/frozen_test/table_frozen_ratios.csv` |
| graph models GIN/GINE/MPNN | validation | 30/30 targets, official, seed 42, 3 initialisation seeds | `results_graph_dev/` |
| interval quality, signal ranking, enrichment, selective prediction | calibration | 30/30 targets, both protocols, 3 seeds | `results_difficulty_dev_v2/` |
| selection theory: closed form, quadrature fit, implied noise | calibration + measured degrees | 30/30 targets | `analysis/`, `results/descriptive/dev_degree_null.csv` |
| robustness over ten assumption sets | calibration | 30/30 targets | `results/descriptive/selection_robustness_summary.csv` |
| external noise from ChEMBL replicates | ChEMBL, independent | 17/30 targets pass the tie filter | `results/descriptive/external_noise_chembl.csv` |
| **deviation amplification, lambda\*, oracle affine bound** | **frozen test** | **90/90 cells per protocol** | `report/table_frontier_statistics_{official,scaffold}.csv` |
| **NDSE, matched and two prospective arms** | **frozen test** | **180/180 cells** | `results/frozen_test/table_ndse_matched.csv` |
| **NDSE sizing sensitivity, 7 rules incl. leakage-free and fixed** | **frozen test** | **180/180 cells** | `results/frozen_test/ndse_sizing_sensitivity.csv` |
| **NDSE against 15 other prospective difficulty signals** | **frozen test** | **180/180 cells, 16 signals + 1 oracle** | `results/frozen_test/ndse_signal_comparison.csv` |
| **NDSE contrast across 11 predictors** | **frozen test** | **1 980 readouts, 22 aggregates** | `results/frozen_test/ndse_predictor_robustness.csv` |
| **quartile monotonicity, pre-registered claim N1** | **frozen test** | **180/180 cells** | `results/frozen_test/ndse_quartile_monotonicity.csv` |
| external ENPP2 transfer | independent test | 43 test molecules, 5 cliff | `results_external_enpp2/` |
| external ADMET arm, matched and leakage-free prospective | independent test | 4 of 10 datasets usable | `results/external/table_ndse_external_admet_v2.csv` |
| GraphCliff, retrained and from checkpoints | their protocol, official test | 30/30 targets | `results/external/graphcliff_per_target.csv` |
| ACANet, released per-target results | their protocol | 30/30 targets | `results/external/acanet_per_target.csv` |

## NDSE: what is label-free and what is not

Revised 2026-12-13 by the final independent audit, which found the third bullet of the
previous version to be false. Three arms, not two, and the distinction is carried in every
table as `sizing_depends_on_test_labels`.

* **The statistic is label-free.** h(x) is built from the test molecule's structure and the
  *fitting* labels. No evaluated label enters its value, on any arm. This part was always
  correct.
* **`matched`: group size from the observed cliff fraction** — a function of the test labels.
  A fair-comparison device, not a deployable procedure. Flagged `direct`.
* **`prospective_published`: group size from the published non-test cliff fraction.** This was
  previously described as using no test label at any point, which was wrong. The upstream rule
  labels a molecule a cliff compound when any partner in the whole dataset qualifies, and the
  partner may be a test molecule, so 2.97% of non-test molecules carry a label that only a test
  partner supports and the fraction is inflated by +0.0296. Flagged `indirect`, retained for
  comparability, **not to be quoted as prospective** (`RESEARCH_HISTORY.md` H24).
* **`prospective_restricted`: group size from the non-test cliff fraction with the labels
  recomputed inside the non-test subset.** No test activity reaches the number by any route.
  Flagged `none`. **This is the deployable arm and the one to quote**: +0.2617
  [+0.1305, +0.3695] official, +0.1603 [+0.1003, +0.2125] scaffold.
* Sizings fixed a priori (0.20, 0.25, 1/3, 0.50) depend on no label whatever and agree with
  the restricted arm; they are in `results/frozen_test/ndse_sizing_sensitivity.csv`.
* The arms are reported side by side and never merged into one number.

## Rules this table imposes

1. A claim that cites "30 targets" must also say which partition and how many cells.
2. Development and test results are never pooled into one number, even where they agree.
3. The graph family has no test readout and none may be implied.
4. A quantity whose group sizes came from the test labels, **directly or through the published
   cliff column**, is never quoted as prospective.
5. The frontier "exchange rate" is not quoted: at lambda = 0 the cliff error is stationary,
   so the ratio divides by approximately zero and the printed value is an artefact.
6. A reported number must have saved code that regenerates it from stored artefacts. The
   external ADMET read-out violated this and was repaired (`src/activity_cliff/analysis/external_ndse_readout.py`).
7. Tables joining two families are joined on the canonical structure, never on row position,
   and the correspondence is asserted per cell.

## Independent verification of this table, 2026-12-13

Four checks were re-derived from the artefacts rather than taken from the documents
(`audit/final_independent/`):

| check | script | result |
|---|---|---|
| every molecule correspondence the tables rely on, by identity | `src/activity_cliff/audit/audit_join_integrity.py` | **180/180 cells pass** all seven checks; 0 positional mismatches, although 1 804 raw SMILES differ from their canonical form |
| completeness, uniform environment, no reused pilot cell, cross-family partition sizes | `src/activity_cliff/audit/audit_artifact_uniformity.py` | **540/540 cells**, one environment (rdkit 2026.09.3, scikit-learn 1.9.0, Python 3.13.14), 0 reused pilots, 0 size disagreements |
| H21's measured effect of the library-version change | `audit_h21_recheck.py` | reproduces: max abs delta 0.01970, mean signed -0.00024, splits identical |
| the published cliff rule, reproduced from structures | `src/activity_cliff/audit/audit_cliff_label_leakage.py` | 0.99991 agreement, 5 mismatching molecules in 48 714 |

The six frozen artefacts in `report/` were also confirmed byte-identical to the outputs of
the run that produced them.

## Code that produces the test-partition tables

| script | output |
|---|---|
| `src/activity_cliff/experiments/run_frozen.py` | the 540 cells, restartable, validated on write |
| `scripts/sweep_missing_cells.py` | watcher that recomputes absent cells after a worker dies |
| `src/activity_cliff/analysis/ndse_analysis.py` | `results/frozen_test/table_ndse_matched.csv`, `results/frozen_test/table_ndse_per_cell.csv` |
| `src/activity_cliff/analysis/frozen_summary.py` | `results/frozen_test/table_frozen_ratios.csv`, `results/frozen_test/table_frozen_paired.csv` |
| `src/activity_cliff/analysis/frontier_analysis.py` | `table_frontier_*_{official,scaffold}.csv` |
| `src/activity_cliff/figures/frozen_figures.py` | `figures/fig_ndse_matched.png`, `figures/fig_representations_frozen.png` |
| `src/activity_cliff/analysis/external_ndse_readout.py` | `results/external/table_ndse_external_admet_v2.csv`, asserted against the earlier table |
| `src/activity_cliff/audit/audit_cliff_label_leakage.py` | `results/audit/cliff_label_leakage.csv`, `results/audit/nontest_cliff_fraction.csv` |
| `src/activity_cliff/audit/audit_ndse_signals.py` | `results/frozen_test/ndse_sizing_sensitivity.csv`, `results/frozen_test/ndse_signal_comparison.csv` |
| `src/activity_cliff/audit/audit_ndse_predictors.py` | `results/frozen_test/ndse_predictor_robustness.csv` |
| `src/activity_cliff/audit/audit_join_integrity.py` | `results/audit/join_integrity.csv` |
| `src/activity_cliff/audit/audit_artifact_uniformity.py` | `results/audit/artifact_uniformity.csv` |

Artefacts retired by this pass are kept under `report/superseded_2026-12-13/`.
