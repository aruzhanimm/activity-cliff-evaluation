# Figures

Each figure is listed with the table it is built from and the partition that table reports, so a
figure cannot be read as saying more than its source does. The caption given here is the
figure's own title, taken from the code that draws it. Figures belonging to hypotheses the study
later refuted are not published.

PDF is vector with embedded Type-42 fonts and is sized for a two-column layout; PNG is 600 dpi.
Where only a PNG exists, the figure was produced earlier in the study, before the figure code was
standardised, and is 300 dpi.

## Overview

Produced by `activity_cliff.figures.overview_figures`.

| figure | partition | content |
|---|---|---|
| `fig_pipeline.{pdf,png}` | --- | the experimental design, from benchmark through the frozen evaluation to the three analyses |
| `fig_theory_fit.{pdf,png}` | calibration + whole dataset | predicted against observed cliff/non-cliff ratio per target. Source: `results/descriptive/dev_degree_null.csv` |

## Built for publication

Produced by `activity_cliff.figures.paper_figures` from the audit tables.

| figure | partition | content |
|---|---|---|
| `fig_signal_comparison.{pdf,png}` | frozen test | *Sixteen label-free difficulty axes against the benchmark's cliff subset, at matched group size.* Forest plot, both protocols side by side in a shared row order, cluster intervals; a filled marker means Holm *p* < 0.05, an open marker not significant, and the oracle that reads the evaluated label is drawn separately. Source: `results/frozen_test/ndse_signal_comparison.csv` |
| `fig_sizing_sensitivity.{pdf,png}` | frozen test | the same contrast under all seven sizing rules, coloured by whether the rule depends on the evaluated labels. Source: `results/frozen_test/ndse_sizing_sensitivity.csv` |
| `fig_predictor_robustness.{pdf,png}` | frozen test | the same contrast computed separately for each of eleven predictors. Source: `results/frozen_test/ndse_predictor_robustness.csv` |

## Frozen test partition

Produced by `activity_cliff.figures.frozen_figures`.

| figure | content |
|---|---|
| `fig_ndse_matched.png` | per target, the cliff ratio against the label-free ratio, one panel per protocol. Source: `results/frozen_test/table_ndse_per_cell.csv` |
| `fig_representations_frozen.png` | paired cliff-RMSE differences by representation, test partition. Source: `results/frozen_test/table_frozen_paired.csv` |
| `fig_frontier_official.png`, `fig_frontier_scaffold.png` | *Cliff and non-cliff error move in opposite directions.* The deviation-amplification curve with `λ*` marked. Source: `results/frozen_test/table_frontier_curve_{protocol}.csv` |

## Whole dataset, descriptive

Produced by `activity_cliff.analysis.analyze_results`.

| figure | content |
|---|---|
| `fig_selection_theory.png` | *A perfect predictor of a smooth mean still fails the cliff metric.* Analytic and Monte-Carlo error inflation on the cliff subset against label noise, for 1, 5 and 20 similar neighbours. This is the mechanism in isolation, computed from the closed form and simulation — **not** a fit to benchmark data. Source: `results/descriptive/selection_inflation_theory.csv` |
| `fig_selection_null.png` | *Part of the gap survives without any discontinuity.* Per target, the real cliff/non-cliff ratio against the ratio obtained on a smooth null surface with no true cliffs. Source: `results/descriptive/cliff_selection_matched.csv`, summarised in `results/descriptive/table_selection_null.csv` |
| `fig_representation_floors.png` | *Collisions bound the error only for low-resolution representations.* Attainable error floor by representation. Source: `results/descriptive/representation_floors_summary.csv` |
| `fig_collision_taxonomy.png` | *Cause of fingerprint collisions (ECFP r = 2, 2048 bits).* Hashing, binarisation and genuine representation limits separated. Source: `results/descriptive/collision_taxonomy.csv` |
| `fig_similarity_mismatch.png` | *Cliff pairs are not fingerprint-similar.* Which of the three similarity channels flags each cliff pair. Source: `results/descriptive/cliff_selection_meta.csv` |

## Development partitions

| figure | content |
|---|---|
| `fig_local_averaging.png` | two panels: *Error tracks deviation from the neighbourhood* (per-molecule absolute error against the gap between the true label and the local mean of its training neighbours) and *The cliff rule selects deviating molecules* (mean absolute deviation, cliff against non-cliff). Source: `results/development/table_local_averaging.csv` |
| `fig_difficulty_signals.png` | *Difficulty signals computable without the molecule's own label.* Ranking quality of each signal. Source: `results/development/table_difficulty_signals_v2.csv` |
| `fig_conformal_coverage.png` | *Conditional coverage on cliff compounds by interval scale.* Calibration partition. Source: `results/development/table_conformal_coverage.csv` |
| `fig_interval_quality.png` | *Interval score rewards narrow intervals that still cover.* Calibration partition. Source: `results/development/table_interval_quality.csv` |
| `fig_risk_coverage.png` | *Risk–coverage: value of flagging before measuring.* Source: `results/development/table_practical_selection.csv` |
| `fig_selective_prediction.png` | *Selective prediction from label-free signals.* Source: `results/development/table_practical_selection_per_target.csv` |

## Reading the frozen-test figures

The frozen test partition was evaluated once, after the protocols were written; earlier contact
with its descriptive statistics is recorded in `docs/CONTRIBUTIONS.md` §4 item 10. The three
publication figures are **post-hoc robustness checks** of an already-reported direction: the
signal set, the orientations and the fixed fractions were fixed in the script before it ran, and
every outcome is plotted — including the one that goes against the project's own statistic,
since random-forest ensemble variance separates error nominally better than neighbourhood
dispersion. They are not pre-registered endpoints, and `docs/CONTRIBUTIONS.md` section 4 item 9
states this where the numbers appear.

Regenerate everything with:

```bash
scripts/make_results.sh <frozen-results-root>
```

## Extension study

Produced by `activity_cliff.extension.extension_figures`, each from a table under
`results/extension/`. Single- or double-column IEEE widths; vector PDF plus 600 dpi PNG.

| figure | partition | content |
|---|---|---|
| `extension/fig_cliff_pair.{pdf,png}` | the whole dataset | a real activity-cliff pair with the differing substructure highlighted, its measured potencies and all three similarity channels |
| `extension/fig_dataset_overview.{pdf,png}` | the whole dataset | both panels: activity distributions, sizes, cliff prevalence and chemical space |
| `extension/fig_potency.{pdf,png}` | the whole dataset | potency distributions of both panels against the pKᵢ ≥ 8 screening threshold |
| `extension/fig_methodology.{pdf,png}` | --- | partitions, sizing rules and what each endpoint compares |
| `extension/fig_independent.{pdf,png}` | test | the primary endpoint under every sizing rule, each tagged by whether it reads a test label, and the quartile curve |
| `extension/fig_signal_comparison_panels.{pdf,png}` | test | label-free signals with intervals, both panels |
| `extension/fig_selection_effect.{pdf,png}` | test + replicate subset | the closed form per target, the replicate test and the semi-synthetic control |
| `extension/fig_graph.{pdf,png}` | test | ratio bands of the three model families on the 12 common targets |
| `extension/fig_screening.{pdf,png}` | test | discovery and hit rate against assay budget, and the novel-scaffold cost |
| `extension/fig_budget.{pdf,png}` | test | cumulative actives found and hit rate against budget, single column |
| `extension/fig_conformal_sensitivity.{pdf,png}` | test | **post hoc**: the two-sided interval's lower edge against a true one-sided 90 % bound |
| `extension/fig_native_arms.{pdf,png}` | test | **reviewer-motivated**: every strategy in the mismatched and the native predictor–uncertainty arm |
| `extension/fig_probability_calibration.{pdf,png}` | test | **reviewer-motivated**: reliability of both P(Y ≥ t) estimators on both panels |

Figures marked post hoc or reviewer-motivated were added after the manuscript was drafted and
are labelled as such wherever they appear; `docs/protocols/REVIEWER_EXTENSION_PROTOCOL.md` §5
records what prompted each.

Regenerate with:

```bash
python -m activity_cliff.extension.extension_figures --tables results/extension \
    --data data --mtac $MTAC_PANEL --out figures/extension
```
