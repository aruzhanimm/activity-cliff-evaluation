# Figures

Each figure is listed with the table it is built from and the partition that table reports, so a
figure can never be read as saying more than its source does. Figures from earlier hypotheses
that the study later refuted are not published here.

PDF is vector with embedded Type-42 fonts and is sized for a two-column layout; PNG is 600 dpi.
Where only a PNG exists the figure was produced earlier in the study, before the figure code was
standardised.

## Built for publication

| figure | source | partition | content |
|---|---|---|---|
| `fig_signal_comparison.{pdf,png}` | `results/frozen_test/ndse_signal_comparison.csv` | frozen test | sixteen label-free difficulty axes and one oracle against the benchmark's cliff subset at matched size, cluster intervals, Holm significance marked |
| `fig_sizing_sensitivity.{pdf,png}` | `results/frozen_test/ndse_sizing_sensitivity.csv` | frozen test | the same contrast under all seven sizing rules, coloured by whether the rule depends on the evaluated labels |
| `fig_predictor_robustness.{pdf,png}` | `results/frozen_test/ndse_predictor_robustness.csv` | frozen test | the same contrast computed separately for each of eleven predictors |

## Carried over from the study

| figure | source | partition | content |
|---|---|---|---|
| `fig_ndse_matched.png` | `results/frozen_test/table_ndse_per_cell.csv` | frozen test | per target, the cliff ratio against the label-free ratio, matched and leakage-free arms |
| `fig_representations_frozen.png` | `results/frozen_test/table_frozen_paired.csv` | frozen test | paired cliff-RMSE differences by representation |
| `fig_frontier_official.png`, `fig_frontier_scaffold.png` | `results/frozen_test/table_frontier_curve_*.csv` | frozen test | the deviation-amplification curve, cliff and non-cliff error moving in opposite directions, with `λ*` marked |
| `fig_selection_theory.png` | `results/descriptive/dev_degree_null.csv` | calibration + whole dataset | the ratio predicted by the closed form against the observed ratio, per target |
| `fig_selection_null.png` | `results/descriptive/table_selection_null.csv` | whole dataset | the pure-noise null |
| `fig_representation_floors.png` | `results/descriptive/table_representation_floors.csv` | whole dataset | attainable RMSE floors from representation collisions against observed error |
| `fig_collision_taxonomy.png` | `results/descriptive/table_collision_taxonomy.csv` | whole dataset | hashing, binarisation and genuine representation limits separated |
| `fig_similarity_mismatch.png` | `results/descriptive/table_similarity_attribution.csv` | whole dataset | which of the three similarity channels flags each cliff pair |
| `fig_conformal_coverage.png`, `fig_interval_quality.png` | `results/development/table_conformal_coverage.csv`, `table_interval_quality.csv` | calibration | coverage and Winkler interval score by scale function |
| `fig_risk_coverage.png`, `fig_selective_prediction.png` | `results/development/table_practical_selection*.csv` | validation | the risk–coverage curve and the cliff share of the discarded set |
| `fig_difficulty_signals.png` | `results/development/table_difficulty_signals_v2.csv` | validation | ranking quality of each difficulty signal |
| `fig_local_averaging.png` | `results/development/table_fingerprint_methods_validation.csv` | validation | the local-averaging baseline against the tuned models |

## Reading the frozen-test figures

The frozen test partition was evaluated once, after the protocol was written. The three
publication figures are **post-hoc robustness checks** of an already-reported direction: the
signal set, the orientations and the fixed fractions were fixed in the script before it ran, and
every outcome is plotted, including the one that goes against the project's own statistic
(random-forest ensemble variance separates error nominally better than neighbourhood
dispersion). They are not pre-registered endpoints, and
`docs/CONTRIBUTIONS.md` section 4 item 9 states this where the numbers appear.

Regenerate everything with:

```bash
scripts/make_results.sh <frozen-results-root>
```
