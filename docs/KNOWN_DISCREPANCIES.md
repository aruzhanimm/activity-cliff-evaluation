# Known discrepancies between published tables

Small, fully explained differences between tables that report the same quantity. Each is
recorded here rather than silently reconciled, and each entry says which file to quote.

---

## 1. Two confidence intervals for the matched-size contrast

`results/frozen_test/table_ndse_matched.csv` and
`results/frozen_test/ndse_sizing_sensitivity.csv` both report the paired per-target difference
between the leakage-free label-free ratio and the cliff ratio. The **point estimates agree to
sixteen significant figures**; the cluster-bootstrap intervals differ in the third decimal.

| file | official, leakage-free sizing |
|---|---|
| `table_ndse_matched.csv` (`paired_prospective_restricted_minus_cliff`) | 0.261719 [0.130511, 0.369454] |
| `ndse_sizing_sensitivity.csv` (`nontest_restricted`) | 0.261719 [0.133220, 0.371110] |
| `ndse_signal_comparison.csv` (`local_dispersion_16`) | 0.261719 [0.133220, 0.371110] |

**Cause, verified by replay.** The two scripts use the identical estimator — whole clusters
resampled with replacement, each draw size-weighted as
`Σ_c sum_c / Σ_c count_c` — the identical number of draws (20 000) and the identical seed (42).
They differ only in *where in the random stream the cluster indices are drawn*.
`activity_cliff.cluster_statistics.cluster_bootstrap` first draws the naive target-level
bootstrap with `rng.choice(...)`, which advances the generator, and only then draws the cluster
indices. `activity_cliff.audit.audit_ndse_signals.bootstrap` reports no naive interval and draws
the cluster indices immediately.

Replaying both orders from `results/frozen_test/table_ndse_per_cell.csv` reproduces the two
published intervals to six decimals:

| draw order | interval |
|---|---|
| naive pass first, then clusters | [0.130511, 0.369454] — matches `table_ndse_matched.csv` |
| clusters immediately | [0.133220, 0.371110] — matches the other two |

So this is Monte-Carlo noise in a 20 000-draw bootstrap over **12 clusters**, not a disagreement
about the estimand, the data or the method. With 12 resampling units the percentile bounds are
inherently coarse; a spread of roughly 0.003 between two independent 20 000-draw runs is the
expected order of magnitude.

**Which to quote.** Use the pair
`ndse_signal_comparison.csv` / `ndse_sizing_sensitivity.csv` for anything about difficulty
signals or sizing rules: they come from one script, agree with each other exactly, and are the
only tables carrying the two-sided p-values and the Holm and Benjamini–Hochberg corrections.
Use `table_ndse_matched.csv` for the three-arm summary of the sizing leakage, where it is the
primary source. Do not mix the two in one sentence, and do not select the narrower interval.

---

## 2. Terminology: `h_prospective` renamed

Earlier tables used `ratio_h_prospective` for what is now
`ratio_h_prospective_restricted`. The rename was made when the audit established that the
sizing rule then called "prospective" was not in fact label-free: the published cliff label of a
non-test molecule can be switched on by a test partner, so sizing by the published non-test
cliff fraction depends on the evaluated labels **indirectly**. The three arms are now named and
flagged explicitly in every table:

| arm | sizing rule | `sizing_depends_on_test_labels` |
|---|---|---|
| `h_matched` | the test set's own observed cliff fraction | `direct` |
| `h_prospective_published` | published `cliff_mol` averaged over non-test molecules | `indirect` |
| `h_prospective_restricted` | the pair rule re-evaluated inside the non-test subset alone | `none` |

Only the third is deployable, and it is the one quoted. The second is retained for
comparability with earlier tables and is flagged everywhere it appears.
See `docs/protocols/PROTOCOL_NDSE.md` section 8 and `docs/reports/RESEARCH_HISTORY.md` H24.

---

## 3. One table was regenerated from its artefacts

The original ADMET read-out table was produced during the study by a script that was never
saved, and is not published here. `src/activity_cliff/analysis/external_ndse_readout.py` regenerates it from the stored
per-molecule artefacts and asserts agreement with the original at `rtol = 1e-9` on all four
datasets. The regenerated table, published here as
`results/external/table_ndse_external_admet_v2.csv`, additionally carries the leakage-free and
fixed-fraction arms and the per-quartile read-out. The original is retained in the research
archive, not here.

---

## 4. The upstream metadata table is stale

The benchmark ships a metadata table of per-target cliff counts. It matches the
**pre-correction** release exactly on all 30 targets and disagrees with the corrected data on
**28 of 30** counts, by up to +183. Nothing in this repository reads it; cliff labels are taken
from each target's own `cliff_mol` column. Recorded because a reader comparing against the
metadata table will find a discrepancy that is upstream's, not this project's, and because it is
not an error in the benchmark's data — only in a derived summary shipped alongside it.
