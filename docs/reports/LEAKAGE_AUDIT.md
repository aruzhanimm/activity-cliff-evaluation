# Leakage audit: which analyses have read the official test labels

Written in response to a direct question, before any further methodology choices.
The point of the audit is that a decision made after seeing a test-set statistic is
contaminated even when no model was fitted to it.

Partition roles in this project: **fit** (model fitting and out-of-fold residuals),
**validation** (hyperparameters, correction knobs, error models), **calibration**
(conformal quantiles only), **test** (final reporting only). Validation and
calibration are carved out of the official training partition, so the official
test partition is never involved in any fitting.

## A. Analyses that HAVE read official test labels

| Analysis | What it read test labels for | Was any model or method chosen by test performance? |
|---|---|---|
| `src/activity_cliff/data/audit_data.py` | Potency-representation consistency, reproduction of the published cliff labels, potency ranges inside fingerprint-collision groups, train/test overlap checks, comparison against upstream metadata. | No. Purely descriptive; no model is fitted anywhere in this script. |
| `src/activity_cliff/analysis/representation_analysis.py` | `rmse_floor_test` and `rmse_floor_test_cliff` — the attainable oracle floors are evaluated **on the test partition**. | No model fitted. But see section C: these numbers drove a research decision. |
| `src/activity_cliff/analysis/cliff_selection_analysis.py` | The "real" arm fits kernel ridge on the training partition and evaluates on the **official test partition**. The headline gap ratios (1.199 / 1.201 / 1.203) are test-set numbers. | The ridge was chosen on a validation slice of training data, not on test. But the resulting gap ratios drove a research decision. |
| Tight-cliff subset sizing (ad-hoc script, now folded into `src/activity_cliff/experiments/baselines.py`) | Counted how many test molecules fall in representation-consistent cliff subsets, which requires their potencies. | No. Counts only. |
| `src/activity_cliff/experiments/experiment.py` pilot runs in `results_pilot/` | Production mode: printed and stored test RMSE for 4 targets × 2 protocols × seed 42. | No. These were timing and pipeline-validation runs; no configuration was altered on the basis of their test numbers. |

## B. Analyses that have NOT touched the test partition

| Analysis | Evidence |
|---|---|
| `experiment.py --development` | The test partition is never featurised: `ROLES = ['val','cal']`, so no test prediction exists. Enforced by `tests/test_experiment.py::test_development_mode_never_writes_test_artifacts`. |
| `baselines.py --development` | Same role restriction; reports the validation partition. |
| `graph_models.py --development` | Same role restriction. |
| `difficulty_analysis.py --development` | Reports the **calibration** partition and takes conformal quantiles from **validation**. Test is untouched. |
| `src/activity_cliff/analysis/selection_theory.py`, `src/activity_cliff/analysis/selection_falsification.py` | Consume only observables from `results_difficulty_dev`, i.e. the calibration partition. The falsification test — the primary confirmatory analysis — is therefore test-free. |

## C. The real exposure, stated plainly

No hyperparameter, model, representation or method configuration was selected using
test outcomes, and no test label has ever entered a fitting routine. The exposure is
of a different kind: **two pivotal research decisions were made after looking at
test-partition descriptive statistics.**

1. Abandoning the representation-collision hypothesis rested on the attainable
   floors in `src/activity_cliff/analysis/representation_analysis.py`, computed on the test partition
   (cliff-subset floor 0.0046 against an observed error near 0.77).
2. Concluding that the cliff/non-cliff ratio is insensitive to the cliff definition
   rested on the three ratios in `src/activity_cliff/analysis/cliff_selection_analysis.py`, all computed on the
   test partition.

This is researcher-degrees-of-freedom exposure rather than classical leakage. It
does not bias any reported model comparison, but it does mean the *narrative* was
shaped with test data in view, so confidence in it should not be taken as if the
hypotheses had been pre-registered.

## D. Mitigation, in order of execution

1. **Re-derive both pivotal quantities on development partitions only.**
   `src/activity_cliff/analysis/representation_analysis.py` gains a mode that computes the floor on the official
   *training* partition, and `src/activity_cliff/analysis/cliff_selection_analysis.py` gains a mode that
   evaluates its real arm on a held-out slice of training data. If both conclusions
   survive, the pivot is justified without test exposure, and the test-partition
   versions become confirmatory numbers reported once.
2. **Treat the falsification test as the primary confirmatory analysis.** It already
   uses the calibration partition only, its two main parameters are measured rather
   than fitted, and its prediction of the per-target ratio was made with no
   remaining freedom.
3. **Freeze the protocol in writing before the final test evaluation**, listing the
   primary and secondary endpoints, the methods to be compared, and the aggregation
   rule. Run the test evaluation once.
4. **Report the test-partition descriptive statistics of section A as such**, with a
   note that they were available during exploration.

## E. A separate, non-test partition error found during this audit

In `difficulty_analysis.py --development`, the learned difficulty model is trained on
the validation partition while the conformal quantile is *also* taken from validation.
The scale function therefore fits its own calibration data, the normalised scores are
too small, and marginal coverage collapses to **0.687** against a nominal 0.90. This
is not test leakage, but it invalidates the `learned_error_model` row of the
development coverage table.

In production mode the two roles are disjoint — the error model uses validation and
the quantile uses calibration — so the method is sound as specified; only the
development read-out is affected. The development table must carry this caveat, and
the learned scale has to be re-measured in production mode before any claim is made
about it. The raw-feature scales (`constant`, `dispersion_only`, `residual_only`,
`similarity_only`) are unaffected, because they are fixed functions that fit nothing.

## F. Residual risk that cannot be removed

The activity-cliff labels themselves are computed by the benchmark from the potencies
of all molecules, training and test pooled. Any analysis of a cliff subset therefore
conditions on test labels by construction. This is a property of the benchmark, not a
choice of ours, and it is precisely the property that the selection analysis
quantifies. It must be disclosed rather than worked around.

## G. Added after the audit was first written: GraphCliff reproduction

The official GraphCliff implementation (github.com/dmis-lab/GraphCliff, MIT) was run
on all 30 targets under **the authors' own protocol**, which fits on 90% of the
official training partition (10% validation, stratified on `cliff_mol`) and evaluates
on the official test partition. These are therefore **test-partition numbers**, read
by us.

They are recorded as an external reference for a published baseline, and no
configuration of our own method may be chosen on the basis of them. Two consequences
must be carried into any write-up:

1. GraphCliff is **advantaged** relative to our methods, which fit on only 70% of the
   training partition because validation and calibration are carved out of it. If our
   fingerprint baselines match it on cliff RMSE despite that handicap, the comparison
   understates them; if they lose, the gap is partly protocol.
2. Their validation split is stratified on the cliff label, which our protocol
   deliberately avoids. Their protocol therefore uses cliff information that ours
   does not.

Our own GIN/GINE/MPNN runs remain the within-protocol graph comparison, because they
use exactly our partitions.

## H. Independent source audit, 2026-12-13

Sections B–D describe an earlier understanding. In official development runs
the fitting and prediction roles exclude official test cases. However,
common.load_target featurises every structure and reads every activity, and
baselines.tight_cliff_mask uses activities over the full target, including
official test, for *subset evaluation*. In the separate scaffold protocol,
common.split_indices repartitions all rows from scratch. Official test cases
can therefore enter scaffold training, validation and calibration. Within
each scaffold run its own held-out scaffolds are still disjoint. V2 trains
the learned scale on fit-fold residuals, but OOF residual-bank features in
one fold can depend indirectly on that fold's labels through other models.
The calibration/test split remains separate in production. In development,
SVR C is chosen on validation and validation also supplies the quantile, so
development coverage has no clean split-conformal guarantee. Neither the
benchmark's cliff-stratified split nor scaffold shift guarantees exchangeability.
Reanalysis on development cannot undo any prior exposure. External authors'
scores on the same benchmark are also retrospective.

## I. Final independent audit, 2026-12-13: section F has a consequence that was missed

Section F records that the benchmark's cliff labels are computed from the potencies of all
molecules, train and test pooled, and that any analysis of a cliff subset therefore conditions
on test labels by construction. That is correct, and it was disclosed. **What was missed is
that it also contaminates a quantity the project described as free of test labels**: the
prospective NDSE arm sized its groups from the mean of the published `cliff_mol` column over
non-test molecules, and a non-test molecule's published label can be switched on by a test
partner.

Quantified for the first time here (`src/activity_cliff/audit/audit_cliff_label_leakage.py`, which reproduces the
upstream three-channel rule at 0.99991 agreement before using it):

| quantity | value |
|---|---|
| non-test molecules whose cliff label only a test partner supports | **2.97%** on average, 7.69% at worst |
| inflation of the non-test cliff fraction, 0.3585 against 0.3288 | **+0.0296**, 8.3% of the cliff subset |
| molecule-cell instances over the 180 frozen cells | 7 137 |

The exposure is a **sizing** exposure, not a fitting one: no model was fitted to anything new,
no hyperparameter moved, and h(x) itself remains label-free on every arm. The repair is a
restricted recomputation of the labels inside the non-test subset, plus sizings fixed a priori;
all variants reproduce the result (`RESEARCH_HISTORY.md` H24, `docs/protocols/PROTOCOL_NDSE.md` section 8).

Three further exposures are restated here so that they are in one place:

1. **The project's narrative was shaped with test descriptive statistics in view** (section C).
   This remains the largest soft exposure and no amount of later analysis removes it. The
   frozen evaluation closed afterwards, and the two results it changed — the residual
   correction reversing sign and the ratio band widening — both went *against* the
   project's prior expectation, which is weak evidence that the exposure did not simply
   confirm what was wanted.
2. **The analyses added during this audit were specified after the test partition had been
   read many times.** The sizing-sensitivity, signal-comparison and predictor-robustness
   analyses are therefore **post-hoc audit checks of an already-reported direction**, not
   pre-registered endpoints, and they are labelled so in every table and in
   `FINAL_INDEPENDENT_AUDIT.md`. They were run once, with the signal set, orientations and
   fixed fractions written into the script before it was executed, and every outcome is
   reported including the one that is unflattering (ensemble variance matching or beating the
   project's own statistic).
3. **The scaffold protocol remains a stress test, not an independent confirmation**
   (section H). Nothing in this audit changes that.
