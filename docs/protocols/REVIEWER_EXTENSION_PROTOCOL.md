# Reviewer-motivated extension — pre-registration

**Status: not part of the original pre-registration.** `docs/protocols/EXTENSION_PROTOCOL.md` was frozen before
Stage 1–4 ran. Everything in this document was added on 2026-12-15 in response to review of the
finished manuscript, and every result it produces is labelled **reviewer-motivated** in the
results package. None of it may be reported as a planned endpoint, and none of it changes the
status of the Stage 1–4 results.

This document is written and committed **before any of the new numbers is computed or looked
at**. Where it fixes a threshold, a grid or a decision rule, that value is in the code before the
first cell runs.

---

## 0. What prompted it

Two scientific objections to the manuscript, both fair:

1. **The screening experiment pairs a Tanimoto SVR point predictor with a random-forest
   uncertainty signal.** The pair is not native: the uncertainty does not come from the model
   whose predictions are being ranked. If the negative screening result is an artefact of that
   mismatch, it should disappear when the point predictor and the uncertainty estimator are the
   same model.
2. **No strategy in Stage 4 ranks by the quantity a screening campaign actually wants**, namely
   P(Y ≥ t | x, D). Section IV of the manuscript argues that maximising expected hits requires
   ranking by that probability rather than by a lower quantile of potency, and then does not test
   it. The argument should be tested, not asserted.

A third, procedural item is included because the first two depend on it: a check that the point
estimate and the cluster bootstrap target the same estimand (§4).

---

## 1. What may and may not be reused

* **Reused unchanged:** the panels, the partitions (`common.split_indices`, seeds 42/43/44), the
  two protocols, the frozen cells, the cluster definitions, the budget rule, the active
  definitions, the metric code and the bootstrap.
* **Recomputed, under gates:** the fit/validation/calibration quantities the frozen cells do not
  store. Recomputation uses the same data, the same partitions and the **stored** hyperparameters
  from each cell's `screening_audit.json`. A cell is admitted only if it reproduces that cell's
  frozen test predictions (`prediction` and `forest_prediction`) to 1 × 10⁻⁸. A cell that fails
  is reported as a failure and excluded.
* **Forbidden:** new datasets, new graph architectures, new hyperparameter searches, retraining
  any model with settings other than the stored ones, and re-running Stage 1–4.

---

## 2. Native predictor–uncertainty pairing

**Arm A (existing, reproduced as a gate):** point predictions from the Tanimoto SVR, uncertainty
from random-forest tree variance.

**Arm B (new):** point predictions from the **same random forest** whose tree variance supplies
the uncertainty — 400 trees, `min_samples_leaf=1`, `max_features=0.3`, `random_state=seed`, as
already fitted inside `screening_simulation.py`. The point prediction is the mean over trees; the
uncertainty is the variance over trees. Nothing else differs: same partitions, same candidate
pool, same budget, same isotonic calibration on validation, same conformal quantiles on
calibration, same κ and ρ grids selected on validation.

Both arms are scored with the identical six strategies plus the two probability rules of §3:

| strategy | score |
|---|---|
| random | — |
| potency-only ranking (the baseline) | ŷ |
| uncertainty-penalised | ŷ − κ σ̂ |
| reliability filter, then rank | discard the least reliable ρ, then ŷ |
| optimistic | ŷ + κ σ̂ |
| two-sided conformal lower edge | ŷ − q̂_abs σ̂ |
| signed one-sided conformal lower bound | ŷ − q̂_signed σ̂ |

κ ∈ {0.25, 0.5, 1.0} and ρ ∈ {0.1, 0.2, 0.3}, selected on the **validation** partition by
Precision@K and then frozen, exactly as in Stage 4.

**Endpoints N1–N5**, reported for both arms, both panels, both protocols, both active
definitions: Precision@K, Recall@K, enrichment factor, Top-K regret, unseen-scaffold share, at
the primary budget. **Both absolute values and paired differences against potency-only ranking
are reported**; the manuscript so far quotes only differences.

**Direction declared:** none. The purpose is to find out whether the Stage 4 conclusions hold
when the pair is native. A result in either direction is reported.

**Decision rule fixed now:** the Stage 4 conclusion is said to *survive* if, in arm B, the
uncertainty penalty's paired difference in Precision@K does not resolve above zero on either
panel under the primary active definition, and the two conformal bounds remain negative. It is
said to be *overturned* if any pessimistic rule resolves above zero on both panels. Anything else
is reported as mixed, with the pattern described.

---

## 3. Probability-of-activity ranking

The decision-aligned comparator. For an active threshold t, rank by an estimate of
P(Y ≥ t | x, D). Two estimators, both using only fit/validation/calibration information:

1. **Gaussian approximation**: p̂(x) = Φ((ŷ(x) − t) / σ̂(x)).
2. **Empirical signed-residual**: let z_i = (ŷ(x_i) − y_i) / σ̂(x_i) on the **calibration**
   partition and F̂ its empirical distribution function. Then
   p̂(x) = F̂((ŷ(x) − t) / σ̂(x)), because Y ≥ t ⟺ z ≤ (ŷ − t)/σ̂. F̂ is computed with the
   standard (n+1) continuity correction so that p̂ ∈ (0, 1).

**σ̂ is an error scale, not a verified standard deviation** (`docs/protocols/EXTENSION_PROTOCOL.md` §5.5): the
isotonic map is fitted on validation and rescaled by √(π/2) under a half-normal assumption whose
tail is known to be too light. Variant 1 therefore inherits a distributional assumption that the
data do not support, and variant 2 is included precisely because it does not. **Neither is
presented as a calibrated probability until the diagnostics below say so.**

**Probability quality, on the test partition:** Brier score against the realised indicator
1[y ≥ t]; the Murphy decomposition into reliability, resolution and uncertainty where the bin
counts allow; a reliability curve over ten equal-width bins; and the expected calibration error.
A constant predictor at the pool base rate is reported alongside as the reference every
probability estimate must beat.

**Ranking comparison:** both probability rules enter the same strategy comparison as §2, on the
identical candidate pools and budgets, under **both** the fixed pKi ≥ 8 threshold and the
secondary training-quantile threshold. Ranking by p̂ is invariant to any strictly increasing
transform of p̂, so variants 1 and 2 give the same ordering whenever F̂ is strictly increasing on
the observed range; this is checked rather than assumed, and the rank correlation between the two
orderings is reported.

**Direction declared:** none. The manuscript's own argument predicts that probability ranking
should beat a lower quantile; it does not predict that it beats potency-only ranking, because
with a constant σ̂ the two coincide. The interesting question is whether the *variation* in σ̂
helps or hurts, and that is what the comparison measures.

---

## 4. Statistical check: one estimand

`audit_ndse_signals.bootstrap` reports `mean` as the unweighted mean over targets and builds its
interval by resampling whole clusters and taking, within each draw, the ratio of the summed
values to the summed counts. The ratio-of-means estimator has the unweighted target mean as its
population target, so the two should agree; whether they do in these small, unbalanced cluster
structures is an empirical question and is checked before any new interval is quoted.

**What is checked:** for every endpoint already reported, the bootstrap mean against the point
estimate, and the median of the draws against both. **What is done if they differ:** the
discrepancy is quantified, the affected intervals are recomputed under the estimator that matches
the reported point estimate, and the correction is documented in `docs/EXTENSION_STATUS.md`. No
interval is silently replaced.

---

## 5. Tables and figures fixed in advance

**Tables.** (a) Absolute values of every primary screening metric — random, potency-only, each
uncertainty-aware strategy and each probability strategy — separately for each panel, protocol,
base predictor and active definition. (b) A per-model comparison on the 12 common targets with
SVR, random forest, GINE, MPNN, GraphCliff and the 16-neighbour local mean as **individual rows**;
model families are not pooled into a row that also contains individual models.

**Figures**, single-column IEEE width, from real data only: potency distributions for both panels;
cumulative hits and hit rate against assay budget; strategy comparison on hit rate and
unseen-scaffold share; and a probability reliability curve if the diagnostics in §3 are
informative.

---

## 6. Reporting rules

1. Every number from this document is labelled **reviewer-motivated extension** wherever it
   appears, and is listed with role `reviewer` in `docs/PAPER_RESULTS_PACKAGE.md`.
2. Holm correction runs within the same families as Stage 4 — the strategies compared against
   potency-only ranking, within one protocol, active definition, signal and metric — now with the
   two probability rules added to the family. The family size is reported with every corrected
   p-value.
3. An interval spanning zero is a failure to resolve, never equivalence.
4. No method is selected for reporting on the strength of its result. Every strategy declared
   here is reported for every panel, protocol and definition, including where it loses.
5. If the new arms contradict the manuscript's conclusion, the conclusion changes. If they
   support it, that is stated without strengthening the original claim beyond what the new
   evidence adds.
