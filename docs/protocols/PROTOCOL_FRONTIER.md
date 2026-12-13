# Pre-registered protocol: the cliff/non-cliff error frontier

Written 2026-12-13, **before any of the quantities below were computed on any
partition**. Nothing in this file may be revised after results are inspected;
deviations are appended with a date and a reason.

The question is not "can we predict potency better". Our completed work says no
representation or architecture available to us moves the cliff/non-cliff error ratio.
The question here is **what the cliff-RMSE metric is measuring when it moves**, and
whether its movement is a capability or a choice.

---

## 1. Motivation from our own measured results

Three measurements, already established, motivate this:

* the fitted model beats a plain similarity-weighted local mean by only 7.7% overall,
  and their cliff/non-cliff ratios are statistically indistinguishable;
* the model departs from that local mean **less** on cliff compounds than elsewhere
  (0.3351 against 0.3686, ratio 0.909), while cliff compounds' labels deviate from it
  **1.34 times more**;
* the cliff label is computed from the label being predicted.

Under squared loss the second point is not a defect. The minimiser of expected squared
error given a representation phi is the conditional expectation E[y | phi(x)], which is
precisely a local average over everything phi cannot resolve. A model that
systematically under-shoots extreme labels inside an unresolvable neighbourhood is
behaving optimally for the loss it was trained on. If so, reducing cliff error must cost
something elsewhere, and the cost should be derivable.

## 2. The method and its mathematics

Let f be a fitted model and mu-hat the similarity-weighted mean of the k = 16 nearest
fitting labels (this is exactly the stored `KNN` predictor, so no refitting is needed).
Define the one-parameter **deviation-amplified** predictor

&nbsp;&nbsp;&nbsp;&nbsp;**y-hat_lambda(x) = f(x) + lambda ( f(x) - mu-hat(x) ) = (1 + lambda) f(x) - lambda mu-hat(x)**

with lambda in R. lambda = 0 is the base model, lambda = -1 is the pure local mean, and
lambda > 0 amplifies the model's departure from its own neighbourhood.

On any evaluated set S, writing r = y - f for the residual and d = f - mu-hat for the
deviation,

&nbsp;&nbsp;&nbsp;&nbsp;MSE_S(lambda) = MSE_S(0) - 2 lambda C_S + lambda^2 V_S,
&nbsp;&nbsp;C_S = mean_S[r d],&nbsp;&nbsp;V_S = mean_S[d^2],

a quadratic in lambda, minimised at **lambda*_S = C_S / V_S** with
MSE_S(lambda*) = MSE_S(0) - C_S^2 / V_S.

**Why it should behave differently on the two subsets.** If f were exactly
E[y | phi(x)], the residual r would be uncorrelated with every function of phi(x),
including d, so C = 0 and no amplification could help: lambda* = 0. That orthogonality
is a statement about the *unconditional* distribution. The cliff subset is selected
using y, which breaks it: conditioning on "some similar molecule differs by more than
one log unit" preferentially retains molecules whose label sits far from the
neighbourhood, and therefore correlates r with d within the subset. The prediction is
that C is positive on the cliff subset and non-positive on its complement, so the two
subsets want opposite amplification, and the achievable pairs
(RMSE_cliff, RMSE_noncliff) trace a **frontier** rather than a point.

**Consequence for the literature, if confirmed.** A cliff-RMSE improvement obtained at a
non-cliff cost consistent with this frontier is a move along it: an operating-point
choice expressible as one scalar, not evidence that a model resolves activity cliffs
better. ACANet's awareness factor alpha, tuned per dataset, is exactly such a scalar;
this protocol gives the frontier a closed form and a way to trace it with no training.

## 3. Pre-registered predictions and decision rules

| # | prediction | confirmed if |
|---|---|---|
| P1 | opposite optimal amplification | lambda*_cliff > 0 and lambda*_noncliff <= 0, each with a cluster interval over targets excluding 0 on the cliff side |
| P2 | a monotone frontier | over lambda in [0, 1], macro cliff RMSE decreases and macro non-cliff RMSE increases, both monotone to within noise |
| P3 | no free lunch | no single lambda > 0 improves cliff and non-cliff RMSE simultaneously, per target in at least 24 of 30 targets |
| P4 | positioning of published methods | each published method is classified as *on/inside the frontier* (its cliff gain over our base model is accompanied by a non-cliff cost at least as large as the frontier predicts) or *dominating* (better on both) |

P4 has no preferred outcome. "Dominating" would be evidence of genuine architectural
progress and is reported as such; "on the frontier" would mean the reported cliff gain
is an operating-point move. Protocol differences between their runs and ours are a
confound and will be stated with every P4 number.

## 4. Data discipline

* **lambda is never chosen on test.** For the frontier as a descriptive object, no
  choice is made: the whole curve is reported. For any *method* claim, lambda is fitted
  on the **calibration** partition only, through lambda* = C/V computed there, and
  applied unchanged to test.
* The frontier is computed from already-stored per-molecule predictions in
  `results_frozen_20261213/fingerprint/*/*/*/predictions.csv` (`Global-selected` as f,
  `KNN` as mu-hat). **No model is refitted**, so this adds no training compute and
  cannot alter any existing result.
* Published per-target numbers for P4 come from `results/external/acanet_per_target.csv` and
  `results/external/graphcliff_per_target.csv`, whose test molecules and cliff labels were
  verified identical to the official data for 30 of 30 targets.
* Aggregation, intervals and the cluster definition follow `PROTOCOL.md` section 4
  unchanged: per-target values averaged over seeds, size-weighted cluster bootstrap over
  the 12 shared-molecule clusters, 20 000 draws, seed 42.
* Both protocols are reported separately. The official split is primary.

## 5. What counts as a contribution, and what does not

A method claim is made **only** if a calibration-chosen lambda improves test cliff RMSE
with a cluster interval excluding zero **and** the simultaneous overall-RMSE cost is
reported in the same table. An improvement in cliff RMSE alone is explicitly *not*
claimed as progress, because this protocol's whole point is that such an improvement is
purchasable.

If the frontier is confirmed, the contribution is **diagnostic and methodological**: a
closed form for a trade-off the field currently reports as a capability, a free way to
trace it, and a rule for reading published cliff-RMSE comparisons. That is the honest
framing and it will not be inflated into a performance claim.

If the frontier is *not* confirmed — if amplification fails to reduce cliff error, or if
some lambda improves both subsets — then the conditional-expectation account in our
findings is wrong in an important way, and that is reported as a refutation of our own
analysis.

## 6. Sensitivity analyses fixed in advance

1. lambda grid: -1.0 to 1.5 in steps of 0.1, plus the per-target lambda*.
2. Neighbourhood size for mu-hat: the stored k = 16 predictor is primary; `Nearest`
   (k = 1) is a secondary check that the effect is not an artefact of k.
3. Base model: `Global-selected` is primary; `SVR` and `RF` are secondary checks that
   the frontier is not specific to the validation-selected family.
4. Cliff definition: published labels are primary; the representation-consistent
   tight-80 subset is a secondary check that the frontier is not an artefact of the
   three-channel similarity rule.
5. Scaffold protocol as the out-of-distribution check.

## 7. Computational cost

The entire analysis is a weighted sum of two stored prediction columns per molecule. Its
cost is one pass over roughly 180 CSV files, seconds of compute, and no GPU. This is
stated because a method that needs no training is a feature, not a limitation: if a
scalar post-hoc transform reproduces the cliff-RMSE gains reported for trained
cliff-aware architectures, that is the finding.
