# Research history: claims that were made and then withdrawn

Kept separately so that `FINDINGS.md` carries only conclusions that currently stand.
Every entry records what was claimed, why it was wrong, and what replaced it. The
order is chronological.

---

## H1. "Collisions bound what fingerprint methods can achieve on cliffs"

**Claimed** (first audit, 2026-12-12). Distinct molecules sharing an identical
2048-bit ECFP differ by up to 2.70 log units in potency, and 118 of the 126 molecules
in harmful collision groups are cliff-labelled, so part of the cliff-subset error is
irreducible for fingerprint methods.

**Why it was wrong.** The statement was true but the magnitude was never computed. Once
the attainable oracle floor was derived and evaluated, it came to **0.0046** log units
on the cliff subset against an observed error near 0.77, with **26 of 30 targets at
exactly zero**.

**Replaced by** the current section on representation collisions: the bound exists, is
negligible for ECFP at radius ≥ 2, and matters only for low-resolution representations
such as MACCS (floor 0.119). Confirmed independently by the representation sweep, where
count fingerprints — which remove about three quarters of molecule-level collisions —
give a paired cliff-RMSE difference whose interval crosses zero.

---

## H2. "Selection reproduces about 45% of the excess cliff/non-cliff ratio"

**Claimed** (2026-12-12). A Gaussian-process smooth null with no true discontinuity
reproduced a ratio of 1.071 against a real 1.158 on cliff-fraction-matched targets,
hence roughly 45% of the excess was attributable to label-conditioned selection.

**Why it was wrong.** Three separate problems. The number came from one simulation whose
amplitude and noise had been tuned to match the cliff fraction, so it was not an
estimate of a causal share. The analytic version of the same model, with no model error,
*over*-predicts the ratio (1.62–2.35 against an observed 1.21), so the sign of the
discrepancy depends entirely on how much cliff-independent model error is assumed. And
the whole account is not robust to the noise distribution: under heavy-tailed noise the
cross-target correlation collapses from 0.737 to 0.053.

**Replaced by** a statement that carries no causal share: a model containing no
structure-activity discontinuity anywhere reproduces the observed cliff fraction, ratio
and overall error simultaneously, so **the ratio has no diagnostic power for
discontinuity** — while the size of any genuine contribution remains unidentified.

---

## H3. "The cliff similarity rule mischaracterises the benchmark, and this matters"

**Claimed** (2026-12-12). Only 2.4% of the 28 628 official cliff pairs reach Tanimoto
0.9 in the fingerprint space models consume, and 77.5% are flagged by Levenshtein
similarity of SMILES strings, so the benchmark's cliffs are largely an artefact of the
text encoding.

**Partially withdrawn.** The measurement stands and is reported. The implication does
not: re-deriving the cliff subset inside the model's own fingerprint space, with the
threshold calibrated per target to match the number of similar pairs, leaves the error
gap essentially unchanged (1.199 against 1.201). The rule mischaracterises *what the
subset contains* without changing *what is measured*. Priority for the general idea that
cliff identity depends on the representation belongs to Dabrowski-Tumanski et al.
(arXiv:2605.30831).

---

## H4. "Error tracks deviation from the neighbourhood at correlation 0.78"

**Claimed** (2026-12-12), as evidence for a local-averaging mechanism.

**Why it was wrong.** Both quantities contain the label. With e = y − ŷ and d = y − μ̂,
the identity e = d − b holds exactly, where b = ŷ − μ̂. Simulating b independent of d at
the measured variances gives a **mechanical baseline of 0.680**, so most of the 0.778 is
definitional.

**Replaced by** three non-circular statements: the cliff/non-cliff ratio is *identical*
for the tuned kernel model and for a plain local-mean predictor (1.2107 both); the fitted
model beats the local mean by only 7.7%; and the model departs from the local mean
**less** on cliff compounds than elsewhere (0.335 against 0.369), which is label-free.

---

## H5. "The implied noise level is an independent check the model was not designed to pass"

**Claimed** (2026-12-13). The noise inferred from the cliff metric (median 0.459) matches
published ChEMBL reproducibility, which validates the selection account.

**Overstated.** Measuring noise directly from ChEMBL replicate depositions succeeds on 17
of 30 targets once pairs that are bit-identical across documents are excluded (the median
share of such ties is 0.223, ranging to 0.94). On those targets the measured median is
0.514 against an inferred 0.459, so the **levels agree**. But the inferred value is nearly
constant across targets (interquartile range 0.450–0.473) while the measured value spans
0.417–0.628, and the correlation between them is **r = 0.147, p = 0.57**. The five EC50
targets carry the highest measured noise, as expected for a functional endpoint, and the
inference does not reproduce that at all.

**Replaced by**: the magnitude is consistent with independent measurement in aggregate;
the method does not resolve per-target noise and is not presented as a noise estimator.

---

## H6. Reconstructing non-cliff RMSE from published macro averages

**Claimed** (2026-12-13). From ACANet's published macro RMSE 0.646 and cliff RMSE 0.711,
with a pooled cliff fraction of 0.36, the non-cliff value and hence a ratio of 1.173 were
derived; the same was done for GraphCliff's table.

**Why it was wrong.** The identity RMSE² = f·RMSE²_cliff + (1−f)·RMSE²_non holds for a
single target with that target's own cliff fraction. Applying it to macro-averaged RMSEs
is invalid twice over: the square root does not commute with averaging, and the cliff
fraction varies from 0.087 to 0.55 across targets.

**Replaced by** per-target reconstruction. ACANet's released per-target `results.json`
files give a **mean per-target ratio of 1.2478**; GraphCliff's released checkpoints, run
here, give **1.2620**; our own fingerprint protocol gives **1.2107**. For contrast, the
invalid macro shortcut would have given 1.2486 for GraphCliff against the correct 1.2620.

---

## H7. A cluster bootstrap that narrowed the interval

**Claimed** (2026-12-13, briefly). Cluster resampling gave intervals up to 56% narrower
than naive target-level resampling, which was reported as the dependence correction.

**Why it was wrong.** The implementation drew clusters with replacement and then averaged
over the concatenated members, so unequal cluster sizes made it a size-weighted mean — a
different estimand, which narrows rather than widens.

**Replaced by** resampling cluster means with equal weight. Paired comparisons then widen
as expected, and one borderline result (RDKit descriptors being significantly worse than
ECFP r=2) loses significance. The cliff/non-cliff ratio interval still narrows slightly,
which is itself a finding: shared-molecule clusters do not predict similar cliff ratios,
so dependence between targets is weaker for that particular statistic than feared.

---

## H8. Minor implementation errors, fixed with regression tests

* Representation keys were hashed and the featuriser was called twice; replaced by exact
  integer interning, since `hash` can merge distinct keys and a NumPy object array of
  equal-length tuples silently broadcasts into a matrix.
* `MakeScaffoldGeneric` was applied to the Murcko scaffold instead of the whole molecule,
  and an upstream bug was wrongly suspected in `sim == 1`; both were ours. Cliff-label
  agreement went from 0.57 to 0.9999.
* The first smooth null used the raw Tanimoto kernel, which is not smooth at the cliff
  scale and manufactures cliffs by itself.
* Zeroing a similarity matrix's diagonal broke positive definiteness when the same matrix
  was reused as a regression kernel and GP covariance.
* Graph models received float64 targets for a float32 network.
* Parallel shards each wrote `failures.json`, overwriting one another.
* A `minmax_kernel` draft would have allocated roughly 6 GB; removed as unused.
* Selective-prediction curves assumed "larger means harder", which made inversely oriented
  signals such as nearest-neighbour similarity look useless; orientation is now fixed on
  validation data.
* The learned difficulty model was trained on the same partition that supplied the
  conformal quantile, collapsing marginal coverage to 0.687; it is now trained on
  cross-fitted residuals inside the fitting partition, and coverage recovers to 0.892.
* A `pgrep` pattern matched the shell running it, so a maintenance command suspended
  itself and blocked the remote kernel.

---

## H9. "No label-free signal enriches cliff compounds in the discarded set"

**Claimed** (2026-12-13, in the first constructive section). Discarding the predictions
flagged as least reliable does not concentrate activity-cliff compounds at any coverage,
so label-free signals carry essentially no information about cliff membership.

**Why it was wrong.** The enrichment was computed for exactly one signal — the learned
gradient-boosted error model — and the conclusion was stated for all of them. That signal
turns out to be one of the few with no enrichment (+0.2 pp, interval [-1.1, +1.9]).

**Found by** the independent audit, and confirmed here by two implementations that agree
to six decimals. Evaluating all twenty-one signals with validation-fixed orientation and
fractional retention at the cut: **eleven significantly concentrate cliff compounds**, led
by local label dispersion at k=5 (+5.3 pp, [+3.3, +7.8]) and k=16 (+5.1 pp, [+3.1, +8.3])
on a base rate of 35.5%; and **four significantly do the reverse**, with mean similarity
at k=5 retaining cliff compounds by -11.9 pp ([-14.1, -10.3]).

**Replaced by** a signal-resolved statement. The corrected version is also more useful
than the withdrawn one: it identifies which filter to use (dispersion) and which actively
harms (similarity), where the original claimed nothing worked.

---

## H10. The cliff/non-cliff ratio reported as "identical" for two predictors

**Claimed** (2026-12-13). The ratio is numerically identical for the tuned Tanimoto SVR
and for a plain local-mean predictor, 1.2107 for both.

**Why it was wrong.** That figure was the ratio of macro-averaged RMSEs, while the
per-target intervals quoted beside it belong to the mean of per-target ratios. The two
estimands differ: the per-target means are **1.2411** (SVR) and **1.2448** (local mean).

**Replaced by** the per-target estimand with its paired test: the difference is
**-0.0037 with a cluster interval of [-0.0444, +0.0237]**, so "statistically
indistinguishable" survives while "identical" does not.

---

## H11. Point estimate and interval estimating different quantities

**Claimed** implicitly throughout the tables: a point estimate equal to the mean over
targets, paired with a cluster-bootstrap interval built from equal-weight cluster means.

**Why it was wrong.** With cluster sizes of 7, 6, 4, 3, 2, 2 and six singletons the two
quantities genuinely differ — for the Tanimoto-SVR comparison, -0.0228 over targets
against -0.0295 over clusters. Worse, because parts of the tables were regenerated at
different times with different code, **some rows carried size-weighted intervals and
others equal-weight ones**, making the table internally inconsistent.

**Found by** the independent audit. **Replaced by** a size-weighted cluster bootstrap whose
interval brackets the mean over targets, with the equal-weight variant retained as a
separate column, and by regenerating every affected table from the corrected code in one
pass. Conclusions did not change; RDKit descriptors remains non-significant under cluster
resampling under either weighting.

---

## H12. "The residual correction is statistically indistinguishable from doing nothing"

**Claimed** (2026-12-13), from a partial sweep covering 24 of 30 targets: delta -0.00057
with a cluster interval of [-0.0036, +0.0024].

**Superseded by the complete data.** With all 30 targets and three seeds, on the official
protocol the adaptive and heterogeneity-gated corrections are **statistically significant**:
-0.0034 ([-0.0059, -0.0011], 20/30 wins) and -0.0032 ([-0.0054, -0.0011], 19/30). The
direction of the correction is therefore the opposite of what was reported.

**But the practical reading is unchanged**, and this is why the earlier phrasing was
misleading rather than merely imprecise: the effect is **0.45%** of the baseline, an order
of magnitude below the 0.085 seed-to-seed spread of the same quantity, and it vanishes
under the scaffold protocol (-0.0006, interval spanning zero). The honest statement is
"statistically detectable, practically negligible, and protocol-dependent", not
"indistinguishable from nothing".

---

## H13. A stale local result directory silently replacing complete data

**Process error, caught during the audit follow-up.** An interrupted local run had left
`results_baselines_dev/` holding 6 of 30 targets. When the complete server snapshot was
linked into the project, the link was skipped because the directory already existed, and a
recomputation silently used the 6-target remnant — producing a representation table whose
"wins" column read 1 to 3 out of 30 instead of 7 to 23.

**Caught by** noticing that the win counts were impossible, not by any assertion.
**Fixed** by moving the remnant to `results_baselines_dev_STALE_local_6targets/` and
linking the snapshot. The lesson recorded for later runs: analysis entry points should
assert the expected number of cells rather than silently aggregating whatever is present.

---

## H14. Deleting staging directories of live workers

**Process error, mine, 2026-12-13.** Twice I ran
`find results_frozen_20261213 -maxdepth 2 -name '.stage-*' -exec rm -rf {} +` to clear
staging directories I believed were orphaned by the previous session's cut-off. The
second time, the previous session's workers were in fact alive and writing into exactly
those directories: my earlier liveness check had looked for `experiment.py --targets`,
while the frozen run uses `src/activity_cliff/experiments/run_frozen.py`.

**Damage:** eleven frozen cells failed with `FileNotFoundError` — five in the
fingerprint family, four in difficulty, two in baselines, mostly scaffold-protocol
cells. No result was corrupted, because `src/activity_cliff/experiments/run_frozen.py` validates each cell before
renaming it into place and the destroyed work was all inside temporary staging
directories. The failed cells simply do not exist.

**Recovery:** a sweep invocation of `src/activity_cliff/experiments/run_frozen.py` per family redoes any absent cell,
which is exactly what the skip-if-present design provides. `scripts/sweep_missing_cells.py`
waits for the current shards to exit and then performs that sweep.

**Compounding error:** the monitoring command I had been using counted failures as
`tr -cd '{' | wc -c` over the failure JSONs. `src/activity_cliff/experiments/run_frozen.py` records failures as JSON
*arrays* of arrays, which contain no braces, so that counter reported zero throughout.
The live indicator is `grep -c '^FAILED'` over the shard logs; the JSON files are only
written when a shard finishes its loop.

**Lesson recorded:** never delete staging state without first establishing liveness by
the exact process name in use, and never let a monitoring check depend on an incidental
property of a file format.

---

## H15. A pre-registered method proposal, refuted by its own test

**Proposed and pre-registered** 2026-12-13 in `docs/protocols/PROTOCOL_FRONTIER.md`: a one-parameter
deviation-amplified predictor y_lambda = f + lambda (f - mu), with f the fitted model and
mu the similarity-weighted local mean. The argument was that since the cliff subset is
selected on the label, the residual should correlate with the model's deviation inside
that subset, so lambda*_cliff > 0 and the two subsets would want opposite amplification,
tracing a frontier.

**Refuted by the data.** On the frozen test predictions, 30 targets, three seeds:

| subset | lambda* = C/V | cluster interval |
|---|---|---|
| cliff | **+0.024** | [-0.139, +0.194] |
| non-cliff | **-0.307** | [-0.413, -0.249] |
| all | -0.204 | [-0.282, -0.149] |

P1 fails: lambda*_cliff is indistinguishable from zero, because C_cliff = -0.003, i.e.
**inside the cliff subset the model's departure from its neighbourhood is uncorrelated
with the label's departure**. P2 fails: amplification raises cliff RMSE monotonically
(0.7781 at lambda = 0 to 0.8584 at lambda = 1), so there is no frontier in the predicted
direction. P3 holds trivially, since positive lambda now harms both subsets.

**Where the reasoning went wrong.** I conflated "selected for an extreme label" with
"selected for a label aligned with what the model already predicts". The cliff rule
selects on the label gap to *neighbours*, a quantity the representation cannot resolve
and therefore one the model has no signal about. Conditioning on it induces no
correlation with the model's own deviation, so there is nothing to amplify.

**What replaced it, and it is stronger.** An oracle upper bound. Fitting the best affine
combination a f + b mu + c **directly on the evaluated subset** — which no legitimate
method may do — gains only 4.01% of cliff RMSE on the official split and 6.56% on the
scaffold split, and gains almost exactly as much on the non-cliff subset (3.32% and
5.00%). The attainable gain is therefore not cliff-specific: it is ordinary
recalibration. **No post-hoc recombination of a global model and a local average has
cliff-specific leverage.** Improvement requires new information, which is consistent
with ACANet, whose learned representation dominates its own fingerprint baseline on both
subsets.

---

## H16. An explanation for the external reversal, also refuted

When the external transfer check appeared to reverse the similarity-scale finding, the
natural explanation was that a single congeneric series has a different similarity
structure from a pooled 30-target benchmark, so that similarity would correctly flag
cliff compounds externally.

**Refuted immediately.** The contrast has the *same* sign in both: cliff compounds are
more similar to their training set than non-cliff compounds both externally (+0.097) and
on the benchmark (+0.083). The reversal is not explained by similarity structure.

---

## H17. Reading a point estimate as a refutation

**Claimed, briefly, in the same session.** The external ENPP2 check showed
similarity-plus-residual scoring 7.2% worse than constant width on the Winkler interval
score, which I first reported as the pre-registered primary contrast having failed.

**Wrong, because the uncertainty was not computed.** The paired per-molecule bootstrap
gives +0.2474 with a 95% interval of **[-0.1752, +0.7462]**, which spans zero. The
interval is about 0.92 log units wide while the effect to be detected is about 0.21, so
43 test compounds cannot resolve it: the check is **underpowered, not negative**. The
pre-registered external protocol had anticipated this in writing.

**What the external check does establish**, at resolvable significance: the learned
difficulty model transfers badly (+2.601, [+1.798, +3.444], with mean interval width
ballooning from 2.45 on the benchmark to 5.64 externally), and `residual_only` is also
significantly worse off-distribution (+0.941, [+0.409, +1.556]). The fixed-form scales
differ within noise. So the benchmark conclusions are **not externally confirmed**, and
the one externally confirmed statement is a negative one about the learned model.

---

## H18. The cliff-fraction correlation presented as independent confirmation

**Claimed** 2026-12-13. The selection account predicts that the cliff/non-cliff ratio
falls as the cliff fraction rises, and this was confirmed on three sets of external
per-target numbers (r = -0.468, -0.516, -0.365, all p < 0.05). It was presented as
independent confirmation of the account.

**Weakened by our own control.** A stratification that uses **no labels at all** -- the
ratio of top-quartile to bottom-quartile error across neighbourhood label dispersion --
shows the same dependence on the cliff fraction, in fact slightly stronger
(r = -0.470, p = 0.0087). Since no conditioning on the evaluated label occurs there, the
correlation cannot be specific to label-conditioned selection. The plausible common cause
is target composition: a target with a more heterogeneous activity landscape has both more
cliff compounds and a smaller contrast between its easy and hard subsets.

**Replaced by** a weaker and accurate statement: the correlation is *consistent with* the
account and is not independent confirmation of it. What supports the account specifically
is the closed form and its quantitative fit against a measured degree distribution
(residual +0.032, correlation 0.761). The control was run as part of testing a replacement
metric and was not sought in order to weaken our own claim, which is why it is recorded
here rather than quietly dropped.

---

## H19. Comparing a quartile contrast against a 36/64 split

**Claimed** 2026-12-13. The label-free dispersion stratification separates difficulty
better than the cliff label, evidenced by a top-to-bottom quartile spread of 1.76x against
the cliff/non-cliff ratio of 1.21x.

**Not a fair comparison.** The quartile contrast pits the extreme 25% against the extreme
25% and discards the middle half; the cliff contrast pits a 36% subset against its own
complement. The two numbers are not commensurable, and the apparent margin was partly an
artefact of the contrast shape.

**Redone at matched subset size**, taking the hardest fraction by h to be exactly each
target's own cliff fraction: official 1.4611 [1.3709, 1.5509] against 1.2141
[1.1678, 1.2807], paired difference **+0.2471 [+0.1238, +0.3413]**; scaffold 1.2972
against 1.1797, difference +0.1175 [+0.0336, +0.1939]. **The conclusion survives and is
properly supported**, with the headline figure changed from 1.76x to 1.46x. The matched
comparison was run because it was asked for, and it could have gone the other way: a
label-conditioned subset might reasonably have separated error better, since it uses the
outcome.

---

## H20. NDSE presented without its closest prior work

**Claimed** 2026-12-13, implicitly, by describing a dispersion-stratified error readout as
the project's constructive contribution without having searched for prior art on
per-molecule difficulty stratification.

**Prior art exists and is close.** Hu et al. (arXiv:2605.17265, May 2026) already define a
molecule-level cliff severity, bin the test set into quartiles and report Q4/Q1 on QM9 and
three physicochemical datasets. Guha and Van Drie's SALI scores pairs; Peltason and
Bajorath's SARI and the MODI/RMODI indices summarise a dataset's landscape; Sheridan
showed in 2004 that training-set similarity discriminates accuracy. The *reporting
structure* is therefore not ours.

**What survived as new**, as stated at the time: their severity uses the evaluated molecule's
own label (their pair term is |y_i - y_j| over edges including test molecules, and their own
Section 5.1 maximises s_ij |y_i - y_j| with the test label inside), while they assert that
no test information enters — a contradiction their paper does not address, which means
their error/severity correlation is partly built in. Our statistic is label-free by
construction, and no prior work compares a label-free against a label-conditioned axis at
matched subset size. That comparison is the contribution; the quartile idea is not.

> **Superseded in part by H25, 2026-12-13.** Two claims in the paragraph above do not hold once
> the primary sources are read. The charge of self-contradiction against Hu et al. is
> **withdrawn**: their sentence concerns the *reference pool* being training-side only, which
> their construction honours, and they state plainly that construction uses ground-truth labels
> offline. Their severity *is* conditioned on the evaluated label — that part stands, and it is
> the part worth keeping. And "our statistic is label-free by construction" is not a point of
> novelty: Harish (Research Square `rs-10071162/v1`, 9 July 2026) published the same
> construction on these same 30 targets five months earlier. Only the matched-size comparison
> survives as new.

---

## H21. Eight frozen cells computed in a different library environment

**Not claimed, but silently carried.** `src/activity_cliff/experiments/run_frozen.py` may reuse a pilot cell instead of
recomputing it, and before doing so it checks that the benchmark file hash matches and that
the split is identical. It does **not** check library versions. Eight `fingerprint` cells
(CHEMBL234_Ki, CHEMBL244_Ki, CHEMBL2835_Ki, CHEMBL287_Ki, both protocols, seed 42) were
reused from a pilot run made under scikit-learn 1.10.0, while the other 172 used the pinned
1.9.0. The reuse was recorded in a `reused_pilot.txt` beside each one, so the trail existed,
but nothing in the pipeline compared environments and nothing in the reports mentioned it.

**Found** by auditing provenance across all 548 audit files rather than trusting the cell
count, after the sweep reported the evaluation complete. The giveaway was a version
histogram: 532 cells at one version, 8 at another, 8 with none (the withdrawn graph family).

**Repaired.** All eight were recomputed in the pinned environment and the originals
quarantined under `quarantine_pilot_sklearn1100/`. The version change
moves the cliff/non-cliff ratio by at most 0.0197 in any single cell, mean signed shift
-0.0002, against a seed-to-seed spread of 0.085, so no aggregate in this project ever
depended on it. The defect was immaterial; carrying it undocumented would not have been.

---

## H22. The residual correction transfers negatively to held-out test data

**Claimed**, as the project's pre-registered constructive contribution: a cross-fitted,
heterogeneity-gated residual correction improves cliff-subset error. On the development
partition it did, significantly if negligibly: -0.0034 [-0.0059, -0.0011] on the official
protocol, 20/30 targets, which is 0.45% of a 0.7631 baseline.

**Refuted on the frozen test partition.** Carrying the validation-selected hyperparameters
to the held-out partition (180/180 cells), the same corrections are **significantly worse**
than the model they correct: Residual-adaptive +0.0044 [+0.0018, +0.0079],
Residual-heterogeneity +0.0048 [+0.0019, +0.0085]. The sign reverses and both intervals
exclude zero. On the scaffold protocol the test differences span zero.

Two further results from the same table point the same way. A fixed SVR with no per-target
selection beats the validation-selected global model on test (-0.0042 [-0.0076, -0.0021]),
so the **selection procedure itself overfits** the validation partition. And the
representation sweep's test arm agrees with its development arm, so the negative transfer
is specific to the correction, not a general property of this evaluation.

**What this costs.** The constructive point-prediction contribution is gone, and the earlier
framing of H12 — "statistically significant but practically negligible" — understated the
problem, because it was a development result being read as if it would hold out. The
remaining constructive contribution is the label-free stratification (H19, H20), which was
measured on the frozen test partition from the start.

---

## H23. The ratio band was quoted from six predictors and is wider than that

**Claimed:** the cliff/non-cliff ratio lands in a band of 1.21 to 1.26, taken as evidence
that it is a property of the benchmark rather than the model.

**Measured across 22 predictors on the frozen test partition**, the band is 1.1297
(Local-KRR) to 1.2973 (1-nearest-neighbour) on the official protocol, and 1.0770 to 1.1985
on the scaffold one. The six-predictor band was real but unrepresentatively tight; the
11 fingerprint-family methods alone span 1.2142 to 1.2973.

**The conclusion stands in weakened form.** A spread of 0.17 across predictors whose cliff
RMSE differs by far more still defeats the use of this ratio as a measure of a model's cliff
competence. It does not support a claim that all models are equivalent, and the extremes
resist explanation: the lowest and the highest ratio both belong to local predictors, so
locality does not order the band. No mechanism is offered, and the claim is now stated as
*largely, not wholly, insensitive to the predictor*.

---

## H24. "No test label enters at any point, sizing included" was false

**Claimed** (`docs/protocols/PROTOCOL_NDSE.md` section 7.1, `PROVENANCE.md`, `FINDINGS.md` section 10.2):
the prospective NDSE arm sizes each target's hard subset from the cliff fraction among the
target's **non-test** molecules, and therefore uses no test label at any point.

**The claim ignored how the published cliff label is built.** The upstream rule labels a
molecule a cliff compound when *any* molecule in the whole dataset forms a cliff pair with
it, and that partner may sit in the test partition. A non-test molecule's published label
can therefore be switched on by a test compound's potency, so the mean of that column over
non-test molecules is a function of test activities. `LEAKAGE_AUDIT.md` section F had already
recorded the general fact; the prospective arm was written as if it did not apply.

**Measured** (`src/activity_cliff/audit/audit_cliff_label_leakage.py`, which first reproduces the upstream rule at
0.99991 agreement, 5 mismatching molecules in 48 714, then re-evaluates it with the test
partition removed from both sides of every pair; `audit/final_independent/`):

| quantity | value |
|---|---|
| non-test cliff fraction, published labels | 0.3585 |
| non-test cliff fraction, labels restricted to the non-test subset | **0.3288** |
| mean bias of the published fraction | **+0.0296**, 8.3% of the cliff subset |
| non-test molecules whose label only a test partner supports | **2.97%** (max 7.69% in a cell) |
| molecule-cell instances affected | 7 137 of 180 cells |

The size of the leak is independently corroborated: Alamri et al. (*Int. J. Mol. Sci.* 2026,
27, 10230) recompute MoleculeACE cliff labels inside the training partition for their own
model selection and withdraw 1 267 of 13 064 training cliff labels, that is 9.7%, against
our 8.3%.

**Repaired, and the conclusion survives.** The arm was recomputed with labels restricted to
the non-test subset, and separately at four fractions fixed a priori, which depend on no
label whatever. Every variant reproduces the result (frozen test partition, 180/180 cells,
cluster bootstrap over 12 shared-molecule clusters,
`results/frozen_test/ndse_sizing_sensitivity.csv`):

| sizing of the hard subset | leakage | official | scaffold |
|---|---|---|---|
| observed cliff fraction (matched arm) | direct | +0.2582 [+0.1207, +0.3669] | +0.1524 [+0.0919, +0.2073] |
| published non-test fraction (the old "prospective" arm) | indirect | +0.2570 [+0.1232, +0.3614] | +0.1698 [+0.1154, +0.2175] |
| **non-test fraction, restricted labels** | **none** | **+0.2617 [+0.1305, +0.3695]** | **+0.1603 [+0.1003, +0.2125]** |
| fixed 0.20 | none | +0.2601 [+0.1152, +0.3718] | +0.1691 [+0.1237, +0.2073] |
| fixed 0.25 | none | +0.2699 [+0.1135, +0.3988] | +0.1609 [+0.1105, +0.2054] |
| fixed 0.3333 | none | +0.2666 [+0.1176, +0.3984] | +0.1713 [+0.1237, +0.2154] |
| fixed 0.50 | none | +0.2858 [+0.1317, +0.4323] | +0.2028 [+0.1530, +0.2525] |

**What changes.** The wording, not the finding. `prospective` is now reported as two arms,
`prospective_published` (flagged `indirect`) and `prospective_restricted` (flagged `none`),
and the restricted arm is the one to quote. The external ADMET arm gained the same treatment
and also holds: +0.3583 [+0.1351, +0.5255], 4 of 4 datasets in the same direction, against
+0.3256 matched.

---

## H25. The label-free statistic is prior art, and NDSE is not the best member of its family

Two findings of the final independent audit, both of which narrow what may be claimed for
the constructive half of the project. Neither affects a number; both affect the framing.

**(a) The statistic was published five months earlier, on this benchmark.** K. Harish,
"Local structure-activity landscape roughness detects the activity-cliff failure mode that
standard QSAR reliability methods miss", Research Square `rs-10071162/v1`, posted 9 July
2026, defines *neighbourhood activity dispersion* `D(i) = std{y_j : j in N_k(i)}` over a test
compound's nearest **training** compounds, states explicitly that it is "computable before
any assay of the query", and evaluates it on the same 30 MoleculeACE targets. Several of our
results replicate his:

| our result | his |
|---|---|
| local dispersion ranks error at rho = 0.284 [0.246, 0.297] | median rho = 0.28 over 30 targets |
| similarity-based filters *retain* cliff compounds, up to -11.9 pp | AD flags cliffs at ROC-AUC 0.35, "actively inverted" |
| ensemble spread does not concentrate cliffs (-0.9 pp, n.s.) | ensemble variance at chance for cliffs (0.51) |
| dispersion-scaled conformal intervals beat similarity-scaled ones on cliff coverage | roughness-conditioned Mondrian intervals restore cliff coverage; AD worst |
| graph models lose to fingerprints, and not because of cliffs | GIN deficit largest in the *smoothest* quartile |

This is independent replication, which has value, but it is not priority. The project must
cite him and drop any claim that a label-free neighbourhood statistic, or its behaviour
relative to the applicability domain, is new here.

**(b) Dispersion is not the best label-free axis for separating error.** Every prospective
signal the project already computes was given the identical group size, the identical
predictions and the identical leakage-free sizing, and compared head to head with
multiplicity control over the family of 16 (`src/activity_cliff/audit/audit_ndse_signals.py`,
`results/frozen_test/ndse_signal_comparison.csv`, Holm and Benjamini-Hochberg):

| signal, official protocol | hard/easy ratio | vs cliff label | NDSE minus signal |
|---|---|---|---|
| random-forest ensemble variance | **1.5086** | +0.2944, p_holm < 0.0001 | **-0.0327** [-0.0939, +0.0355] |
| local dispersion k = 16 (NDSE) | 1.4759 | +0.2617, p_holm < 0.0001 | 0 |
| local dispersion k = 50 | 1.4556 | +0.2414, p_holm 0.006 | +0.0203 |
| nearest-neighbour similarity | 1.4342 | +0.2200, p_holm 0.032 | +0.0417 [-0.0171, +0.1103] |
| learned error model | 1.3572 | +0.1430, p_holm 0.041 | +0.1187, p_holm < 0.0001 |
| oracle `abs(y - local mean)` | 2.6563 | +1.4420 | -1.1803 |

Ensemble variance, a textbook reliability estimator, separates error nominally *better* than
NDSE on both protocols, and the difference is not resolvable after multiplicity control
(p_holm 0.70 official, 0.18 scaffold). Nearest-neighbour similarity is indistinguishable
from NDSE. Ten of sixteen label-free signals beat the cliff label after Holm correction on
the official protocol.

There is no contradiction with (a): Harish measures *detection of the cliff label*, at which
variance is at chance, while this measures *separation of error*, at which variance is
excellent. The two answers are consistent, and they point at the same conclusion from
opposite sides — the cliff label and prediction error are not the same target.

**What this costs.** The surviving claim is narrower and must be stated as the comparison,
not the statistic: *at matched subset size, difficulty axes that never see the evaluated label
separate error significantly better than the benchmark's label-conditioned cliff subset — ten
of the sixteen tested do so after Holm correction, including standard uncertainty estimators;
the remaining six point the same way but are not resolvable.* The claim "NDSE is a better
difficulty signal" is withdrawn. The claim "the cliff subset is a poor stratification of error"
is strengthened, because it now loses to several members of a family rather than to one bespoke
statistic.

---

## H26. The external ADMET arm had no saved code, and one secondary endpoint was not reported

**Found.** `report/table_ndse_external_admet.csv`, cited in `FINDINGS.md` section 10.2 for
the external endpoint +0.3256 [+0.1404, +0.4387], was produced by a script that was never
written to the repository. No file under version control regenerated it, which contradicts
the project's own reproducibility claim that every number is traceable to code and a CSV.

**Repaired.** `src/activity_cliff/analysis/external_ndse_readout.py` recomputes the read-out from the stored
`results_external_admet/*/official/42/per_molecule.csv` artefacts and asserts agreement with
the published table at `rtol = 1e-9` on all four datasets. It reproduces exactly.

**Also found.** The pre-registered **secondary** endpoint of `docs/protocols/PROTOCOL_NDSE.md` section 5,
monotonicity of error across h quartiles per dataset, was computed but never reported. It
**fails on all four external datasets** (0 of 4 monotone). On the benchmark the corresponding
pre-registered **primary** claim N1 holds on the frozen test partition, on both protocols:
macro RMSE 0.4994 / 0.6097 / 0.7096 / 0.8840 across quartiles on official (Q4/Q1 = 1.770,
23 of 30 targets monotone) and 0.6122 / 0.7381 / 0.8362 / 0.9620 on scaffold (1.571, 22 of 30).
Both are now in `results/frozen_test/ndse_quartile_monotonicity.csv` and reported.
