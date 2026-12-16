# What is ours, what is someone else's, what failed, and what is not supported

> **Four claims in this file were revised by the extension study.** They are corrected in place
> below and listed here so a reader meets them before the detail.
>
> 1. **The official test partition is not strictly held out.** Descriptive statistics of it were
>    inspected before two design decisions, and three robustness analyses were specified after it
>    had been read. It is the benchmark's own test split, used once for the frozen evaluation, and
>    it is called the **frozen evaluation partition** here rather than held-out. §4 item 10 has the
>    detail; the manuscript carries the same qualification.
> 2. **The closed form is not externally validated at target level.** On 19 targets new to this
>    project the per-target correlation falls from **+0.761 to +0.114** (p = 0.64) in the same
>    Pearson form, and the apparently exact pooled agreement is a cancellation between strata
>    (+0.115 on the shared targets against −0.111 on the structurally disjoint ones). What
>    survives is the *level* of the ratio, which is all the selection argument needs.
>    See `EXTENSION_RESULTS.md` §E3.
> 3. **"Ten of sixteen signals" is specific to MoleculeACE.** On the independent panel **0 of 16**
>    survive Holm correction on the official protocol and 7 of 16 on scaffold, although the
>    ranking of the signals transfers (Spearman 0.72). Quote the primary axis and the transfer,
>    not the count.
> 4. **Screening results now cover a native predictor–uncertainty pair and probability ranking.**
>    With point predictions and uncertainty from the same random forest the conclusion is
>    unchanged, and ranking by an estimate of P(Y ≥ t | x) is well calibrated yet does not beat
>    ranking by predicted potency. See `EXTENSION_RESULTS.md` §reviewer.

Four lists, kept strictly apart. The division is the point of this file: a claim may appear in
exactly one of them, and every entry carries the partition it was measured on, how many cells
it rests on, and the file it can be checked against.

Citation keys refer to `references.bib`. Partition names follow `docs/reports/PROVENANCE.md`:
**fit** (70% of the official training partition), **validation** (15%), **calibration** (15%),
**test** (the benchmark's own test split). The frozen evaluation is 540 cells —
3 families × 30 targets × 2 protocols × 3 seeds — run once, after the protocol was written.
Descriptive statistics of the test partition had been inspected before two earlier design
decisions, which §4 item 10 records; "run once" refers to the evaluation itself, not to the
project's whole contact with the partition.

---

## 1. Original contributions

Claims for which a deliberate search of the primary literature found no prior art. Each is
stated at the strength the evidence supports, not above it.

### O1. The cliff/non-cliff error ratio compresses predictor differences and orders predictors unstably

*Frozen test partition, 22 predictor configurations, 30 targets, 3 seeds, both protocols.*
`results/frozen_test/table_frozen_ratios.csv`,
`results/frozen_test/table_ratio_predictor_spread.csv`,
`results/frozen_test/table_ratio_paired_predictors.csv`

Across the 22 predictor configurations, cliff RMSE itself spans **0.7739 to 1.0141** on the
official protocol, a relative range of **31.0%**, while the ratio built from it spans only
**1.1297 (Local-KRR) to 1.2973 (1-nearest-neighbour)**, a relative range of **14.8%**. On the
scaffold protocol the two figures are 26.3% and 11.3% (band **1.0770 to 1.1985**). Taking the
ratio therefore discards roughly half the relative variation present in its own numerator.

Two further measurements say what kind of quantity the ratio is. Ranking the 22 configurations
by cliff RMSE transfers between the protocols almost perfectly (**Spearman +0.951**,
p = 1.1 × 10⁻¹¹); ranking them by the ratio transfers weakly (**+0.454**, p = 0.034). And the
compression is **not** invariance: a paired per-target comparison between a tuned
Tanimoto-kernel SVR and a crude similarity-weighted average of 16 training labels gives
**−0.0318, cluster interval [−0.0533, −0.0159]** on the official protocol — resolvable — while
the same comparison on the scaffold protocol gives **+0.0258, [−0.0154, +0.0664]**, reversing
sign and losing resolution. Three implementations this project did not produce fall inside the
band: GraphCliff from released checkpoints (1.2620) and retrained (1.2493)
[kim2026graphcliff], and ACANet's released per-target results (1.2478) [cui2026acanet].

**Stated as:** *the ratio is a compressed and protocol-dependent summary of a predictor.* It is
**not** claimed to be independent of the model — it demonstrably is not — nor that all models
are equivalent; [cui2026acanet] dominates its own fingerprint baseline on both subsets, so
architecture does improve absolute error. What the measurements do establish is that the ratio
carries about half the relative signal of the quantity it is derived from and induces an
ordering that does not survive a change of protocol, which is weak ground for ranking
architectures. The extremes also resist explanation: the lowest ratio on both protocols and the
highest on the official protocol both belong to local predictors, so locality does not order
the band, and no mechanism is offered for the spread.

**Correction.** An earlier version of this entry quoted a paired difference of −0.0037
[−0.0444, +0.0237] for the SVR-against-local-average comparison and described the two as
statistically indistinguishable. That figure was measured on the **validation** partition and
was mislabelled as a frozen-test result; the held-out values are those above. The direction of
the overall claim is unchanged, but the held-out data resolve the comparison rather than
leaving it open.

**Prior art checked and not found.** [alamri2026] benchmarks 33 targets and compares cliff RMSE
against *global* RMSE, never reconstructing a non-cliff RMSE, so it reports no ratio at all.
[vantilborg2022] defines the metric; [kim2026graphcliff] and [cui2026acanet] report cliff RMSE
per method without examining invariance.

### O2. A closed-form account of subset-error inflation under conditioning, predicted without fitting the ratio

*Calibration partition plus a degree distribution measured from the structures, 30/30 targets.*
`results/descriptive/dev_degree_null.csv`, derivation in `DERIVATIONS.md` §1–§3.

With the regression function locally constant over a similar pair and `e ~ N(0, σ²)`,
conditioning a molecule's membership on `|e_i − e_j| > τ` gives
`E[e_i² | cliff] = σ²(1 + Q/2)` with `Q = a φ(a)/(1 − Φ(a))`, `a = τ/(σ√2)`, and hence
`RMSE_cliff / RMSE_noncliff = sqrt[(1 + Q/2)(1 − p) / (1 − p(1 + Q/2))]`, `p = 2(1 − Φ(a))`.
Both expressions were re-derived independently during the audit and are correct.

The consensus-graph degree of every molecule is then **measured** from the structures under the
benchmark's own three-channel rule (mean 5.27 neighbours, median 3, 22% isolated), and the
selection moments are integrated by Gauss–Legendre quadrature over that distribution. Two
scalars are calibrated per target: the noise level is pinned by that target's own cliff
fraction, and the model-error variance follows from its observed mean squared error. The ratio
is therefore predicted **without being fitted to the ratio**, which is the claim; it is not
free of all calibration: **1.2733 predicted against 1.2411 observed**,
signed residual **+0.0322**, correlation with the per-target observed ratio **+0.761**
(p < 0.0001), implied noise median **0.525** log units against **0.514** measured directly from
ChEMBL replicate pairs on the same targets [kramer2012].

> **Revised.** On 19 independent targets the same account gives a signed residual of +0.0086 but
> a per-target Pearson correlation of only **+0.114** (p = 0.64); on these 30 targets the 0.761 is
> carried by one distant target, its Spearman being 0.396. The account reproduces the *level* of
> the ratio on new data and does not predict which targets have high ratios. The selection
> argument needs only the level, so the conclusion stands and the external-validation wording
> does not.

**Stated as:** *a sufficient account that the metric cannot distinguish from the alternatives.*
It is **not** established that selection is the actual mechanism, that it is the only one, or
that any share of the gap is attributable to it. See §4 for why.

### O3. A bound on post-hoc affine recombination of a global and a local predictor

*Frozen test partition, 90/90 cells per protocol.* `tables/table_frontier_statistics_*.csv`,
derivation in `DERIVATIONS.md` §4.

For `y_λ = f + λ(f − μ)` with residual `r = y − f` and deviation `d = f − μ`,
`MSE_S(λ) = MSE_S(0) − 2λC_S + λ²V_S` and `λ*_S = C_S / V_S`. Measured inside the cliff subset,
`λ*` is **+0.024 [−0.139, +0.194]** (official) and **−0.288 [−0.408, −0.182]** (scaffold), with
`C_cliff ≈ −0.003`: the model's departure from its neighbourhood is uncorrelated with the label's
departure, so there is nothing to amplify. Widening to the best **affine** combination
`a f + b μ + c` fitted by an oracle **directly on the evaluated subset** — which no legitimate
method may do — gains 4.01% of cliff RMSE on official and 6.56% on scaffold, and gains almost
exactly as much on the non-cliff subset (3.32% and 5.00%). **The attainable gain is not
cliff-specific; it is ordinary recalibration.**

**Scope, stated narrowly and not to be widened.** This bounds affine recombinations of *these two
predictors* with oracle coefficients fitted on the evaluated subset. It does **not** bound
non-linear post-hoc corrections, corrections using additional inputs, per-molecule or per-stratum
coefficients, or anything learned during training. [hu2026cliffsplit] reduce the cliff-to-smooth
gap by up to 30% with a train-time reweighting, which is a published demonstration that the
narrow scope is the right scope.

### O4. At matched subset size, label-free difficulty axes separate error better than the benchmark's cliff subset

*Frozen test partition, 180/180 cells, both protocols.* `results/frozen_test/ndse_sizing_sensitivity.csv`,
`results/frozen_test/ndse_signal_comparison.csv`, `results/frozen_test/ndse_predictor_robustness.csv`,
`figures/fig_signal_comparison.*`.

**The comparison, not the statistic, is what is new here.** See §2 for the statistic's provenance.

Give a label-free difficulty signal exactly as many molecules as the cliff subset holds, score
the identical predictions, and contrast the hard subset's RMSE with its complement's. Against the
cliff/non-cliff ratio the paired difference is:

| sizing of the hard subset | depends on test labels | official | scaffold |
|---|---|---|---|
| observed cliff fraction | directly | +0.2582 [+0.1207, +0.3669] | +0.1524 [+0.0919, +0.2073] |
| published non-test fraction | indirectly | +0.2570 [+0.1232, +0.3614] | +0.1698 [+0.1154, +0.2175] |
| **non-test fraction, labels restricted to non-test** | **no** | **+0.2617 [+0.1305, +0.3695]** | **+0.1603 [+0.1003, +0.2125]** |
| fixed 0.20 / 0.25 / 1/3 / 0.50 | no | +0.2601 to +0.2858 | +0.1609 to +0.2028 |

Every interval excludes zero. Robustness, all on the frozen test partition:

* **Across signals.** Sixteen label-free signals given the identical group size, predictions and
  leakage-free sizing, with Holm and Benjamini–Hochberg correction over the family:
  **10 of 16 beat the cliff label after Holm correction** (13 of 16 under BH) on each protocol.
  The remaining six point the same way but are not resolvable. **This count is specific to
  MoleculeACE**: on the independent panel, with 19 targets in 10 clusters, 0 of 16 survive Holm
  on the official protocol and 7 of 16 on scaffold, while the ranking of the signals transfers at
  Spearman 0.72. The count is power-limited; the primary axis result and the ranking transfer are
  what generalise.
* **Across predictors.** The contrast was recomputed for all 11 fingerprint-family predictors:
  **22 of 22** predictor–protocol readouts positive, **22 of 22** intervals excluding zero, from
  +0.078 to +0.358. The advantage is largest for the crudest predictors.
* **Across property domains.** On four ADMET regression sets sharing no target or assay with the
  benchmark [fralish2023deepdelta, shen2026mpcd], the same endpoint under leakage-free sizing is
  **+0.3583 [+0.1351, +0.5255]**, 4 of 4 in the same direction.
* **Monotonicity (pre-registered claim N1) holds on the frozen evaluation partition**: macro RMSE across h
  quartiles 0.4994 / 0.6097 / 0.7096 / 0.8840 on official (Q4/Q1 = 1.770, 23 of 30 targets
  individually monotone) and 0.6122 / 0.7381 / 0.8362 / 0.9620 on scaffold (1.571, 22 of 30).
* Only **42.3%** of cliff compounds fall inside the h-hard subset on official (39.1% scaffold):
  the two subsets are substantially different molecules.

**Stated as:** *the benchmark's label-conditioned cliff subset is a worse stratification of
prediction error than most label-free alternatives, including two textbook uncertainty
estimators.* Not as a proposal of a new metric. An oracle that reads the evaluated label reaches
a ratio of 2.66, so the best label-free axis recovers about 29% of the attainable excess
separation: the headroom is large and unexplained.

**Prior art checked.** [harish2026roughness] compares label-free signals on their ability to
*detect the cliff label*; [hu2026cliffsplit] bin a label-conditioned severity into quartiles;
[guha2008sali] is pair-level and label-conditioned; [peltason2007sari, golbraikh2014modi,
luqueruiz2018rmodi, aldeghi2022rogi, graff2023roughness] are dataset-level. No work puts a
label-free axis and a label-conditioned subset on the same footing at matched group size.

### O5. Service measurements

*Whole dataset, descriptive, 30/30 targets, independently re-derived at 1e-12.*
`results/descriptive/table_collision_taxonomy.csv`, `results/descriptive/table_representation_floors.csv`

* **An attainable RMSE floor from molecule-level representation collisions**, with a three-way
  decomposition into hashing (5 groups, none harmful), binarisation (229 groups) and genuine
  representation limits (74). For the configuration in use the floor is **0.0046** on the cliff
  subset against an observed cliff RMSE near 0.78, with **26 of 30 targets at exactly zero**.
  Widening 2048 to 8192 bits moves the floor from 0.0080 to 0.0074 and removes no harmful group:
  **folding is irrelevant; the lever is counts and radius.** This is a *molecule-level*
  measurement, which is a different quantity from the *bit-level* rates of [li2026collisionfree].
* **The upstream metadata table is stale**: it matches the pre-correction release exactly on all
  30 targets and disagrees with the corrected data on **28 of 30** cliff counts, by up to +183.
* **The published cliff labels reproduce at 0.9999** (5 mismatching molecules in 48 714) once two
  implementation details are matched: `MakeScaffoldGeneric` applies to the whole molecule, and
  NumPy's `+` on boolean arrays is logical OR, so the upstream `sim == 1` means "at least one of
  three measures". **There is no upstream bug.**
* **Targets are not independent**: 103 pairs share molecules, one pair shares 1 979 (76% of the
  smaller set), and at a 0.10 sharing threshold the 30 targets form **12 clusters**. Any
  across-target interval that assumes independence overstates its precision.

---

## 2. Replications of previous work

Results this project obtained independently that the literature already contains. They are
evidence of reproducibility, not of priority, and must be cited as replications.

### R1. The label-free neighbourhood-dispersion statistic and its behaviour — [harish2026roughness]

**This is the most important entry in this file.** K. Harish, Research Square
`rs-10071162/v1`, posted **9 July 2026**, on the **same 30 MoleculeACE targets** with the
benchmark's own cliff annotations and splits, defines the activity-free neighbourhood dispersion
`D(i) = std{y_j : j ∈ N_k(i)}` over a test compound's nearest **training** compounds and states
that it is computable before any assay of the query. Five of this project's results replicate his:

| this project | [harish2026roughness] |
|---|---|
| local dispersion ranks error at Spearman 0.284 [0.246, 0.297] | median 0.28 over 30 targets; 0.23 after controlling for the applicability domain |
| similarity filters *retain* cliff compounds, −8.7 to −11.9 pp | the distance-based applicability domain flags cliffs at ROC-AUC **0.35**, inverted |
| random-forest ensemble spread does not concentrate cliffs (−0.9 pp, n.s.) | ensemble variance at chance on cliffs (0.51) |
| dispersion-scaled conformal intervals beat similarity-scaled ones on cliff coverage | roughness-conditioned Mondrian intervals lift cliff coverage to 89.5% against 82.0% for the applicability domain |
| graph models lose to fingerprints, and not because of cliffs | the GIN deficit is largest in the *smoothest* quartile |

**The statistic used in O4 is his.** This project's `h(x)` is the similarity-weighted version of
the same construction, and is cited as prior work wherever it appears. What this project adds is
the matched-size comparison of §1, O4.

### R2. The cliff-label leak across the train/test split — [alamri2026]

The benchmark computes cliff membership over the complete dataset before the split is drawn, so a
non-test molecule can owe its cliff label to a test partner. This project measured the size of the
leak (2.97% of non-test molecules, a +0.0296 inflation of the non-test cliff fraction, 7 137
molecule-cell instances over 180 cells). [alamri2026] report the same property and withdraw
**1 267 of 13 064** training cliff labels — 9.7% — when they recompute them inside the training
partition, against this project's 8.3%. **The finding is theirs; the measurement here is a
corroboration.**

### R3. Cliff compounds lie closer to the training set than non-cliff compounds — [alamri2026]

Mean nearest-neighbour similarity **0.807 against 0.694** (p = 9.3 × 10⁻¹⁰), and the conclusion
that an applicability-domain filter cannot anticipate cliffs. Obtained here independently as the
signal-enrichment result (similarity filters move cliff compounds the wrong way by up to 11.9
percentage points).

### R4. Fingerprints match or beat graph networks on this benchmark

[vantilborg2022] establish it; [kim2026graphcliff] state it explicitly; [harish2026roughness]
confirms it and locates the deficit in smooth regions. Reproduced here with GIN/GINE/MPNN on the
project's own partitions (validation, 30/30 targets, 3 initialisation seeds).

### R5. Count fingerprints carry information binary ones lose

[huber2026counts, li2026collisionfree]. Confirmed here by a different route: count fingerprints
remove about three quarters of molecule-level collisions, and are the one representation whose
paired cliff-RMSE interval crosses zero on both the development and the frozen test partition.

### R6. Cliff identity depends on the representation and the metric

Conceptual priority is [dabrowski2026geometry]. This project's contribution on this point is only
a negative refinement: re-deriving the cliff subset inside the model's own fingerprint space,
with the threshold calibrated per target to match the number of similar pairs, leaves the measured
gap at **1.199 against 1.201**. The rule mischaracterises the subset's contents without changing
the metric.

### R7. Published Kᵢ reproducibility is roughly 0.3–0.5 log units — [kramer2012]

Measured here from ChEMBL replicate pairs on 17 of 30 targets (median 0.514, IQR 0.417–0.628),
inside their published range.

### R8. Published baselines reproduce

[kim2026graphcliff]'s released checkpoints give macro RMSE **0.6645** against a published 0.665
and cliff RMSE **0.7569** against 0.757; retraining with the authors' own script and defaults gives
0.7136 / 0.8073, about 7% worse, which the repository's own documentation explains.
[cui2026acanet]'s released per-target results give **0.6465** against a published 0.646.

---

## 3. Negative and refuted results

Reported in full. Every one of these was pre-registered or declared before it was computed, and
each is reported whatever it gave.

| # | hypothesis | outcome | evidence |
|---|---|---|---|
| N1 | representation collisions explain the cliff gap | **refuted**: floor 0.0046 against an observed 0.78; 26 of 30 targets at exactly zero | `results/descriptive/table_representation_floors.csv` |
| N2 | a richer representation repairs the gap | **refuted**: no representation beats the reference on the frozen test partition; only a *model* change does (SVR-Tanimoto, −0.0234 [−0.0336, −0.0161] official). Only impoverished representations are worse | `results/frozen_test/table_frozen_paired.csv` |
| N3 | a local residual correction improves cliff-subset error | **refuted on held-out data.** Development gain −0.0034 [−0.0059, −0.0011] (20/30 targets) **reverses to +0.0044 [+0.0018, +0.0079]** on the frozen test partition, both intervals excluding zero. The pre-registered constructive claim of the project | `results/frozen_test/table_frozen_paired.csv` |
| N4 | the per-target validation selection is worth its cost | **refuted**: a fixed SVR with no per-target selection *beats* the validation-selected global model on test, −0.0042 [−0.0076, −0.0021]. The selection procedure overfits | same |
| N5 | deviation amplification `y = f + λ(f − μ)` helps on cliffs | **refuted by its own pre-registered test**: `λ*_cliff` = +0.024 [−0.139, +0.194] official, significantly *negative* on scaffold | `tables/table_frontier_statistics_*.csv` |
| N6 | the label-free stratification escapes dependence on the cliff fraction (pre-registered N4) | **failed**: r = −0.470 (p = 0.0087), slightly *stronger* than the cliff ratio's −0.364. The dependence is a property of target composition, not of label conditioning | `docs/reports/FINDINGS.md` §10.2 |
| N7 | the cross-target cliff-fraction correlation confirms label-conditioned selection *specifically* | **withdrawn**: a stratification using no labels at all reproduces it (r = −0.470 against −0.364). Consistent with the account, not specific to it | `docs/reports/RESEARCH_HISTORY.md` H18 |
| N8 | the learned difficulty model is a useful uncertainty signal | **rejected externally**: +2.601 [+1.798, +3.444] on the ENPP2 transfer, interval width ballooning 2.45 → 5.64; and it has the worst interval score of six scales on the benchmark | `docs/reports/FINDINGS.md` §8 |
| N9 | error is monotone across h quartiles on external data (pre-registered secondary endpoint) | **fails on 4 of 4** usable ADMET datasets, while holding on the benchmark | `results/external/table_ndse_external_admet_v2.csv` |
| N10 | the ENPP2 external transfer can resolve the benchmark finding | **cannot**: 43 test compounds, 5 cliff compounds, primary contrast +0.2474 [−0.1752, +0.7462] | `docs/reports/FINDINGS.md` §10.2 |
| N11 | the neighbourhood-dispersion statistic is the best label-free difficulty axis | **not supported**: random-forest ensemble variance separates error nominally better on both protocols (1.5086 against 1.4759 official), with the difference unresolvable after multiplicity control; nearest-neighbour similarity is indistinguishable | `results/frozen_test/ndse_signal_comparison.csv` |
| N12 | per-target label noise can be inferred from the cliff metric | **not supported**: inferred against measured per target, r = 0.169, p = 0.52 (Spearman 0.130). The aggregate agreement (0.519 against 0.514) is a one-number coincidence | `docs/reports/FINDINGS.md` §6 |

Twelve further claims were made and withdrawn during the study for methodological reasons; all 26
corrections are recorded with their reasons in `docs/reports/RESEARCH_HISTORY.md`.

---

## 4. Limitations

Stated as limitations, not as caveats to be minimised.

**On the theory (O2).**
1. It is a **sufficient** account, never a demonstrated cause. Competing accounts are not
   excluded, and no causal share of the gap may be quoted.
2. It is **not robust to the noise distribution**: under heavy-tailed noise the cross-target
   correlation collapses from 0.761 to 0.053 and the predicted ratio inflates to 1.83.
3. The **per-target** noise inference does not validate (N12), so the aggregate agreement is not
   evidence of a per-target mechanism.
4. The cross-target correlation the theory predicts is reproduced by a stratification with no
   label conditioning (N7), so it is consistent with the account rather than specific to it.
5. Assumptions, all stated in `DERIVATIONS.md` §2: the regression function is locally constant
   over a cliff pair; the noise is Gaussian and independent across molecules; the predictor is
   unbiased for the local mean; and errors at different degrees are treated as independent in
   the quadrature.

**On the comparison (O4).**
6. **The statistic is not ours** (R1), and a textbook uncertainty estimator matches it (N11).
7. The **headroom is large and unexplained**: oracle 2.66 against 1.48 for the best label-free
   axis.
8. The external arm is **underpowered and partly selected**: four datasets, chosen because six of
   the ten declared sets were degenerate under the tenfold-gap rule — itself a limitation of the
   cliff formalism worth reporting.
9. The sizing-sensitivity, signal-comparison and predictor-robustness analyses were **specified
   after the test partition had been read**, so they are post-hoc robustness checks of an
   already-reported direction, not pre-registered endpoints. They were run once, with the signal
   set, orientations and fixed fractions fixed in the script before execution, and every outcome
   is reported including N11.

**On the evaluation as a whole.**
10. **Two pivotal research decisions were made after looking at test-partition descriptive
    statistics** (`docs/reports/LEAKAGE_AUDIT.md` §C). No later analysis removes this. The only mitigation
    that can honestly be offered is that the frozen evaluation, run afterwards, changed two
    results and both went *against* the project's prior expectation (N3 and the ratio band).
11. **The scaffold protocol repartitions the whole dataset**, so its test set holds official-train
    molecules and its fitting set holds official-test molecules. It is internally leakage-free but
    is a **stress test**, not an independent confirmation.
12. **Absolute errors are not comparable to published ones**: this project fits on 70% of the
    official training partition (validation and calibration are carved out of it) against 90–100%
    elsewhere. [kim2026graphcliff] additionally stratifies its validation split on the cliff
    label, which this protocol deliberately avoids.
13. **The graph family has no frozen test read-out** (8 of 180 cells, deliberately withdrawn
    before any frozen result was inspected). The test-partition graph comparison exists only
    through [kim2026graphcliff] and [cui2026acanet], under their protocols.
14. **No prospective or decision-level validation.** Nothing here shows that any recommendation
    changes a real selection outcome. The closest is selective prediction: discarding the hardest
    half by local dispersion lowers mean absolute error by 16.3% and raises the cliff share of the
    discarded set by 5.1 points on a 35.5% base. Both are modest; the second is about one cliff
    compound in twenty.
15. **A single benchmark.** Thirty targets from one curation effort, one cliff rule, one potency
    convention. The ADMET arm is a different property domain but the same formal cliff rule.

---

## 5. One-line summary of the division

**Ours:** the compression and protocol-instability of the ratio (O1), the closed form and its
prediction from measured degrees (O2), the
affine bound (O3), the matched-size comparison and its robustness (O4), the collision floor and
the data-audit findings (O5).
**Not ours:** the label-free dispersion statistic and its behaviour against the applicability
domain (R1), the cliff-label leak (R2), the proximity of cliff compounds to the training set (R3).
**Failed:** every attempt to improve cliff-subset prediction (N1–N5), two pre-registered endpoints
(N6, N9), and the claim that the dispersion statistic is the best of its family (N11).
**Unresolved:** the mechanism behind the ratio's spread across predictors, the 29%-of-oracle
headroom, and whether any of this changes a real decision.
