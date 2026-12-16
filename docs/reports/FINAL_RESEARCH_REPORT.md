# What the activity-cliff metric of MoleculeACE measures

Final research report, 2026-12-13, recomputed after the frozen evaluation closed at
**540/540 cells** and revised the same day after an independent audit. It records the research
results; the manuscript is kept separately.

> **Read `FINAL_INDEPENDENT_AUDIT.md` before quoting anything from this report.** The audit
> confirmed the data, provenance and statistics, and changed two things that matter here.
> First, the prospective NDSE arm's group sizes were **not** free of test labels as claimed;
> recomputed with cliff labels restricted to the non-test subset the result stands at +0.2617
> [+0.1305, +0.3695] official and +0.1603 [+0.1003, +0.2125] scaffold (`RESEARCH_HISTORY.md`
> H24). Second, **the label-free statistic is prior art** — Harish, Research Square
> `rs-10071162/v1`, 9 July 2026, on these same 30 targets — and random-forest ensemble
> variance separates error at least as well, so the constructive claim is the *matched-size
> comparison*, never the statistic (H25).

Companion documents: `FINAL_INDEPENDENT_AUDIT.md` (the audit, and the recommended framing),
`PROVENANCE.md` (which partition every result came from, and how complete it is — read this
before quoting any number), `FINDINGS.md` (current conclusions), `RESEARCH_HISTORY.md`
(26 claims withdrawn or corrected, with reasons), `docs/protocols/PROTOCOL.md`, `docs/protocols/PROTOCOL_FRONTIER.md`,
`docs/protocols/PROTOCOL_NDSE.md` (pre-registrations), `LEAKAGE_AUDIT.md`, `LITERATURE_REVIEW.md`,
`REVIEW_ASSESSMENT.md`.

---

## 1. The question, and the answer

MoleculeACE reports, per target, an overall RMSE and an RMSE restricted to activity-cliff
compounds. The excess of the second over the first is read as evidence that models fail on
discontinuous structure-activity landscapes. We asked what that excess measures.

**It measures a property of the metric and the data far more than a property of the model.**
Across 22 predictors on the held-out test partition the cliff/non-cliff ratio stays inside a
band about 0.17 wide while cliff RMSE itself varies by far more; the ratio is statistically
indistinguishable between a tuned kernel model and a plain 16-neighbour average; a
statistical model containing no structure-activity discontinuity anywhere reproduces the
observed cliff fraction, ratio and overall error at once; and no affine post-hoc
recombination of a global model and a local average has cliff-specific leverage, even with
oracle coefficients. What can be done instead is to stratify error on a **label-free**
difficulty axis, which separates error significantly better than the cliff label does, at
matched subset size and under label-independent sizing alike — and this holds for ten of
sixteen such axes, including the ensemble variance and nearest-neighbour similarity that any
practitioner already computes, so it is a statement about the cliff subset rather than about
any one replacement statistic.

**What we tried and could not do** is improve cliff-subset prediction. Our pre-registered
residual correction showed a small significant gain on development data and **transfers
negatively to the frozen test partition**. That is reported in full in section 3.

---

## 2. Confirmed contributions

Each carries its partition and completeness. Nothing below mixes development and test.

### C1. The cliff/non-cliff ratio is largely insensitive to the predictor

*Frozen test partition, 22 predictors, 180/180 cells per family; plus published models on
their own protocols.*

| protocol | lowest | highest | bulk |
|---|---|---|---|
| official | 1.1297, Local-KRR | 1.2973, 1-nearest-neighbour | 1.21 to 1.27 |
| scaffold | 1.0770, Local-KRR | 1.1985, extra trees | 1.13 to 1.19 |

Independently, on their own protocols: GraphCliff from released checkpoints 1.2620,
GraphCliff retrained 1.2493, ACANet from released per-target results 1.2478, our Tanimoto
SVR 1.2411, a plain local mean 1.2448. The paired difference between our tuned kernel model
and the local average is -0.0037 [-0.0444, +0.0237].

Stated at the strength the data support: the ratio is **largely, not wholly**, insensitive
to the predictor. A 0.17 band across predictors whose absolute cliff error differs by far
more defeats its use as a measure of a model's cliff competence; it is not a claim that all
models are equivalent, and the band's extremes resist explanation, since the lowest and
highest both belong to local predictors. **New; no prior work makes this claim.**

### C2. A closed form for the metric's conditioning, with an over-identified fit

*Calibration partition plus a measured degree distribution, 30/30 targets.*

The cliff label is computed from the label being predicted. With the regression function
locally constant over a similar pair and e ~ N(0, sigma^2),

&nbsp;&nbsp;E[e_i^2 | cliff] = sigma^2 (1 + Q/2), Q = a phi(a)/(1 - Phi(a)), a = tau/(sigma sqrt 2),

and since the field reports cliff against non-cliff rather than against overall error,

&nbsp;&nbsp;RMSE_cliff / RMSE_noncliff = sqrt[ (1 + Q/2)(1 - p) / (1 - p(1 + Q/2)) ], p = 2(1 - Phi(a)).

Measuring the consensus-graph degree per molecule (mean 5.27, median 3, 22% with no
neighbour) and integrating by quadrature, with only the noise level solved per target to
match that target's cliff fraction, the ratio becomes a prediction: correlation **0.761**
with the observed per-target ratio, residual **+0.032**, implied noise median **0.519**
against **0.514** measured independently from ChEMBL replicate pairs. **New.**

**Scope, stated with the result rather than after it.** What this establishes is that
conditioning on the predicted label is a *sufficient* mechanism for an inflation of the
observed size, and that a model built on it alone fits the data with no remaining freedom. It
does **not** establish that selection is the actual mechanism, that it is the only one, or
that any share of the gap is attributable to it. Competing accounts are not excluded; the fit
is fragile under heavy-tailed noise (cross-target correlation 0.761 to 0.053); the per-target
implied noise does not track the per-target measured noise (r = 0.169, p = 0.52); and the
cross-target correlation the account predicts is also produced by a stratification involving no
label conditioning (H18), so it is consistent with the account rather than specific to it. The
theory is to be presented as a sufficient account the metric cannot distinguish from the
alternatives. Further limits in section 4.

### C3. No affine post-hoc recombination has cliff-specific leverage

*Frozen test partition, 90/90 cells per protocol.*

For y_lambda = f + lambda (f - mu), the optimal amplification is lambda* = C/V.

| subset | official | scaffold |
|---|---|---|
| cliff | **+0.024** [-0.139, +0.194] | **-0.288** [-0.408, -0.182] |
| non-cliff | -0.307 [-0.413, -0.249] | -0.309 [-0.435, -0.238] |

On the official protocol the coefficient is indistinguishable from zero because the model's
departure from its neighbourhood is uncorrelated with the label's departure inside the cliff
subset (C_cliff = -0.003). On the scaffold protocol it is **significantly negative**
(C_cliff = -0.046 [-0.064, -0.026]): the best move is to shrink *toward* the neighbourhood
mean. No positive coefficient improves both subsets for 29/30 targets (official) or 25/30
(scaffold). Widening to the best affine combination a f + b mu + c fitted by an **oracle on
the evaluated subset** gains 4.01% of cliff RMSE (official) and 6.56% (scaffold) — and
essentially the same on the non-cliff subset, so the gain is ordinary recalibration.

**Scope, narrowly.** This bounds affine recombinations of **two specific predictors** with
oracle coefficients. It does not bound non-linear corrections, corrections using additional
inputs, per-stratum coefficients, or anything learned during training. It is not an
impossibility theorem for cliff prediction. **New.**

### C4. A label-free stratification separates error better, matched and prospective

*Frozen test partition, 180/180 cells. Independently supported on four ADMET datasets.*

h(x) is the similarity-weighted standard deviation of the k = 16 nearest **fitting** labels:
the test structure and training labels only, never the evaluated label.

| protocol | cliff / non-cliff | h, matched size | h, prospective size | paired, matched | paired, prospective |
|---|---|---|---|---|---|
| official | 1.2142 | **1.4724** | **1.4712** | **+0.2582** [+0.1207, +0.3669] | **+0.2570** [+0.1232, +0.3614] |
| scaffold | 1.1823 | **1.3347** | **1.3521** | **+0.1524** [+0.0919, +0.2073] | **+0.1698** [+0.1154, +0.2175] |

**The distinction between the two arms matters and is kept.** The statistic is label-free in
both. The *matched* arm takes each group's size from the observed cliff fraction, which is a
function of the test labels, so it is a fair-comparison device and not a deployable
procedure. The *prospective* arm takes the size from the non-test cliff fraction. **Corrected
by H24:** that fraction is itself a function of test activities, because the published cliff
column is computed over the whole dataset, so the arm is flagged `indirect`. Recomputed with
the cliff labels restricted to the non-test subset — and separately at four fractions fixed a
priori — the advantage is **+0.2617 [+0.1305, +0.3695]** official and **+0.1603
[+0.1003, +0.2125]** scaffold, so it does not depend on knowing the subset size. It also holds
for all eleven predictors (22 of 22 readouts positive and significant). Tables carry
`sizing_depends_on_test_labels` with values `direct`, `indirect`, `none`; the arms are never
merged.

Only 42.3% of cliff compounds fall inside the h-hard subset (official), so these are
substantially different molecules. On four of ten ADMET regression sets sharing no target or
assay with the benchmark, the pre-declared endpoint gives **+0.3256** [+0.1404, +0.4387],
4 of 4 in the same direction.

**The comparison is new; the statistic is not.** Rewritten after the independent audit read
the primary sources (`FINDINGS.md` section 10.3, `LITERATURE_REVIEW.md` section 10). The
label-free neighbourhood-dispersion statistic was published by K. Harish (Research Square
`rs-10071162/v1`, 9 July 2026) on these same 30 targets, together with the inversion of the
similarity-based applicability domain on cliffs and the conformal-coverage result, so five of
this project's observations are **replications** of his and must be cited as such. Hu et al.
(arXiv:2605.17265) bin a severity score into quartiles and report a Q4/Q1 ratio of MAE; their
severity does condition on the evaluated molecule's own property, which is a real difference
from the statistic used here, but the earlier charge that their definitions contradict their own
claim is **withdrawn** — their statement concerns the reference pool and they say plainly that
construction uses ground-truth labels offline. SALI is pair-level and label-conditioned; SARI,
MODI/RMODI and ROGI are dataset-level; Sheridan et al. 2004 established the label-free,
prospective, molecule-level axis in the first place. **What is new is the matched-size
contrast** between a label-free axis and the benchmark's label-conditioned cliff subset, the
finding that ten of sixteen label-free axes win it — ensemble variance and nearest-neighbour
similarity among them, both at least as good as dispersion — and the selection account offered
as a sufficient mechanism for that result, not as its proven cause.

### C5. Representation collisions are real and quantitatively negligible

*Whole dataset, descriptive; floors independently re-derived from raw structures at 1e-12;
confirmed on the frozen test partition.*

For any deterministic f = g(phi), MSE >= mean within-equivalence-class variance. For the
ECFP configuration in use the attainable cliff-subset floor is **0.0046** against an observed
error near 0.78, with 26 of 30 targets at exactly zero. Of 308 molecule-level collision
groups: **binarisation 229, representation 74, hashing 5**. Folding is irrelevant; counts and
radius are the levers.

Confirmed on held-out data: across 11 representation/model combinations on the test
partition, the only significant improvement over ECFP r=2 binary is a **model** change on the
identical representation (SVR-Tanimoto, -0.0234 [-0.0336, -0.0161] official, 25/30;
-0.0217 [-0.0314, -0.0107] scaffold). Count fingerprints are the one representation whose
interval crosses zero (-0.0076 [-0.0161, +0.0008]); everything richer or poorer is
indistinguishable or worse.

### C6. Benchmark and reproducibility findings of service value

*Whole dataset and the authors' protocols.*

The published cliff labels reproduce at 0.9999 agreement once two implementation details are
matched. The shipped `metadata/datasets.csv` still describes the pre-correction release and
disagrees on 28 of 30 cliff counts. Of 28 628 official cliff pairs only **2.4%** reach
Tanimoto 0.9 in the fingerprint a model consumes, and 77.5% are flagged by SMILES edit
distance — though this does not change the measured gap. GraphCliff's released checkpoints
reproduce its paper (0.6645/0.7569 against 0.665/0.757) while retraining with the authors'
own defaults gives 0.7136/0.8073, about 7% worse. The audit reproduces bit-identically across
macOS/arm64 and Linux/x86-64 with different numpy, pandas and scikit-learn majors.

---

## 3. What did not work, reported as such

| attempt | pre-registered | outcome |
|---|---|---|
| cross-fitted heterogeneity-gated residual correction | yes | **refuted on test**: development -0.0034 [-0.0059, -0.0011] becomes **+0.0044** [+0.0018, +0.0079] on the frozen test partition. The sign reverses with both intervals excluding zero |
| per-target validation selection of the global model | no | **overfits**: a fixed SVR with no selection beats the selected model on test, -0.0042 [-0.0076, -0.0021] |
| deviation-amplified predictor | yes, `docs/protocols/PROTOCOL_FRONTIER.md` | **refuted** by its own test; significantly negative lambda* on scaffold |
| NDSE escaping cliff-fraction dependence | yes, `docs/protocols/PROTOCOL_NDSE.md` N4 | **failed**: r = -0.470, slightly stronger than the cliff ratio's -0.364 |
| external ENPP2 transfer of the interval-score gain | yes | **underpowered**: +0.2474 [-0.1752, +0.7462], 43 test molecules |
| learned difficulty model | no | worst interval score on the benchmark and significantly worst externally |
| independent assay-noise measurement from ChEMBL | no | 89% of cross-document pairs bit-identical; usable on 17 of 30 targets |

The first two are the important ones. **This project has no constructive contribution to
point prediction.** The correction it set out to build fails on held-out data, and the
failure was invisible on the development partition — which is the argument for freezing an
evaluation before looking. Earlier framings of this result as "significant but negligible"
(H12) understated it, because a development result was being read as if it would hold out.

---

## 4. Limitations, at the strength the evidence supports

1. **C3 bounds one family only**: affine recombinations of two specific predictors with
   oracle coefficients. Not an impossibility theorem for cliff prediction.
2. **Absence of a resolvable difference is not equivalence.** Where an interval spans zero
   we report a failure to resolve, not that two methods are the same. C1 in particular is
   not a claim that all models are equivalent.
3. **C2 is not robust to the noise distribution.** Under heavy-tailed noise the cross-target
   correlation collapses from 0.761 to 0.053 and the predicted ratio inflates to 1.83. The
   implied noise does not correlate with measured per-target noise (r = 0.169, p = 0.52), so
   the aggregate agreement is a one-number coincidence, not a validated inference. C2 is a
   sufficient account the metric cannot distinguish from alternatives, never an established
   cause, and no causal share is quoted.
4. **Invariance is a property of the ratio, not a claim that cliff-aware learning is futile.**
   ACANet dominates its own fingerprint baseline on both subsets within its own protocol.
5. **The graph family has no test readout** (8 of 180 cells) and was withdrawn for compute
   reasons declared in advance (`docs/protocols/PROTOCOL.md` D1). No test-partition claim covers it.
6. **The scaffold protocol repartitions the whole dataset**, so it is a stress test, not a
   held-out confirmation.
7. **Our absolute errors are not comparable to published ones**: we fit on 70% of the
   training partition against their 90-100%.
8. **External support for C4 rests on four datasets** of non-potency endpoints; six of ten
   were degenerate because a tenfold-gap rule does not port across property scales.
9. **Eight frozen cells had been reused from a pilot run under a different scikit-learn**
   and were recomputed (H21). The version change moved no aggregate materially, but the
   reuse check in `src/activity_cliff/experiments/run_frozen.py` compares data hashes and splits, not environments.
10. **Nothing here shows that any recommendation changes a real selection outcome.** The
    metric work is diagnostic; its practical value is argued, not demonstrated.

---

## 5. What this is, as a publication

A **benchmark-critique and diagnostic paper with a replacement metric**, not a methods paper.
The honest framing: here is why cliff RMSE moves, here is a bound showing it cannot be moved
by post-hoc recombination of a global and a local predictor, here is a label-free axis that
separates error better and can be computed before an assay — and here is our own correction
failing on held-out data.

That last part is not a weakness of the paper. A pre-registered method that works on
development data and reverses on test, reported with both numbers, is evidence the evaluation
is being run honestly, and it is the strongest available support for the paper's own thesis:
post-hoc correction of this family does not help.

`REVIEW_ASSESSMENT.md` rates this strong for IEEE Digital Generation and a defensible
submission to *J. Cheminform.*, *JCIM* or a NeurIPS Datasets and Benchmarks track. The main
objections are limitation 3, the underpowered ENPP2 arm, and limitation 10.

---

## 6. Artefacts

| directory | contents |
|---|---|
| `data/` | pinned benchmark at revision `7e6de0bd`, hashes, pre-correction copy |
| `audit/` | data audit, representation floors, collision taxonomy, cross-target overlap, `independent/` re-derivations |
| `analysis/` | selection theory, falsification, robustness, external noise, published per-target baselines, cluster statistics |
| `report/` | figures and tables, each generated from the CSV beside it; retired artefacts under `superseded_2026-12-13/` |
| `results_dev`, `results_baselines_dev`, `results_graph_dev`, `results_difficulty_dev_v2` | development runs |
| `results_frozen_20261213` | the 540-cell frozen test evaluation |
| `results_external_enpp2`, `results_external_admet`, `external/` | independent arms |
| `tests/` | 16 regression tests, passing on both platforms |

Analysis code for the test-partition tables: `src/activity_cliff/experiments/run_frozen.py`, `scripts/sweep_missing_cells.py`, `src/activity_cliff/analysis/ndse_analysis.py`,
`src/activity_cliff/analysis/frozen_summary.py`, `src/activity_cliff/analysis/frontier_analysis.py`, `src/activity_cliff/figures/frozen_figures.py`.

---

## Addendum, 2026-12-13: what the independent audit changed in this report

Full detail in `FINAL_INDEPENDENT_AUDIT.md`. Four items affect text above.

1. **Prospective NDSE sizing was not label-free** (H24). Every "+0.2570 / +0.1698 prospective"
   in this report should be read as the `indirect` arm. The leakage-free figures are **+0.2617
   [+0.1305, +0.3695]** official and **+0.1603 [+0.1003, +0.2125]** scaffold, and four sizings
   fixed a priori agree. The finding is unchanged; the description of it was wrong.
2. **The label-free statistic is prior art** (H25). Harish (Research Square `rs-10071162/v1`,
   9 July 2026) published the neighbourhood activity dispersion over training neighbours on these
   same 30 MoleculeACE targets, and five of this project's results replicate his. The surviving
   claim is the matched-size *comparison*, not the statistic.
3. **Dispersion is not the best label-free axis** (H25). Random-forest ensemble variance
   separates error nominally better on both protocols and the difference does not survive
   multiplicity control; nearest-neighbour similarity is indistinguishable. Ten of sixteen
   label-free axes beat the cliff label after Holm correction. This strengthens the critique and
   weakens any claim of a new metric.
4. **Two reporting defects were repaired** (H26): the external ADMET read-out had no saved code
   and now reproduces from `src/activity_cliff/analysis/external_ndse_readout.py` at `rtol = 1e-9`; and a pre-registered
   secondary endpoint, quartile monotonicity on external data, had gone unreported and **fails**
   on all four datasets, while the corresponding primary claim N1 **holds** on the frozen test
   partition on both protocols.

Three results were confirmed rather than changed: the 540 frozen cells are complete and uniform
in one software environment with no reused artefact; every molecule correspondence the tables
rely on is verified by chemical identity in 180 of 180 cells; and both closed-form derivations
(the selection-conditioning ratio and the affine-recombination optimum) are mathematically
correct as written.
