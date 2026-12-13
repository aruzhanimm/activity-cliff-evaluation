# Activity-cliff evaluation: what does cliff RMSE actually measure?

A study of a widely used evaluation metric in molecular machine learning, not a new model. The
code, protocols, result tables and figures here support a manuscript in preparation; **the
manuscript has not been submitted, accepted or published**, and nothing in this repository
should be cited as a paper.

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](pyproject.toml)
[![Tests: 34](https://img.shields.io/badge/tests-34%20passing-brightgreen.svg)](tests)

---

## Overview

The MoleculeACE benchmark reports, for each of 30 protein targets, an overall prediction error
and a second error restricted to **activity-cliff compounds** — molecules that are structurally
very similar to another molecule in the dataset but differ sharply in measured potency. The
excess of the second over the first is widely read as evidence that a model fails on
discontinuous structure–activity landscapes, and it is used to rank architectures.

This project asks what that excess measures. Three findings, all on a held-out test partition
that was evaluated once after the protocol was written:

1. **The ratio barely moves between models.** Across 22 predictors whose cliff error itself
   differs substantially, the cliff/non-cliff error ratio stays inside a band about 0.17 wide. A
   tuned kernel model and a crude average of 16 neighbouring training labels are statistically
   indistinguishable on it.
2. **Conditioning a subset on the quantity being predicted is sufficient, on its own, to produce
   an excess of this size.** A closed-form expression, calibrated without fitting the ratio
   itself, reproduces the observed value, its variation across targets, and an independently
   measured label-noise level.
3. **Ten of sixteen difficulty signals that never read the evaluated label stratify prediction
   error significantly better than the cliff subset does**, including a random-forest ensemble
   variance and a nearest-neighbour similarity that practitioners already compute.

Taken together: a benchmark subset defined by the quantity being predicted plausibly measures
selection as much as difficulty. That is a critique of an evaluation practice. It is **not** a
proposal for a better model, and no result here improves point-prediction accuracy — two
pre-registered attempts to do so are reported in full, and both failed.

---

## Motivation

Potency prediction guides which compounds a medicinal chemistry programme synthesises next, so
how models are *scored* decides which models get adopted. If a headline metric is driven more by
how its evaluation subset was selected than by any property of the model, then architectures are
being compared on a quantity that does not separate them, and effort goes into a failure mode
that may be partly an artefact of measurement.

The question is narrow and answerable: hold the predictions fixed, change only the rule that
defines the hard subset, and see what the metric does.

---

## Background: activity cliffs

An **activity cliff** is a pair of molecules that are structurally close but far apart in
activity. The MoleculeACE benchmark labels a molecule a cliff compound when it forms at least
one pair that satisfies both of:

* **similarity** ≥ 0.9 in *at least one* of three measures — Tanimoto similarity of a 1024-bit
  ECFP4 fingerprint, Tanimoto similarity of the same fingerprint computed on the generic graph
  framework of the molecule, or length-normalised Levenshtein similarity of the SMILES strings;
* **potency ratio** strictly greater than ten, i.e. more than one order of magnitude in
  nanomolar concentration.

Two properties of this rule matter for everything below.

**It conditions on the label.** Cliff membership is defined using the activities being predicted.
A molecule enters the subset partly *because* its activity is unusual relative to its structural
neighbours — which is also what makes a prediction error there large. Error and membership are
therefore not independent, whatever the model does.

**It is computed over the whole dataset before the split is drawn,** so a training molecule can
owe its cliff label to a test partner. Measured here: 2.97% of non-test molecules carry a label
that only a test partner supports. This property was reported independently by Alamri et al.
(2026), who withdraw 9.7% of training cliff labels when they recompute them inside the training
partition, against 8.3% here.

---

## Objectives

1. Determine how sensitive the cliff/non-cliff error ratio is to the predictor being scored.
2. Derive and test what conditioning an evaluation subset on the predicted quantity implies for
   the error measured inside it.
3. Compare label-free difficulty signals against the benchmark's label-conditioned cliff subset
   **at matched subset size**, so that the comparison isolates the stratification rule rather
   than the size of the group.
4. Bound what a post-hoc correction can recover, and report every attempt that failed.

---

## Contributions

`docs/CONTRIBUTIONS.md` keeps four lists strictly apart — original contributions, replications of
published work, negative results, and limitations. In summary:

**Original.** The insensitivity of the ratio to the scored predictor (22 predictors, both
protocols); the closed form for subset-error inflation under conditioning, with a prediction that
requires no fit to the ratio; a bound on post-hoc affine recombination of a global and a local
predictor; the matched-subset-size comparison between label-free difficulty axes and the cliff
subset; and service measurements — an attainable error floor from representation collisions, the
cliff-rule reproduction, and the shared-molecule structure of the 30 targets.

**Not original, and cited as prior work.** The **label-free neighbourhood activity dispersion
statistic is not introduced here.** Krishna Harish published it on these same 30 MoleculeACE
targets in July 2026 (Research Square `rs-10071162/v1`, a preprint, not peer reviewed), defining
`D(i) = std{y_j : j ∈ N_k(i)}` over a query's nearest training compounds and noting that it is
computable before any assay. The statistic used here is the similarity-weighted form of the same
construction. Five results in this project replicate findings of that work; they are listed as
replications, not discoveries. The contribution here is the **matched-size comparison against
the label-conditioned subset**, not the statistic.

**Negative.** Twelve pre-registered or declared hypotheses that failed, including the project's
own headline constructive claim.

---

## Dataset

| | |
|---|---|
| source | [`molML/MoleculeACE`](https://github.com/molML/MoleculeACE), revision `7e6de0bd2968c56589c580f2a397f01c531ede26` (2025-02-15), MIT |
| scale | **30 targets, 48 714 target-specific activity records**, 23 Kᵢ and 7 EC₅₀ endpoints |
| potency | `y = 9 − log₁₀(exp_mean [nM])`, agreeing with the official column to 3.6 × 10⁻¹⁵ |
| integrity | archive and per-file SHA-256 pinned in `data/manifest.json`, re-verified before every run |
| target dependence | 103 target pairs share molecules; at a 0.10 sharing threshold the 30 targets form **12 connected components** |

The benchmark CSVs are not committed. `scripts/fetch_benchmark.sh` downloads them at the pinned
revision and aborts if any file differs from the audited one. See `data/README.md`, including the
licensing of the underlying ChEMBL measurements.

Because the 30 targets are not independent, every across-target interval in this repository
comes from a **cluster bootstrap over those 12 components**, not from treating targets as
independent samples.

---

## Methodology

**Four disjoint partition roles.** *fit* (70% of the official training partition) for model
fitting and cross-fitted out-of-fold residuals; *validation* (15%) for every hyperparameter,
correction knob and signal orientation; *calibration* (15%) for conformal quantiles only; *test*
(the official held-out partition) for reporting, once. No activity-cliff label is ever used to
form a partition, and development runs never featurise the test partition at all — a regression
test enforces this.

**Two protocols.** *official* is the benchmark's own split and is primary. *scaffold*
repartitions the whole dataset by Murcko scaffold, so its test set contains official-train
molecules: it is internally leakage-free but is a **stress test, not an independent
confirmation**. Results from the two are never pooled.

**Three fitting seeds** (42, 43, 44). One cell is a (family, target, protocol, seed) combination.
The frozen test evaluation is **540 cells** — 3 families × 30 targets × 2 protocols × 3 seeds —
executed once, each cell lock-protected, validated on write and renamed into place atomically so
a partial cell can never be read.

**Statistical rules.** Per-target values are averaged over seeds before any across-target
statistic. Intervals are 20 000-draw cluster bootstraps (seed 42) over the 12 clusters, with each
draw size-weighted so the interval brackets the mean over targets. Two-sided p-values come from
the same draws. Multiplicity over the family of sixteen label-free signals is corrected by
**Holm** and, in parallel, by Benjamini–Hochberg; results are quoted at the Holm level.

Full detail: `docs/PROTOCOLS.md`. The pre-registrations are in `docs/protocols/`.

### Representations and models

| family | contents |
|---|---|
| **fingerprint** (`experiment.py`) | random forest, extra trees, Tanimoto-kernel support vector regression, 1-nearest reference, similarity-weighted 16-nearest-neighbour average, a validation-selected global model, a global/local blend, three residual corrections and a mean ensemble — 11 predictors × 2 interval types |
| **representation** (`baselines.py`) | random forest on ECFP radius 1/2/3 binary, ECFP radius 2 counts, FCFP radius 2, atom-pair counts, MACCS keys and RDKit descriptors; plus kernel SVR, a local kernel ridge and a 1-nearest-neighbour rule |
| **difficulty** (`difficulty_analysis.py`) | six conformal interval scales per cell, plus a per-molecule table of 21 difficulty signals |
| **graph** (`graph_models.py`) | GIN, GINE and MPNN. Run to completion on the development partition; **withdrawn from the frozen test evaluation** before any frozen result was inspected. No graph test read-out exists here and none may be implied |

The reference featurisation is a 2048-bit Morgan fingerprint of radius 2 **with** chirality.
This deliberately differs from the 1024-bit chirality-free fingerprint the *cliff rule* uses: the
model's space and the label's space are not the same space, which is itself one of the findings.

### Difficulty signals and the matched-size comparison

For a query molecule, its `k` nearest **fitting** molecules are found by Tanimoto similarity,
with weights `w_j ∝ max(T_j, 10⁻⁸)⁴` normalised to sum to one. For `k ∈ {5, 16, 50}` the signals
are the weighted mean of neighbour labels, the weighted standard deviation, the label range, the
weighted mean absolute out-of-fold residual, and the share of neighbour pairs more than one log
unit apart — plus nearest-neighbour similarity, mean similarity, random-forest ensemble variance
and a learned error model trained on validation residuals. **None reads the query's own
activity.** One oracle quantity that does is reported only as an upper reference and is always
flagged.

Given a sizing rule producing a fraction `f`, the hard subset is the `⌈f·n⌉` highest-scoring test
molecules. The statistic is

```
R(signal, f) = RMSE(hard subset) / RMSE(its complement)
```

and the reported quantity is the paired per-target difference `R(signal, f) − R(cliff label)`.
**Identical predictions are scored for every signal**, so the comparison isolates the
stratification.

**Leakage-free sizing.** Three of the seven sizing rules were examined for whether `f` itself
depends on the evaluated labels. Sizing by the test set's own cliff fraction depends on them
*directly*; sizing by the published non-test cliff fraction depends on them *indirectly*, because
a non-test molecule's published label can be switched on by a test partner. The quoted rule
re-evaluates the three-channel pair rule **inside the non-test subset alone** and depends on them
not at all. Four fixed a-priori fractions are reported alongside. The headline result holds under
all seven.

---

## Mathematical framework

Full derivations, with each assumption stated where it is used, are in `docs/DERIVATIONS.md`.

### Subset-error inflation under conditioning

Let molecule `i` have prediction error `e_i = y_i − f(x_i)`. Assume the regression function is
locally constant across a similar pair `(i, j)`, that `e ~ N(0, σ²)` independently across
molecules, and that the predictor is unbiased for the local mean. The benchmark admits `i` to the
cliff subset when some similar partner satisfies `|y_i − y_j| > τ`, which under these assumptions
is the event `|e_i − e_j| > τ`. Conditioning on it gives

```
E[e_i² | cliff] = σ² (1 + Q/2),      Q = a φ(a) / (1 − Φ(a)),      a = τ / (σ√2)
```

where `φ` and `Φ` are the standard normal density and distribution function. With
`p = 2(1 − Φ(a))` the share of molecules admitted, the ratio of the two reported errors is

```
RMSE_cliff / RMSE_noncliff = sqrt[ (1 + Q/2)(1 − p) / (1 − p(1 + Q/2)) ]
```

**How it is calibrated — and why it is not parameter-free.** The number of similar partners each
molecule actually has is *measured* from the structures under the benchmark's own three-channel
rule (mean 5.27 neighbours, 22.2% isolated), and the selection moments are integrated over that
measured degree distribution by Gauss–Legendre quadrature. Nothing about the degree distribution
is fitted. One quantity is not measured directly: the per-target noise level `σ`, which is pinned
by that target's own cliff fraction. The ratio is therefore **predicted without being fitted to
the ratio**, which is the claim; it is not free of all calibration.

**Status.** Conditioning on the predicted quantity is a **sufficient** mechanism for an excess of
the observed size. It is **not** established as the actual mechanism, nor as the only one, and no
share of the measured gap is attributed to it. Competing explanations are not excluded; the
account is fragile to the noise distribution (under heavy tails the cross-target correlation
collapses from 0.761 to 0.053); the per-target noise inference does not validate; and the
cross-target correlation the theory predicts is also reproduced by a stratification that uses no
labels at all.

### Post-hoc affine recombination

For a global predictor `f`, a local neighbourhood average `μ`, residual `r = y − f` and deviation
`d = f − μ`, amplifying the deviation as `y_λ = f + λ(f − μ)` gives, on any subset `S`,

```
MSE_S(λ) = MSE_S(0) − 2λ C_S + λ² V_S,      λ*_S = C_S / V_S
```

with `C_S = E_S[r d]` and `V_S = E_S[d²]`. Measured inside the cliff subset, `C_cliff ≈ −0.003`:
the model's departure from its neighbourhood is essentially uncorrelated with the label's
departure, so there is nothing to amplify.

**Scope, stated narrowly.** This bounds affine recombinations of **these two predictors** with
coefficients fitted by an oracle directly on the evaluated subset. It does not bound non-linear
corrections, corrections using additional inputs, per-molecule coefficients, or anything learned
during training. Hu et al. (2026) reduce the cliff-to-smooth gap by up to 30% with a train-time
reweighting, which is a published demonstration that the narrow scope is the right scope.

---

## Key findings

All numbers below are from the frozen test partition unless stated otherwise, and each cites the
table it comes from. Nothing mixes partitions or protocols.

### 1. The ratio is largely insensitive to the scored predictor

`results/frozen_test/table_frozen_ratios.csv`

| protocol | lowest ratio | highest ratio | band width |
|---|---|---|---|
| official | 1.1297 — local kernel ridge | 1.2973 — 1-nearest reference | 0.1676 |
| scaffold | 1.0770 — local kernel ridge | 1.1985 — extra trees | 0.1215 |

A tuned Tanimoto-kernel SVR and a similarity-weighted average of 16 training labels differ by
**−0.0037, cluster interval [−0.0444, +0.0237]** — indistinguishable. Three implementations this
project did not produce land in the same band: GraphCliff from released checkpoints (1.2620) and
retrained (1.2493), and ACANet's released per-target results (1.2478).

Stated as **largely, not wholly, insensitive to the predictor**. The band is 0.17 wide and its
extremes resist explanation — the lowest and highest both belong to local predictors, so locality
does not order it, and no mechanism is offered for the spread. This defeats the use of the ratio
as a measure of a model's cliff competence. It is **not** a claim that the ratio is universally
independent of the model, nor that architectures are equivalent: ACANet does improve absolute
error on both subsets relative to its own fingerprint baseline.

### 2. The closed form reproduces the observed ratio

`results/descriptive/dev_degree_null.csv`

| quantity | predicted | observed |
|---|---|---|
| cliff/non-cliff ratio, mean over 30 targets | **1.2733** | **1.2411** |
| per-target correlation | r = **+0.761** (p = 1.1 × 10⁻⁶) | |
| label noise, median over targets | 0.525 log units | 0.514 measured from ChEMBL replicate pairs |

Signed residual **+0.0322**. The agreement is a sufficiency argument, with the limitations stated
above and in `docs/CONTRIBUTIONS.md` section 4.

*A predictor that is perfect for the local mean still fails the cliff metric.* The
mechanism in isolation: analytic and Monte-Carlo error inflation on the cliff subset as a
function of label noise, for 1, 5 and 20 similar neighbours. No benchmark data enters this
figure.

![Error inflation on the cliff subset against label noise](figures/fig_selection_theory.png)

### 3. At matched size, most label-free axes separate error better than the cliff subset

`results/frozen_test/ndse_signal_comparison.csv` — official protocol, leakage-free sizing,
paired per-target difference against the cliff ratio, cluster intervals, Holm-corrected:

| difficulty signal | ratio | difference vs cliff | 95% interval | Holm *p* |
|---|---|---|---|---|
| *oracle:* \|y − local mean\| | 2.656 | +1.442 | [+1.355, +1.520] | — |
| random-forest ensemble variance | 1.509 | +0.294 | [+0.155, +0.384] | < 0.0001 |
| neighbourhood dispersion, k = 16 | 1.476 | +0.262 | [+0.133, +0.371] | < 0.0001 |
| neighbourhood dispersion, k = 50 | 1.456 | +0.241 | [+0.107, +0.344] | 0.0056 |
| nearest-neighbour similarity | 1.434 | +0.220 | [+0.078, +0.326] | 0.0319 |
| neighbourhood dispersion, k = 5 | 1.416 | +0.202 | [+0.066, +0.305] | 0.0276 |
| *(the benchmark's cliff subset)* | 1.214 | — | — | — |

**Ten of the sixteen label-free signals beat the cliff label after Holm correction** (13 of 16
under Benjamini–Hochberg), on **each** protocol. The remaining six point the same way but are not
resolvable. This is the leakage-free sizing arm; the figure below plots every signal in the family.

![Label-free difficulty signals against the cliff subset](figures/fig_signal_comparison.png)

Robustness, all on the frozen test partition:

* **Sizing.** All seven sizing rules give the same answer, from +0.2570 to +0.2858 on official and
  +0.1524 to +0.2028 on scaffold; every interval excludes zero
  (`results/frozen_test/ndse_sizing_sensitivity.csv`).
* **Predictors.** Recomputed for all 11 fingerprint-family predictors: **22 of 22**
  predictor–protocol readouts positive, **22 of 22** intervals excluding zero, from +0.078 to
  +0.358. The advantage is largest for the crudest predictors
  (`results/frozen_test/ndse_predictor_robustness.csv`).
* **Other property domains.** On four ADMET regression sets sharing no target or assay with the
  benchmark, the same endpoint is **+0.3583 [+0.1351, +0.5255]**, 4 of 4 in the same direction
  (`results/external/table_ndse_external_admet_v2.csv`).
* **Only 42.3%** of cliff compounds fall inside the hard subset on official (39.1% scaffold): the
  two subsets are substantially different molecules.

Two cautions belong with this result. **A textbook uncertainty estimator matches the project's
own statistic** — random-forest ensemble variance separates error nominally better on both
protocols, with the difference not resolvable after multiplicity control. And the oracle reaches
2.656, so the best label-free axis recovers only about **29% of the attainable separation**: the
headroom is large and unexplained.

### 4. Negative results

Reported in full, and none of them is a footnote.

| hypothesis | outcome |
|---|---|
| a local residual correction improves cliff-subset error — *the project's own pre-registered constructive claim* | **refuted on held-out data.** A development gain of −0.0034 [−0.0059, −0.0011] **reverses sign** to +0.0044 [+0.0018, +0.0079] on the frozen test partition, both intervals excluding zero |
| representation collisions explain the cliff gap | **refuted.** Attainable floor 0.0046 against an observed cliff error near 0.78, with 26 of 30 targets at exactly zero |
| a richer representation repairs the gap | **refuted.** No representation beats the reference on test; only a *model* change does |
| per-target validation selection is worth its cost | **refuted.** A fixed SVR with no per-target selection *beats* the validation-selected model on test by −0.0042 [−0.0076, −0.0021] |
| deviation amplification helps on cliffs | **refuted by its own pre-registered test.** `λ*_cliff` = +0.024 [−0.139, +0.194] official, significantly negative on scaffold |
| the dispersion statistic is the best label-free axis | **not supported.** Ensemble variance is nominally better |
| error is monotone across dispersion quartiles on external data | **fails on 4 of 4** ADMET sets, while holding on the benchmark |
| per-target label noise can be inferred from the cliff metric | **not supported.** r = 0.169, p = 0.52; the aggregate agreement is a one-number coincidence |

`docs/CONTRIBUTIONS.md` section 3 lists all twelve with their evidence;
`docs/reports/RESEARCH_HISTORY.md` records all 26 corrections made during the study, each with
its reason.

---

## Installation

Python 3.11 or newer. RDKit is the only awkward dependency; conda is the simplest route.

```bash
git clone git@github.com:aruzhanimm/activity-cliff-evaluation.git
cd activity-cliff-evaluation
```

With conda:

```bash
conda env create -f environment.yml && conda activate activity-cliff-evaluation
```

Or with pip:

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
```

The graph family needs PyTorch and is optional: `pip install -e ".[graph,dev]"`. Nothing in the
reportable results requires it, or a GPU.

Verify the installation:

```bash
python scripts/smoke_test.py
```

This runs in a few seconds on synthetic molecules, touches no benchmark data, and checks that
every module imports, that featurisation and partitioning behave, that one complete result cell
can be produced and validated, and that the published tables load with the expected shape.

Run the test suite:

```bash
python -m pytest tests/ -q      # 34 tests
```

---

## Reproducing the experiments

```bash
# 0. the benchmark, at the pinned revision, hash-verified against data/manifest.json
scripts/fetch_benchmark.sh

# 1-2. whole-dataset audit and the development runs (several hours on 10 cores)
scripts/run_development.sh

# 3. the frozen test evaluation, 540 cells (about a day on 10 cores)
scripts/run_frozen_evaluation.sh
python scripts/sweep_missing_cells.py --frozen results_frozen_20261213

# 4-6. read-outs, the independent audit, and the figures
scripts/make_results.sh results_frozen_20261213
```

Every table under `results/` and every figure under `figures/` comes from the last step. The
individual commands behind each stage are listed in `docs/REPRODUCIBILITY.md` section 3, so any
one of them can be run on its own.

**Determinism.** Every bootstrap uses seed 42 with `numpy.random.default_rng`; every model seed
is explicit; neighbour search sorts with `kind="stable"` so exact similarity ties resolve
reproducibly; subset selection breaks ties by stable sort order. No step reads a clock or an
unseeded generator.

**What is not reproducible from this repository alone.** The 540 frozen result cells are about
460 MB and are not committed; they are regenerated by stage 3. The external ENPP2 arm's artefacts
were not re-derived during the audit. The graph family has no frozen test read-out by design.
`docs/REPRODUCIBILITY.md` section 6 lists all six known limits.

---

## Repository structure

```
activity-cliff-evaluation/
├── src/activity_cliff/        importable package
│   ├── common.py              featurisation, partitioning, metrics, conformal quantiles
│   ├── cluster_statistics.py  the cluster bootstrap over shared-molecule target clusters
│   ├── data/                  benchmark acquisition, hash verification, whole-dataset audit
│   ├── experiments/           model families and the frozen-evaluation driver
│   ├── analysis/              read-outs, statistical inference, the selection theory
│   ├── audit/                 independent verification of the stored artefacts
│   └── figures/               figure generation from stored tables
├── scripts/                   the pipeline stages, and the smoke test
├── tests/                     34 regression tests
├── data/                      manifest and provenance; the CSVs are fetched, not committed
├── results/                   tables, grouped by the partition they were measured on
├── figures/                   publication figures, each keyed to its source table
└── docs/                      protocols, derivations, reports, bibliography
```

Module names are unchanged from the versions that produced the results, so every script named in
the protocols and reports can still be found by name. Paths quoted inside the documentation are
relative to the repository root.

| document | what it is |
|---|---|
| `docs/CONTRIBUTIONS.md` | original / replicated / negative / limitations, strictly separated |
| `docs/DERIVATIONS.md` | every mathematical step, with each assumption stated where it is used |
| `docs/PROTOCOLS.md` | the experimental protocol as executed |
| `docs/REPRODUCIBILITY.md` | environments, data hashes, commands, integrity evidence |
| `docs/KNOWN_DISCREPANCIES.md` | small differences between tables reporting the same quantity, each explained |
| `docs/protocols/` | the three pre-registrations, including the one correction made to them |
| `docs/reports/` | the full research reports, the independent audit, and all 26 corrections |
| `docs/references.bib` | 45 entries, 43 generated directly from a Crossref or DataCite record |

---

## Limitations

Stated as limitations, not as caveats.

1. **The neighbourhood-dispersion statistic is not a contribution of this work** (Harish 2026),
   and a textbook uncertainty estimator matches it.
2. **Selection conditioning is a sufficient mechanism, not a demonstrated or sole cause.** No
   causal share of the measured gap may be quoted from this work.
3. **The theory is not robust to the noise distribution.** Under heavy-tailed noise the
   cross-target correlation collapses from 0.761 to 0.053.
4. **Nothing here improves point-prediction accuracy.** The label-free stratification is a
   reporting axis. Every attempt at improvement failed, one reversing sign on held-out data.
5. **The affine bound covers two predictors with oracle coefficients**, and must not be read as
   covering non-linear or neural post-hoc corrections, or anything learned during training.
6. **Cliff-aware learning is not shown to be futile.** ACANet dominates its own fingerprint
   baseline on both subsets, and Hu et al. reduce the gap with a train-time loss.
7. **Two pivotal research decisions were made after looking at test-partition descriptive
   statistics** (`docs/reports/LEAKAGE_AUDIT.md` section C). No later analysis undoes this. The
   only mitigation offered is that the frozen evaluation, run afterwards, changed two results and
   both went *against* the project's prior expectation.
8. **The sizing, signal and predictor robustness analyses are post-hoc**, specified after the
   test partition had been read. They were run once with their parameters fixed in advance, and
   every outcome is reported — including the one unfavourable to the project's own statistic.
9. **The cluster bootstrap has only 12 resampling units**, so interval bounds are coarse; see
   `docs/KNOWN_DISCREPANCIES.md`.
10. **The external arm is underpowered and partly selected**: four ADMET datasets, chosen because
    six of ten declared sets were degenerate under the tenfold-gap rule.
11. **The scaffold protocol is a stress test**, not an independent confirmation.
12. **Absolute errors are not comparable to published ones**: this protocol fits on 70% of the
    official training partition against 90–100% elsewhere.
13. **A single benchmark.** Thirty targets, one curation effort, one cliff rule, one potency
    convention. The ADMET arm is a different property domain but the same formal cliff rule.
14. **No prospective or decision-level validation.** Nothing here shows that any recommendation
    changes a real compound-selection outcome.

The full list, with the evidence for each, is `docs/CONTRIBUTIONS.md` section 4.

---

## Citation

The accompanying manuscript is **in preparation and has not been submitted or published**. Cite
the repository, using the metadata in [`CITATION.cff`](CITATION.cff).

Please also cite the benchmark and the prior work this study builds on:

* D. van Tilborg, A. Alenicheva, F. Grisoni. Exposing the limitations of molecular machine
  learning with activity cliffs. *Journal of Chemical Information and Modeling* **62**(23),
  5938–5951, 2022. [doi:10.1021/acs.jcim.2c01073](https://doi.org/10.1021/acs.jcim.2c01073)
* K. Harish. Local structure–activity landscape roughness detects the activity-cliff failure mode
  that standard QSAR reliability methods miss. Research Square, 2026 — **preprint, not peer
  reviewed**. [doi:10.21203/rs.3.rs-10071162/v1](https://doi.org/10.21203/rs.3.rs-10071162/v1)

`docs/references.bib` holds the full bibliography. Preprints are marked as such there; please do
not cite one as a peer-reviewed publication.

---

## License

Code and documentation: [MIT](LICENSE).

The MoleculeACE benchmark is MIT licensed and is fetched from its own repository rather than
redistributed here. The bioactivity measurements it curates derive from ChEMBL, released under
CC BY-SA 3.0. Published per-target baseline results included under `results/external/` come from
the GraphCliff and ACANet authors' own releases and remain under their original terms.
