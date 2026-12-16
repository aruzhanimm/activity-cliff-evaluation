# Findings

Conclusions that currently stand. Claims that were made and withdrawn during the
study are in `RESEARCH_HISTORY.md`, with the reason for each withdrawal. Every
number here is traceable to a CSV under `audit/`, `analysis/` or `report/`. The
frozen protocol is in `docs/protocols/PROTOCOL.md`; what has been read from the test partition is
declared in `LEAKAGE_AUDIT.md`.

---

## 1. The benchmark data are sound; the published metadata are not

Pinned revision `7e6de0bd2968c56589c580f2a397f01c531ede26` (2025-02-15, MIT),
archive SHA-256 `3112ecd7...`, 30 targets, 48 714 molecules.

* No unparsable SMILES, no non-positive concentrations, no null cells, no duplicate
  canonical molecules, and no official train/test molecule overlap.
* The three potency representations agree to **3.6e-15** over all molecules. This
  holds only because `exp_mean` was repaired in 2023.
* **The official cliff labels reproduce at 0.9999 agreement** (5 mismatching molecules
  in 48 714). Two details must be matched: `MakeScaffoldGeneric` applies to the whole
  molecule, and NumPy's `+` on boolean arrays is logical OR, so the upstream
  `sim == 1` means "at least one of three measures". There is no upstream bug.
* **The benchmark's own `metadata/datasets.csv` is stale.** It matches the pre-correction release exactly
  on all 30 targets and disagrees with the corrected data on 28/30 cliff counts, by up
  to +183. Cliff counts must be recomputed from the corrected CSVs.
* The 2023 correction changed 1 739 cliff labels, 11 372 split assignments and 5 004
  concentrations, so results from before and after are not comparable.
* **Targets are not independent.** 103 pairs share molecules; CHEMBL233_Ki and
  CHEMBL237_Ki share 1 979, 76% of the smaller set. At a sharing threshold of 0.10 the
  30 targets form **12 clusters**, the largest holding 7.
* The official split is cliff-stratified by construction. Our partitions use no cliff
  labels.
* **The scaffold protocol repartitions the whole dataset**, not the official training
  partition, so its test set contains molecules the official split assigns to training
  and its fitting set contains official-test molecules. It is a self-contained
  scaffold-disjoint resplit and is internally leakage-free, but it is not held out
  relative to the descriptive analyses that read official test labels
  (`LEAKAGE_AUDIT.md`), and it is therefore reported as a stress test rather than as an
  independent confirmation.
* Across-target intervals resample whole clusters weighted by cluster size, so the
  interval brackets the **mean over targets**, matching the point estimate. Cluster
  sizes are 7, 6, 4, 3, 2, 2 and six singletons, so this matters: for the Tanimoto-SVR
  comparison the mean over targets is -0.0228 while the mean of cluster means is
  -0.0295. Equal-weight cluster intervals are reported alongside in the CSVs.
* The entire audit reproduces bit-identically on macOS/arm64 (Python 3.12, numpy 1.26,
  pandas 2.2, scikit-learn 1.10) and Linux/x86-64 (Python 3.13, numpy 2.5, pandas 3.0,
  scikit-learn 1.9). The 16-test suite passes on both.

## 2. Representation collisions are real and quantitatively negligible

For a representation phi and any deterministic predictor f = g(phi), f emits one value
per equivalence class of phi, so on an evaluated set T

&nbsp;&nbsp;&nbsp;&nbsp;MSE_T(f) >= (1/|T|) * sum_g |g and T| * Var(y over g and T),

attained by the oracle predicting each class mean. The bound is driven entirely by
collisions, holds for every deterministic model whose input is exactly phi(x), and does
not extend to a model reading anything further.

| representation | collision groups | RMSE floor, test | RMSE floor, cliff subset |
|---|---|---|---|
| MACCS (166 keys) | 5 446 | 0.1120 | 0.1191 |
| ECFP r=1, 2048 bits, binary | 2 409 | 0.0441 | 0.0448 |
| **ECFP r=2, 2048 bits, binary** (in use) | **308** | **0.0080** | **0.0046** |
| ECFP r=2, counts | 79 | 0.0044 | 0.0017 |
| ECFP r=3, binary | 80 | 0.0015 | 0.0005 |
| descriptors / canonical graph | 0 | 0 | 0 |

Against an observed cliff RMSE near 0.78, the floor for the configuration in use is
**0.0046**, and **26 of 30 targets have a floor of exactly zero**. Collisions do not
explain cliff error. They matter for low-resolution representations: MACCS carries
0.119.

Decomposing the 308 molecule-level collision groups by recomputing the fingerprint
unfolded:

| cause | groups | molecules | groups > 1 log | max range | remedy |
|---|---|---|---|---|---|
| **binarisation** (same substructure set, different counts) | **229** | 522 | 31 | 2.70 | use counts |
| representation (identical multisets at r=2) | 74 | 148 | 18 | 2.04 | larger radius, or a graph |
| hashing (distinct keys folded together) | 5 | 10 | **0** | 0.59 | a wider vector |

**Folding is irrelevant**: widening 2048 to 8192 bits moves the floor from 0.0080 to
0.0074 and removes no harmful group. The lever is counts and radius, not width.

This is a *molecule-level* measurement -- two distinct molecules receiving an identical
whole vector -- and must not be confused with the *bit-level* collision rates of Li et
al. 2026 (11-75% at 512 bits, 1-23% at 2048). Bits collide often while complete
vectors rarely coincide; both are true.

## 3. The benchmark's cliff pairs are not similar in the space models use

Over all **28 628** official cliff pairs:

| quantity | value |
|---|---|
| median Tanimoto of cliff pairs in the model's 2048-bit ECFP | **0.657** |
| share with Tanimoto >= 0.9 | **2.4%** |
| share with Tanimoto < 0.5 | 14.0% |
| flagged by the Levenshtein measure | **77.5%** |
| flagged by the generic-framework measure | 40.9% |
| flagged by the ECFP measure | **2.6%** |

Only one pair in forty is near-identical in the fingerprint a model consumes; most are
similar as SMILES *strings*. **This does not change what is measured**: re-deriving the
cliff subset inside the model's own space, with the threshold calibrated per target to
match the number of similar pairs, leaves the gap at 1.199 against 1.201. The rule
mischaracterises the subset's contents without changing the metric. The general point
that cliff identity depends on the representation is due to Dabrowski-Tumanski et al.
(arXiv:2605.30831).

## 4. The cliff/non-cliff error ratio is a property of the benchmark, not of the method

Per-target ratios, each with its own cliff fraction and exact non-cliff reconstruction:

| method | protocol | macro cliff RMSE | mean per-target ratio |
|---|---|---|---|
| our Tanimoto SVR | ours, 70% fitting | 0.782 | **1.2411** |
| plain local-mean predictor (16 neighbours) | same | -- | **1.2448** |
| GraphCliff, released checkpoints | authors', 90% fitting | 0.7569 | **1.2620** |
| GraphCliff, retrained from scratch | authors' | 0.8073 | 1.2493 |
| ACANet, released per-target results | authors', nested CV | 0.7324 | **1.2478** |

Three independent implementations -- one fingerprint model of ours, one published graph
model, and one graph model whose loss reads the label gaps directly -- land in a band of
**1.21 to 1.26**. That band covers these six predictors only; measured across 22 on the
frozen test partition it is wider, and the paragraph after next states it as measured. The ratio is statistically indistinguishable between our tuned kernel
model and a crude similarity-weighted average of 16 training labels: the paired
per-target difference is **-0.0037, cluster interval [-0.0444, +0.0237]**. An earlier
version of this table quoted 1.2107 for both, which was the ratio of macro-averaged
RMSEs rather than the mean of per-target ratios; only the latter is consistent with the
per-target intervals, and the correction is recorded in `RESEARCH_HISTORY.md` H10. This
establishes without any circularity that the quantity measures the data and the metric
rather than the model. The fitted model beats the local mean by only 7.7%
(RMSE 0.6912 against 0.7486), while winning on 27/30 targets.

**Measured on the frozen test partition across 22 predictors, the band is wider than the
six-predictor comparison above suggested, and must be quoted as measured**
(180/180 cells per family, 30 targets, 3 seeds, `results/frozen_test/table_frozen_ratios.csv`):

| protocol | lowest ratio | highest ratio | bulk of the 22 |
|---|---|---|---|
| official | 1.1297, Local-KRR | 1.2973, 1-nearest-neighbour | 1.21 to 1.27 |
| scaffold | 1.0770, Local-KRR | 1.1985, extra trees | 1.13 to 1.19 |

Two things follow. The invariance is **real but not absolute**: 22 predictors whose cliff
RMSE differs by far more land inside a band roughly 0.17 wide on official, and the
11 fingerprint-family methods -- which include every model anyone would deploy -- span
1.2142 to 1.2973. But the extremes are informative and were missed earlier: the lowest
ratio belongs to a kernel method fitted locally and the highest to a bare 1-nearest-
neighbour rule, and since both are local predictors, locality alone does not order the
ratio. No mechanism is offered for the spread, and none should be read into it. The honest
claim is that **the ratio is largely, not wholly, insensitive to the predictor**, which is
enough to defeat its use as a measure of a model's cliff competence but is not a claim that
every model is equivalent.

The ratio varies by a factor of three across targets for the same method (0.794 to
2.491 for GraphCliff; two targets have cliff compounds *easier* than non-cliff), and
that variation is significantly predicted by the cliff fraction, in the direction a
label-conditioned selection model requires:

| source of per-target numbers | Pearson r | p |
|---|---|---|
| GraphCliff, released checkpoints | **-0.468** | 0.009 |
| GraphCliff, retrained | **-0.516** | 0.0035 |
| ACANet, released results | **-0.365** | 0.047 |

## 5. Why: conditioning on the outcome, and local averaging

The cliff label is computed from the label being predicted. Taking the regression
function locally constant over a similar pair, y = mu + e with e ~ N(0, sigma^2), and a
predictor that recovers mu, the cliff event constrains u = e_i - e_j alone, so with
v = e_i + e_j independent of u and e_i = (u+v)/2,

&nbsp;&nbsp;&nbsp;&nbsp;E[e_i^2 | cliff] = sigma^2 (1 + Q/2),&nbsp;&nbsp;Q = a phi(a)/(1 - Phi(a)),&nbsp;&nbsp;a = tau/(sigma sqrt 2),

and, since the experiments report cliff against *non-cliff* rather than overall error,

&nbsp;&nbsp;&nbsp;&nbsp;RMSE_cliff / RMSE_noncliff = sqrt[ (1+Q/2)(1-p) / (1 - p(1+Q/2)) ],&nbsp;&nbsp;p = 2(1-Phi(a)).

Monte Carlo reproduces the closed form to three decimals. A pure-noise null matching the
observed cliff fraction of 0.381 yields ratios of **1.62 to 2.35**, above the observed
1.21: selection on noise alone *over*-predicts the gap, because an idealised predictor
carries no error of its own. Adding cliff-independent model error f ~ N(0, sigma_f^2),
with RMSE^2 = sigma^2 + sigma_f^2, reproduces all three observables at
sigma = 0.325-0.350, sigma_f about 0.60, and a neighbourhood size of 20-34.

Tightening this into a test, the neighbourhood size is **measured** per target rather
than fitted. The consensus-graph degree of every molecule is recomputed from the
structures under the benchmark's own three-channel rule: mean 5.27 neighbours, median 3,
and **22% of molecules with no neighbour at all** (per-target mean degree spans 0.85 to
12.23). The selection moments are then integrated by Gauss-Legendre quadrature over the
shared focal error and the empirical degree distribution, so nothing is left free except
the noise level, which is solved per target to match that target's cliff fraction
exactly. The ratio is then a prediction with no remaining freedom
(`results/descriptive/dev_degree_null.csv`, 30 of 30 targets solved):

| quantity | value |
|---|---|
| observed cliff/non-cliff ratio, mean over targets | 1.2411 |
| predicted ratio | **1.2733** |
| signed residual | **+0.0322** |
| mean absolute residual | 0.1226 |
| correlation with the observed per-target ratio | **+0.761** (p < 0.0001) |
| implied label noise, median | **0.525** log units (IQR 0.504-0.550) |
| cliff fraction reproduced | exactly, by construction |

An earlier Monte-Carlo version of this test, which fitted the neighbourhood size instead
of measuring it and ignored zero-degree molecules, over-predicted the ratio by +0.115
with a correlation of 0.739. Measuring the degree distribution and integrating exactly
reduces the over-prediction to **+0.032**, that is 2.6% of the observed value, and the
implied noise rises to 0.525 — which is within 0.011 of the 0.514 measured directly from
ChEMBL replicate pairs on the same targets (section 6).

**A prediction that is confirmed but not specific.** The theory also requires the ratio
to fall as the cliff fraction rises, and it does, on per-target numbers we did not
produce:

| source | Pearson r | p |
|---|---|---|
| GraphCliff, released checkpoints | -0.468 | 0.009 |
| GraphCliff, retrained | -0.516 | 0.0035 |
| ACANet, released results | -0.365 | 0.047 |

**This is weaker evidence than we first claimed.** A control run afterwards found that a
stratification using no labels at all -- the ratio of top-quartile to bottom-quartile
error across neighbourhood label dispersion -- shows the *same* dependence on the cliff
fraction, in fact slightly stronger (r = -0.470, p = 0.0087 on the official split). Since
that stratification involves no conditioning on the evaluated label, the correlation
cannot be specific to label-conditioned selection: both are consistent with targets whose
activity landscapes are more heterogeneous having simultaneously more cliffs and smaller
contrasts between easy and hard subsets. The correlation is therefore reported as
consistent with the account, not as independent confirmation of it
(`RESEARCH_HISTORY.md` H18). What still supports the account specifically is the closed
form and its quantitative fit with a measured degree distribution.

The same method on the same data gives ratios from 0.794 to 2.491 across targets, and
two targets have cliff compounds *easier* than non-cliff ones.

The mechanism, measured without circularity: the model departs from the neighbourhood
mean **less** on cliff compounds (0.3351) than elsewhere (0.3686), a ratio of 0.909,
while cliff compounds deviate from that mean 1.34 times more. The model is least
adventurous exactly where deviation is required. Local label dispersion is *not* the
explanation: it is nearly equal for cliff and non-cliff molecules (1.09x), and
stratifying on it moves the gap the opposite way from the naive expectation -- the ratio
is largest in the least dispersed quartile (1.30) and smallest in the most (1.03).

**What this licenses, and what it does not.** A model containing no structure-activity
discontinuity anywhere reproduces the observed cliff fraction, ratio and overall error
simultaneously. **The ratio therefore cannot by itself be read as evidence of discontinuity**,
because at least one account without any discontinuity reproduces it. That is a statement about
what the metric can discriminate, not a demonstration that selection is the cause.

Stated as the scope of the claim, so that no stronger reading is available:

* **Established.** Conditioning a subset on the quantity being predicted is *sufficient* to
  produce an inflation of the observed size, under the stated assumptions, and the resulting
  closed form fits the measured data with no free parameter beyond a per-target noise level that
  is pinned by that target's own cliff fraction.
* **Not established.** That selection is the actual mechanism, that it is the only one, or that
  any particular share of the gap is attributable to it. No causal share is claimed, and none can
  be read off these results.
* **Why not.** Competing accounts are not excluded; the fit is not robust to the noise
  distribution, with the cross-target correlation collapsing from 0.737 to 0.053 under
  heavy-tailed noise; the per-target implied noise does not track the per-target measured noise
  (r = 0.169, p = 0.52); and the cross-target correlation the theory predicts is reproduced by a
  stratification that involves no label conditioning at all (`RESEARCH_HISTORY.md` H18), so that
  correlation is consistent with the account rather than specific to it.

It does not follow that real activity cliffs are noise. Real discontinuities exist; what the
evidence here shows is that this particular metric cannot distinguish them from selection.

## 6. Noise level: consistent in aggregate, not resolved per target

The noise implied by the cliff metric is robust to the simulation's assumptions --
across ten assumption sets (Student t with 3 and 5 degrees of freedom, a 90/10 Gaussian
mixture, lognormal heteroscedasticity, neighbour correlations of 0.3 and 0.6, and
cliff-dependent model error) the median implied sigma stays between **0.456 and 0.559**
log units.

Measuring noise directly from ChEMBL instead succeeds on **17 of 30 targets** once
bit-identical cross-document pairs are excluded; the median share of such ties is 0.223
and reaches 0.94, which is the confound Kramer et al. removed by hand.

| | median | interquartile range |
|---|---|---|
| measured from ChEMBL replicate pairs | **0.514** | 0.417 - 0.628 |
| inferred from the cliff metric (quadrature, measured degrees) | **0.519** | 0.510 - 0.536 |

The levels agree closely -- 0.519 inferred against 0.514 measured on the same 17
targets, a mean difference of **+0.011** -- and both sit inside Kramer et al.'s published
range (mean 0.44, median 0.34, s.d. 0.54 pKi). The per-target variation still does not
agree: **r = +0.169, p = 0.52** (Spearman +0.130),
the inferred value is nearly constant, and the five EC50 targets carry the highest
measured noise without the inference reproducing it. The magnitude may be quoted as
consistent; the method is not a noise estimator.

## 7. No available representation or architecture repairs the gap

One model (random forest) across eight representations, plus three reference models;
paired per-target differences in cliff RMSE against RF on ECFP r=2 binary. **Partition:
validation, 30 of 30 targets, official protocol, seed 42.** The frozen test arm, now
complete, follows below and agrees (`PROVENANCE.md`):

| method | delta cliff RMSE | naive interval | cluster interval | significant |
|---|---|---|---|---|
| SVR-Tanimoto, same representation | -0.023 | [-0.039, -0.002] | [-0.042, -0.003] | yes -- a *model* change |
| ECFP r=2 **counts** | -0.003 | [-0.010, +0.004] | [-0.011, +0.006] | **no** |
| atom-pair counts | -0.002 | [-0.025, +0.018] | [-0.020, +0.009] | no |
| ECFP r=3 binary | +0.003 | [-0.006, +0.014] | [-0.006, +0.011] | no |
| FCFP r=2 | +0.011 | [-0.013, +0.037] | [-0.011, +0.025] | no |
| RDKit descriptors | +0.024 | [+0.007, +0.042] | [-0.001, +0.040] | **naive only** |
| ECFP r=1 | +0.030 | [+0.014, +0.047] | [+0.014, +0.043] | yes, worse |
| MACCS | +0.048 | [+0.022, +0.076] | [+0.021, +0.072] | yes, worse |

**The frozen test arm confirms this, 180/180 cells, both protocols**
(`results/frozen_test/table_frozen_paired.csv`, figure `figures/fig_representations_frozen.png`). Paired
cliff-RMSE differences against the same reference, cluster intervals, test partition:

| method | official | scaffold |
|---|---|---|
| SVR-Tanimoto, same representation | **-0.0234** [-0.0336, -0.0161], 25/30 | **-0.0217** [-0.0314, -0.0107], 20/30 |
| ECFP r=2 counts | -0.0076 [-0.0161, +0.0008], 24/30 | -0.0032 [-0.0110, +0.0041], 19/30 |
| atom-pair counts | +0.0155 [-0.0097, +0.0414] | +0.0029 [-0.0052, +0.0092] |
| ECFP r=3 binary | +0.0015 [-0.0014, +0.0045] | +0.0064 [+0.0036, +0.0098], worse |
| FCFP r=2 | +0.0142 [+0.0028, +0.0250], worse | +0.0167 [+0.0059, +0.0261], worse |
| RDKit descriptors | +0.0237 [-0.0103, +0.0533] | +0.0227 [+0.0125, +0.0319], worse |
| ECFP r=1 | +0.0172 [+0.0087, +0.0222], worse | +0.0141 [+0.0039, +0.0231], worse |
| MACCS | +0.0535 [+0.0235, +0.0785], worse | +0.0454 [+0.0192, +0.0611], worse |

The only method that significantly beats the reference on the test partition is a **model**
change on the identical representation, on both protocols. Counts remain the one
representation whose interval crosses zero, which is the same answer the development arm
gave and the one the collision analysis predicts. The development conclusion therefore
survives a held-out test.

No sufficiently rich representation beats the reference; only impoverished ones are
worse. Count fingerprints, which remove about three quarters of molecule-level
collisions, give an interval crossing zero -- independent confirmation of section 2 by a
different route. Total spread across all eleven methods is 10.4%.

Residual correction, against the validation-selected global model. **Partition:
validation, 30 of 30 targets, three seeds**, cluster intervals matched to the
mean-over-targets estimand:

*Official protocol (reference: Global-selected, cliff RMSE 0.7631)*

| method | cliff RMSE | delta | cluster interval | wins | significant |
|---|---|---|---|---|---|
| **Residual-adaptive** | 0.7597 | **-0.0034** | [-0.0059, -0.0011] | 20/30 | **yes** |
| **Residual-heterogeneity** (the candidate) | 0.7599 | **-0.0032** | [-0.0054, -0.0011] | 19/30 | **yes** |
| Global + k-NN blend | 0.7635 | +0.0004 | [-0.0025, +0.0036] | 15/30 | no |
| SVR | 0.7646 | +0.0015 | [-0.0024, +0.0057] | 5/30 | no |
| Ensemble | 0.7710 | +0.0079 | [+0.0030, +0.0117] | 9/30 | yes, worse |
| Random forest | 0.7905 | +0.0274 | [+0.0202, +0.0332] | 3/30 | yes, worse |
| Residual-fixed | 0.8003 | +0.0372 | [+0.0255, +0.0485] | 0/30 | yes, worse |
| Nearest reference | 1.0119 | +0.2488 | [+0.2189, +0.2704] | 0/30 | yes, worse |

*Scaffold protocol (reference 0.8455)*

| method | cliff RMSE | delta | cluster interval | wins | significant |
|---|---|---|---|---|---|
| Global + k-NN blend | 0.8405 | -0.0049 | [-0.0091, +0.0002] | 15/30 | no |
| Residual-heterogeneity | 0.8448 | -0.0006 | [-0.0045, +0.0040] | 19/30 | **no** |
| Residual-adaptive | 0.8450 | -0.0005 | [-0.0044, +0.0039] | 16/30 | no |
| Residual-fixed | 0.9130 | +0.0675 | [+0.0493, +0.0825] | 0/30 | yes, worse |

**Corrected conclusion.** On the official protocol with the complete 30-target data the
adaptive and heterogeneity-gated corrections are **statistically significant** improvements
over the global model, which an earlier partial run (24 targets) had reported as
indistinguishable. The effect is nonetheless **practically negligible**: 0.0034 log units
against a baseline of 0.7631, a relative improvement of **0.45%**, far below the 0.085
seed-to-seed spread of the same quantity, and it does not survive the scaffold protocol
(-0.0006, interval spanning zero). Unconditional correction remains clearly harmful
(+0.037 official, +0.068 scaffold). The paired design over shared splits is what makes an
effect this small detectable at all; it is not a difference a chemist would notice.

**And on the frozen test partition the sign reverses.** The same two corrections, carrying
their validation-selected hyperparameters to the held-out test partition (180/180 cells,
`results/frozen_test/table_frozen_paired.csv`), are **significantly worse** than the global model they
correct:

| method | official, test | scaffold, test |
|---|---|---|
| Residual-adaptive | **+0.0044** [+0.0018, +0.0079], 14/30 | +0.0026 [-0.0024, +0.0103], 11/30 |
| Residual-heterogeneity | **+0.0048** [+0.0019, +0.0085], 11/30 | +0.0024 [-0.0021, +0.0093], 13/30 |
| SVR, fixed, no selection | **-0.0042** [-0.0076, -0.0021], 12/30 | -0.0058 [-0.0108, +0.0002], 11/30 |
| Ensemble | +0.0002 [-0.0057, +0.0068], 15/30 | -0.0014 [-0.0051, +0.0018], 18/30 |

A development gain of -0.0034 becomes a test loss of +0.0044 on the same protocol, both
intervals excluding zero. The correction does not merely fail to help; **it transfers
negatively**, which is what a frozen evaluation exists to detect and which no amount of
development-partition evidence would have revealed. Two further details are worth stating
because they are unflattering in the same direction: a fixed SVR with no per-target
selection *beats* the validation-selected global model on test (-0.0042), so the
per-target selection procedure itself overfits the validation partition; and the practical
magnitudes throughout remain under 1% of baseline. The pre-registered constructive claim
of this project is therefore **refuted on held-out data**, and `RESEARCH_HISTORY.md` H22
records it.

## 8. Constructive result: unreliability is partly predictable, cliff membership is not

Split-conformal intervals at nominal 0.90, official split, cluster intervals:

| scale | coverage | on cliff compounds | on tight-80 | mean width | **interval score** |
|---|---|---|---|---|---|
| similarity + local residual | 0.901 | 0.831 | 0.746 | 2.219 | **2.899** |
| local dispersion | 0.901 | 0.853 | 0.794 | 2.258 | 2.944 |
| local residual | 0.903 | **0.864** | 0.809 | 2.321 | 3.032 |
| **similarity only** | 0.897 | **0.800** | **0.641** | 2.318 | 3.059 |
| constant width | 0.898 | 0.852 | 0.809 | 2.262 | 3.106 |
| learned error model | 0.901 | 0.847 | 0.760 | 2.453 | **3.170** |

An adaptive scale lowers the Winkler interval score by **6.6%** relative to constant
width, so the gain is real on a proper scoring rule and not bought with width.
**A similarity-based scale -- the standard applicability-domain heuristic -- is the worst
option for cliff compounds** (0.800, and 0.641 on the representation-consistent subset),
because cliff molecules are *more* similar to the training set than average, so the
heuristic narrows intervals exactly where it should widen them. The learned difficulty
model has the worst interval score of all: wider, with no gain in conditional coverage.
Every scale under-covers the tight-80 subset substantially.

Label-free difficulty signals rank errors modestly but reliably: ensemble spread
|rho| = **0.304** [0.271, 0.337], local dispersion 0.284 [0.246, 0.297], local absolute
residual 0.253 [0.221, 0.267].

Setting aside the predictions flagged as least reliable by the learned error model,
before any measurement exists:

| retained | MAE | gain | oracle gain |
|---|---|---|---|
| 100% | 0.5226 | -- | -- |
| 90% | 0.4997 | +4.4% | +21.2% |
| 80% | 0.4820 | +7.8% | +34.5% |
| 70% | 0.4672 | +10.6% | +45.2% |
| 50% | 0.4377 | +16.3% | +62.9% |

Unreliability is partly predictable: a 16% error reduction at half coverage, about a
quarter of what an oracle with knowledge of the errors achieves.

**Does discarding concentrate cliff compounds? This depends entirely on the signal, and
an earlier version of this document got it wrong** by testing only the learned error
model and generalising (see `RESEARCH_HISTORY.md` H9). Evaluating every signal, with the
orientation fixed on validation and fractional retention for values tied at the cut
(`results/development/table_signal_enrichment.csv`), discarding the hardest half changes the cliff
share of the discarded set by:

| signal | change in cliff share | cluster interval |
|---|---|---|
| local dispersion, k=5 | **+5.3 pp** | [+3.3, +7.8] |
| local dispersion, k=16 | **+5.1 pp** | [+3.1, +8.3] |
| local absolute residual, k=50 | +3.6 pp | [+1.9, +5.8] |
| local cliff density, k=5 | +3.3 pp | [+1.4, +5.9] |
| learned error model | +0.2 pp | [-1.1, +1.9] |
| random-forest ensemble spread | -0.9 pp | [-2.2, +1.0] |
| nearest-neighbour similarity | **-8.7 pp** | [-10.2, -7.1] |
| mean similarity, k=16 | **-11.0 pp** | [-12.6, -9.5] |
| mean similarity, k=5 | **-11.9 pp** | [-14.1, -10.3] |

Eleven of twenty-one signals significantly concentrate cliff compounds in the discarded
set, led by local label dispersion at about five percentage points on a base rate of
35.5%. The learned error model and the ensemble spread do not, which is why the earlier
single-signal test produced the opposite conclusion. And four signals significantly do
the reverse: **filtering by structural similarity actively retains cliff compounds**,
by up to twelve percentage points. That is the same failure as in the interval table,
now at the level of candidate selection: cliff compounds are closer to the training set
than average, so a similarity filter keeps precisely the molecules it should flag.

The practical reading: a dispersion-based filter both lowers average error and modestly
enriches the discarded set for cliff compounds, while the more familiar
similarity-based applicability domain lowers average error but moves cliff compounds the
wrong way. The enrichment is real but small — five points on a 35.5% base — so it
reduces rather than removes exposure to cliffs.

## 9. Reproducibility of published baselines

GraphCliff's released checkpoints, evaluated here, reproduce the paper almost exactly:
macro RMSE **0.6645** against 0.665, cliff RMSE **0.7569** against 0.757, and a
reconstructed non-cliff RMSE of **0.6137** against their reported 0.619 -- which also
validates the per-target reconstruction used in section 4. Retraining with the authors'
own script and default settings, which `run.sh` confirms are the published settings,
gives **0.7136 / 0.8073** -- about 7% worse on both. The repository states that the
published numbers are reproduced from the checkpoints without retraining, so the
difference is single-run training variance or checkpoint selection, not an error.
ACANet's released per-target results give macro RMSE **0.6465** against the paper's
0.646, and it beats GraphCliff on cliff RMSE for 24 of 30 targets.

## 10. Post-hoc recombination cannot help, and a prospective metric that discriminates better

### 10.1 An impossibility result for post-hoc correction

Let f be a fitted model and mu the similarity-weighted mean of the k = 16 nearest fitting
labels. For the one-parameter family y_lambda = f + lambda (f - mu), on any evaluated set
S with residual r = y - f and deviation d = f - mu,

&nbsp;&nbsp;&nbsp;&nbsp;MSE_S(lambda) = MSE_S(0) - 2 lambda C_S + lambda^2 V_S,&nbsp;&nbsp;
C_S = mean_S[r d],&nbsp;&nbsp;lambda*_S = C_S / V_S.

Measured on the frozen test predictions, 90/90 cells per protocol, 30 targets, three seeds:

| subset | lambda*, official | lambda*, scaffold |
|---|---|---|
| cliff | **+0.024** [-0.139, +0.194] | **-0.288** [-0.408, -0.182] |
| non-cliff | -0.307 [-0.413, -0.249] | -0.309 [-0.435, -0.238] |
| all | -0.204 [-0.282, -0.149] | -0.296 [-0.411, -0.225] |

On the scaffold protocol the optimal coefficient inside the cliff subset is not merely
indistinguishable from zero but **significantly negative**, with C_cliff = -0.046
[-0.064, -0.026]: the best move is to shrink *toward* the neighbourhood mean, the exact
opposite of the pre-registered prediction. On both protocols no positive coefficient
improves both subsets at once for the large majority of targets (29/30 official,
25/30 scaffold).

**Inside the cliff subset the model's departure from its neighbourhood is uncorrelated
with the label's departure** (C_cliff = -0.003), so there is nothing to amplify: the base
model is already optimal **within this one-parameter family** on the cliff subset. This refutes a
pre-registered prediction of ours that amplification would help (`docs/protocols/PROTOCOL_FRONTIER.md`,
`RESEARCH_HISTORY.md` H15). On the non-cliff subset a 31% shrinkage toward the
neighbourhood mean would help, so the model's departures from local averaging are, on
balance, noise.

Widening the family to the best **affine** combination a f + b mu + c, fitted by an oracle
**directly on the evaluated subset** -- which no legitimate method may do -- gains 4.01%
of cliff RMSE on the official split and 6.56% on the scaffold split, and gains almost
exactly as much on the non-cliff subset (3.32% and 5.00%). The attainable gain is therefore **not cliff-specific**: it is ordinary recalibration.

**Scope of this claim, stated narrowly.** What is established is a bound on **affine
recombinations of these two specific predictors**, a global fingerprint model and a
similarity-weighted local mean, with the coefficients free and fitted by an oracle on the
evaluated subset. Within that family there is no cliff-specific leverage, which covers our
own residual correction and the global/local blends it belongs to. It does **not** bound
non-linear post-hoc corrections, corrections using additional inputs, per-molecule or
per-stratum coefficients, or anything learned during training. It is a result about one
family, verified on one benchmark, not an impossibility theorem for cliff prediction.

Consistent with the narrow reading, ACANet's learned representation dominates its own
fingerprint baseline on both subsets within its own protocol, so new information clearly
can help even though recombining old information cannot.

### 10.2 A prospective stratification discriminates difficulty better than the cliff label

Define, for a test molecule, the neighbourhood label dispersion h(x) = the
similarity-weighted standard deviation of the k = 16 nearest **fitting** labels. It uses
the test molecule's structure and the training labels only, never its own label, so it is
computable before any assay.

**The comparison must be made at matched subset size.** An earlier version of this section
contrasted the top-versus-bottom quartile spread (1.76x) with the cliff/non-cliff ratio
(1.21x), which is not a fair comparison: quartiles contrast the extreme 25% against the
extreme 25% and discard the middle half, whereas the cliff subset is 36% of the test set
contrasted against its own complement. Redone at **identical subset sizes** — for each target the hardest fraction by h is taken
to be exactly that target's own cliff fraction, and contrasted with the remainder
(**frozen test partition, 180/180 cells, both protocols complete**,
`results/frozen_test/table_ndse_matched.csv`):

| protocol | cliff / non-cliff (uses the test label) | h-hard / h-easy (label-free, same sizes) | paired difference |
|---|---|---|---|
| official | 1.2142 [1.1660, 1.2842] | **1.4724** [1.3697, 1.5781] | **+0.2582** [+0.1207, +0.3669] |
| scaffold | 1.1823 [1.1183, 1.2604] | **1.3347** [1.2935, 1.3715] | **+0.1524** [+0.0919, +0.2073] |

At equal subset size a statistic that never sees the evaluated label separates error
**significantly better** than one computed from it, on both protocols. The two subsets are
substantially different molecules: only **42.3%** of cliff compounds fall inside the h-hard
subset on the official protocol, 39.1% on scaffold.

**The statistic is label-free; the matched sizing is not.** h(x) consumes the test
molecule's structure and the *fitting* labels only, so its value is computable before any
assay. But the matched arm takes each group's **size** from the observed cliff fraction,
and that fraction is a function of the test labels. The matched arm is therefore a
fair-comparison device — it is the only way to hold the contrast shape fixed — and **not a
deployable selection procedure.** The two must not be conflated.

**A prospective arm separates the two, and the conclusion holds — but the first version of
that arm was not label-free.** Declared in `docs/protocols/PROTOCOL_NDSE.md` section 7 before it was
computed, the arm fixes each target's hard fraction from the cliff fraction among that
target's **non-test** molecules. It was described as using no test label at any point, and
that was wrong: the published `cliff_mol` column labels a molecule a cliff compound when
*any* partner in the whole dataset forms a cliff pair with it, and the partner may be a test
molecule, so a non-test molecule's published label can be switched on by a test potency
(`LEAKAGE_AUDIT.md` section F states the general fact; `RESEARCH_HISTORY.md` H24 records the
oversight). The dependency is small but systematic: 2.97% of non-test molecules carry a label
that only a test partner supports, and the published non-test cliff fraction is inflated by
+0.0296, that is 8.3% of the cliff subset. Alamri et al. 2026 report the same leak
independently and withdraw 9.7% of training cliff labels when they recompute them inside the
training partition.

**Repaired by recomputing the cliff labels inside the non-test subset alone**, and separately
by sizing the groups at fractions fixed a priori, which depend on no label at all. All seven
sizing rules give the same answer (frozen test partition, 180/180 cells,
`results/frozen_test/table_ndse_matched.csv`, `results/frozen_test/ndse_sizing_sensitivity.csv`):

| sizing of the hard subset | depends on test labels | official | scaffold |
|---|---|---|---|
| observed cliff fraction (matched arm) | directly | +0.2582 [+0.1207, +0.3669] | +0.1524 [+0.0919, +0.2073] |
| published non-test fraction | indirectly | +0.2570 [+0.1232, +0.3614] | +0.1698 [+0.1154, +0.2175] |
| **non-test fraction, labels restricted to non-test** | **no** | **+0.2617 [+0.1305, +0.3695]** | **+0.1603 [+0.1003, +0.2125]** |
| fixed 0.20 / 0.25 / 0.3333 / 0.50 | no | +0.2601 to +0.2858, all excluding zero | +0.1609 to +0.2028, all excluding zero |

The leakage-free arm is the one to quote. Every table carries
`sizing_depends_on_test_labels` with values `direct`, `indirect` and `none`, so the arms can
never be quoted interchangeably.

**The result does not depend on which predictor is scored.** The contrast was recomputed for
all eleven fingerprint-family predictors on the frozen test partition, with leakage-free
sizing and with the difficulty signal joined to the predictions **on the canonical structure**
rather than by row position (`results/frozen_test/ndse_predictor_robustness.csv`). All 22
predictor-protocol readouts are positive and all 22 intervals exclude zero, from +0.0782
(Residual-fixed, scaffold) to +0.3583 (1-nearest-neighbour, scaffold). The advantage is
largest for the crudest predictors, which is what the account in section 5 implies.

**The pre-registered monotonicity claim N1 holds on held-out data.** Macro RMSE across h
quartiles is 0.4994 / 0.6097 / 0.7096 / 0.8840 on the official protocol (Q4/Q1 = 1.770,
23 of 30 targets individually monotone) and 0.6122 / 0.7381 / 0.8362 / 0.9620 on the scaffold
one (1.571, 22 of 30) — `results/frozen_test/ndse_quartile_monotonicity.csv`.

The ranking of methods also differs: Spearman correlation between the cliff-RMSE ranking
and the top-quartile h ranking is 0.864 (official) and 0.709 (scaffold), and under the
scaffold protocol the two metrics disagree on which method is best.

**Independent confirmation, on a different property domain.** The arm declared in
`docs/protocols/PROTOCOL_NDSE.md` section 5 used the ten ADMET regression sets redistributed with ACANet,
which share no target, assay or campaign with MoleculeACE. Six of the ten gave degenerate
cliff subsets, because a tenfold-gap rule does not port across property scales — itself a
limitation of the cliff formalism worth recording. On the four usable sets
(`report/table_ndse_external_admet.csv`):

| dataset | n (test) | cliff fraction | cliff ratio | h-matched ratio | difference |
|---|---|---|---|---|---|
| Caco2 | 182 | 0.066 | 1.266 | 1.699 | +0.433 |
| FreeSolv | 129 | 0.775 | 1.070 | 1.514 | +0.444 |
| HemoTox | 164 | 0.220 | 1.648 | 1.691 | +0.043 |
| Sol | 224 | 0.531 | 1.043 | 1.425 | +0.382 |

Primary endpoint, paired difference **+0.3256**, bootstrap 95% interval
**[+0.1404, +0.4387]** over four datasets, with **4 of 4** pointing the same way, against
+0.2582 matched and +0.2617 leakage-free prospective on the benchmark. The share of cliff
compounds inside the h-hard subset is 0.440, close to the benchmark's 0.423. Under the same
leakage-free sizing used on the benchmark — cliff labels recomputed inside each dataset's
non-test subset — the endpoint is **+0.3583 [+0.1351, +0.5255]**, again 4 of 4
(`results/external/table_ndse_external_admet_v2.csv`). A bootstrap over four units is weak and the
endpoints are not potency, so this is consistent independent support rather than a strong
confirmation.

Two caveats belong with it. The read-out was first produced by a script that was never saved;
`src/activity_cliff/analysis/external_ndse_readout.py` now regenerates it from the stored per-molecule artefacts and
reproduces the published table to `rtol = 1e-9` (`RESEARCH_HISTORY.md` H26). And the
pre-registered **secondary** endpoint of `docs/protocols/PROTOCOL_NDSE.md` section 5, monotonicity of error
across h quartiles, **fails on all four external datasets**, where it holds on the benchmark.
Sizing these external groups at a fixed quarter rather than at the matched size also does not
resolve (+0.0510 [-0.0415, +0.1324]), which is expected rather than contradictory: the
external cliff fractions run from 0.066 to 0.775, so a fixed quarter is not a size-matched
contrast against the cliff subset on these data.

**One pre-registered claim for this metric failed.** We expected it to escape the
dependence on the cliff fraction that the cliff ratio shows. It does not: the
top-to-bottom quartile ratio correlates with the cliff fraction at r = -0.470
(p = 0.0087), slightly more strongly than the cliff ratio's -0.364. The dependence is a
property of target composition rather than of label conditioning. This both weakens our
earlier use of that correlation as evidence (section 5) and limits what the replacement
fixes: it is prospective, better matched to error and independently supported, but it is
not free of landscape-composition effects.

### 10.3 Relation to the closest prior work

Rewritten 2026-12-13 after the final independent audit read the primary sources instead of
relying on earlier summaries of them. An earlier version of this section claimed more than
the sources support, in two directions: it understated what was already published, and it
accused one of the works of self-contradiction on evidence that does not carry that weight.

**The statistic is prior art, on this benchmark.** K. Harish, "Local structure-activity
landscape roughness detects the activity-cliff failure mode that standard QSAR reliability
methods miss" (Research Square `rs-10071162/v1`, 9 July 2026) defines a *neighbourhood
activity dispersion* `D(i) = std{y_j : j in N_k(i)}` over a test compound's nearest
**training** compounds, states that it is computable before any assay of the query, and
evaluates it on the same 30 MoleculeACE targets. Our h(x) is the similarity-weighted version
of the same construction. Several of our results are therefore independent replications and
must be cited as such: his median Spearman correlation of 0.28 between dispersion and
per-compound error against our 0.284; his finding that the distance-based applicability
domain flags cliffs at ROC-AUC 0.35, that is inverted, against our -8.7 to -11.9 percentage
points for similarity filters; his finding that ensemble variance is at chance on cliffs
against our -0.9 pp; his roughness-conditioned conformal intervals restoring cliff coverage
where similarity-based scales do not, against our interval-score table in section 8; and his
observation that a graph network's deficit against a random forest is largest in the
*smoothest* neighbourhoods. Replication across independent code and protocols is worth
reporting, and is reported as replication.

**Dispersion is also not the best member of its family.** Giving sixteen label-free signals
the identical group size, the identical predictions and the identical leakage-free sizing,
random-forest **ensemble variance** separates error nominally better than dispersion on both
protocols (1.5086 against 1.4759 official; 1.3707 against 1.3426 scaffold), and the
difference does not survive multiplicity control (Holm p = 0.70 and 0.18). Nearest-neighbour
similarity is indistinguishable from dispersion. Ten of the sixteen beat the cliff label
after Holm correction. There is no conflict with Harish: he measures *detection of the cliff
label*, at which variance is at chance; this measures *separation of error*, at which variance
is excellent. Both observations say the cliff label and prediction error are different
targets.

**Hu et al., stated accurately.** arXiv:2605.17265 (17 May 2026), "When Molecular Similarity
Works: Property Cliffs Reveal Hidden Errors", introduces CliffSplit, an evaluation protocol
that groups test molecules into four severity bins and reports the ratio of mean absolute
error in the highest to the lowest bin, and CliffLoss, a train-time reweighting. It is
evaluated on three QM9 targets and ESOL, FreeSolv and Lipophilicity, across five backbones.
Their severity **does** use the evaluated molecule's own property: their pair score is built
from the rank of `|y_i - y_j|` (Eq. 4), their molecule-level severity is a maximum over edges
to training neighbours (Eq. 9), and their section 5.1 writes it as
`D(i) = max over training neighbours of s_ij |y_i - y_j|`, in which `y_i` is the test
molecule's own label. Their statement that "no information derived from the test set itself
enters the assignment" is, read in context, a statement that the *reference pool* is
training-side only, which is true of their construction, and they say plainly that the
construction uses ground-truth labels offline. **The earlier charge that their definitions
contradict their own claim is withdrawn**: the difference between their severity and the
statistic used here is a real and material one, but it is a difference in what the quantity
conditions on, not an inconsistency on their part. They do not discuss selection effects, so
the association between severity and error that they report is in part a consequence of the
conditioning rather than only a measurement of model behaviour — that observation is ours and
stands, stated as a property of the quantity rather than as an error of theirs. Their
CliffLoss result, a reduction of the cliff-to-smooth gap of up to 30% by reweighting during
training, is also direct support for the narrow scope of section 10.1: a train-time
intervention is outside the family that result bounds.

**The rest of the lineage.** Guha and Van Drie's SALI scores a *pair* as
`|y_i - y_j| / (1 - s_ij)`, so it is label-conditioned on both members. Peltason and
Bajorath's SARI, MODI (Golbraikh et al. 2014) and its regression extension RMODI summarise a
*whole dataset's* landscape from its labels, and ROGI (Aldeghi et al. 2022) and its successors
do the same; Harish confirms that a dataset-level index does not resolve which compounds will
be mispredicted. Sheridan et al. 2004 established that nearest-training similarity and
neighbour count discriminate prediction accuracy — a label-free, prospective, molecule-level
difficulty axis, which is the ancestor of all of this. Toplak et al. 2014 benchmark the
reliability estimators (bagged variance, local cross-validation, local modelling, density);
Aniceto et al.'s reliability-density neighbourhood and Sahlin's kNN error estimates are in the
same family. Alamri et al. (*Int. J. Mol. Sci.* 2026, 27, 10230) independently report that
cliff compounds lie closer to the training set than non-cliff ones (nearest-neighbour
similarity 0.807 against 0.694), that an applicability-domain filter cannot anticipate them,
and that MoleculeACE assigns cliff membership over the complete dataset so a training compound
can owe its label to a test partner.

**What remains ours**, stated as narrowly as the evidence allows:

1. **The comparison, not the statistic.** No prior work contrasts a label-free difficulty axis
   against the benchmark's label-conditioned cliff subset **at matched subset size**, which is
   the only contrast that can say which axis separates error better. The finding is that the
   label-free axis wins, on both protocols, under leakage-free and label-independent sizing,
   for all eleven predictors tested and for ten of sixteen label-free signals after
   multiplicity control, and on an independent property domain.
2. **A candidate explanation for why it wins**, through the closed form of section 5:
   conditioning a subset on the quantity being predicted is sufficient to inflate that subset's
   error, so some of the cliff subset's excess may be selection rather than difficulty. Offered
   as a sufficient mechanism consistent with the data, not as the established cause; section 5
   states what that scope excludes.
3. The invariance of the cliff/non-cliff ratio across predictors (section 4) and the
   affine-recombination bound (section 10.1), neither of which appears in any of the above.
