# What the extension adds, what it takes away, and what the paper should now be

Written 2026-12-15, in the same four-list form as `docs/CONTRIBUTIONS.md`, which it
supplements rather than replaces. A claim appears in exactly one list. All four stages have been
read out, the activity-cliff-aware architecture arm included.

---

## 1. New, and supported

### X1. The equal-size comparison holds on an independent potency panel, in both sizing conditions

*19 targets new to this project, 26 973 compounds, 192 frozen cells, both protocols.*
`tables/mtac_sizing_sensitivity.csv`

Two sizing conditions are reported separately, because they are different experiments and one of
them uses a test label.

* **Prospective, leakage-free sizing** (`nontest_restricted`, the pre-registered primary endpoint):
  the subset size comes from the non-test cliff *fraction*, with cliff labels recomputed inside the
  non-test molecules alone, so no test label enters. A label-free difficulty axis separates test
  error better than the benchmark's cliff subset by **+0.169 [+0.037, +0.289]** (official) and
  **+0.232 [+0.130, +0.472]** (scaffold), against **+0.262** and **+0.160** on MoleculeACE. After
  the declared Stage 1 Holm correction, p_Holm = 0.040 over a family of **five** on official
  and < 0.0001 over a family of **four** on scaffold — E3 solves the closed form on the
  official partitions only, so one declared endpoint does not exist there.
* **Strictly matched size** (`cliff_observed`): the subset holds exactly as many molecules as that
  target's test cliff subset, which uses a test label directly. **+0.174 [+0.033, +0.318]**
  (official, 13 of 19 targets) and **+0.226 [+0.137, +0.439]** (scaffold, 16 of 19).

The strict 7-target subset whose test structures are at most 2 % shared with MoleculeACE is
positive in both conditions, and is the one place they disagree on resolution: +0.189 [+0.006,
+0.382], p = 0.042 prospectively against +0.213 [−0.012, +0.443], p = 0.067 strictly matched. Seven
targets in seven clusters is the smallest cell in the study; the disagreement is power, not
contradiction, and it is reported rather than smoothed.
Error rises monotonically across quartiles of the axis, Q4/Q1 = 1.97, on a panel where the
pre-registered endpoint had failed in its ADMET port.

**This is what O4 needed and did not have**: a replication on data curated by other people, from a
later ChEMBL release, with three targets that are not in ChEMBL at all.

### X2. A direct test of the selection mechanism, and a measurement of why it cannot settle it

*28 targets, 4 340 molecules with repeated measurements from distinct documents and assays;
30-target semi-synthetic control.* `tables/replicate_selection_summary.json`,
`tables/semisynthetic_selection_summary.csv`

Cliff membership assigned from one measurement and error scored against an independent repeat of
the same assay gives an attenuation of **+0.0186 [−0.0033, +0.0380]**, 10.8 % of the excess. A
control that keeps the real structures and replaces the labels with a smooth field plus noise —
so that every cliff label is produced by noise and nothing else — shows that pure selection
returns the ratio to 1.00 and recovers **95–96 %** of the excess, falling to **35–39 %** once the
observed tie structure is imposed.

The contribution is the **design and its calibration**, not a number for the mechanism: the test
is specified, run, and its power quantified rather than asserted. The finding it establishes is
about the data — published ChEMBL repeats disagree by 0.19 log units against an implied noise of
0.41–0.49, and leave 97.2 % of cliff labels unchanged — so **they cannot settle whether
conditioning on the evaluated measurement produces the excess**. No causal share is claimed in
either direction.

### X3. Under a fixed assay budget the pre-registered uncertainty penalty does not resolve, pessimism costs hit rate and novel chemistry, and optimism does not

*294 cells over two panels, 49 targets, 6 strategies, 5 signals calibrated into pKi units, budgets
from 1 % to 50 %.* `tables/screening_endpoints_{moleculeace,mtac}.csv`,
`tables/screening_sigma_calibration_*.csv`

**The primary endpoint is a null.** The pre-registered cell — Precision@K at the 5 % budget,
pKi ≥ 8 actives, ensemble variance, official protocol, ŷ − κσ̂ against ŷ — gives
−0.0041 [−0.0119, +0.0014] on MoleculeACE and −0.0062 [−0.0165, +0.0023] on the independent
panel. The declared direction was positive; both point estimates are negative; both intervals
span zero. Under protocol §6 that is a failure to resolve, and it is reported as neither harm nor
equivalence.

**What resolves is an asymmetry between the two signs — a tendency, not a guarantee.** Across the exploratory grid of 80
strategy × signal × protocol comparisons per active definition, per panel pair:

| active definition | significantly better | significantly worse |
|---|---|---|
| pKi ≥ 8 (primary) | **2 of 80** | 34 of 80 |
| train quantile 90 (secondary) | 1 of 80 | 38 of 80 |

The conformal lower bound is significantly worse in all eight panel × protocol × definition
blocks, by up to 0.139 of hit rate, 1.35 of enrichment factor and 0.25 log units of Top-K regret.
The two positive cells under the primary definition are both the **optimistic** rule with the
neighbourhood-residual signal on the independent panel: +0.0094 [+0.0016, +0.0200] official and
+0.0100 [+0.0022, +0.0267] scaffold, winning on 5 and 8 of 17 targets. They agree across protocols
on the same panel and signal, which is more than chance would ordinarily give, but they are about
one point of hit rate, they win on a minority of targets, they do not appear on the benchmark
panel, and they were not pre-specified. **They support "optimistic use of uncertainty is
occasionally mildly useful on one panel", and nothing stronger.** The optimistic rule is also not
uniformly safe: on the same metric it is significantly worse in three exploratory cells, all with
other signals. The sign depends on the signal, and the one that pays measures how large the
residuals are nearby rather than how far the molecule is from the training set.

**Why the pessimistic rules fail is measured, not asserted.** On the saved test predictions
alone: the calibrated σ̂ reproduces the error *scale* to 1–6 %, but the share of molecules within
±2 σ̂ is 0.90–0.93 against a Gaussian 0.954 (heavier tails than the half-normal rescaling assumes);
the bound Stage 4 used is the lower edge of a **two-sided** 90 % interval and is therefore a
~95 % one-sided bound by construction (measured 0.94–0.96) — more conservative than intended, and
a post-hoc sensitivity analysis with the correctly specified one-sided bound recovers only a
third of the hit-rate loss and **none** of the novelty loss (below); and Spearman(σ̂, |e|) is only
**0.14 to 0.28**.
The signals carry real but weak rank information about error — too weak to pay for distorting a
potency ranking.

**The harm endpoint is the constructive half.** Every pessimistic rule reduces the share of
selected molecules whose Bemis–Murcko scaffold is absent from the fitting set: **15 of 15
strategy–signal combinations on MoleculeACE official, 14 Holm-significant**, the conformal lower
bound by 5.2 points on a 28.4 % base; 11 of 15 with 4 significant on the independent panel. The
metric is defined on the official protocol only — a scaffold-disjoint split makes every test
scaffold novel by construction, giving a baseline of exactly 1.0 and differences of exactly 0 —
so those 20 cells per panel are excluded rather than counted. Scaffold diversity *within* the
selection **fails to resolve** (13 of 15 negative, 2 significant), so the established statement is
the narrower one: what is lost is specifically chemistry whose chemotype the model has not seen.

**Stated as:** an uncertainty estimate good enough to rank errors is not thereby good enough to
choose what to assay; the pre-registered penalty neither helps nor demonstrably hurts, and
subtracting a calibrated uncertainty reliably costs novel chemistry. This is the decision-level
evaluation `docs/CONTRIBUTIONS.md` limitation 14 says the project lacked.

**Two reviewer-motivated checks the claim has now survived** (`docs/protocols/REVIEWER_EXTENSION_PROTOCOL.md`,
not pre-registered, declared before the numbers existed):

* **A native pair.** With point predictions *and* uncertainty from the same random forest, the
  penalty still does not resolve (+0.0001 and −0.0016 at the primary cell) and the conformal
  bounds are **more** harmful than with the mismatched pair (−0.089 against −0.076). The result
  is not an artefact of ranking by one model while measuring uncertainty with another. One
  qualification is new and must be carried: the optimistic rule's two significant wins **do not
  survive** the change, so its advantage is pairing-dependent as well as signal-dependent.
* **The decision-aligned comparator.** Ranking by an estimate of P(Y ≥ t | x) — the quantity §IV
  of the manuscript argues for — is well calibrated (Brier skill 0.26–0.44, ECE 0.041–0.066,
  reliability an order of magnitude below resolution) and beats both conformal bounds by 6 to 13
  points of hit rate in every block. It does **not** beat ranking by ŷ: 0 significant wins and 0
  significant losses natively, positive in six of eight blocks, and it costs −0.029 of
  unseen-scaffold share. So the manuscript's own argument is **half right**: ranking by a
  probability is clearly better than ranking by a lower quantile, and not better than ranking by
  the prediction itself. That refinement belongs in the Discussion, which currently states only
  the half that holds.

### X4. A mechanistic account of which uncertainty signal removes which molecules

*Same cells, conformal lower bound, MoleculeACE official protocol.* The direction of the
cliff-compound loss depends on the signal, and the dependence follows from what each signal
measures. A dispersion or neighbourhood-residual penalty **removes** cliff compounds (−0.0467 and
−0.0381, Holm-significant) because dispersion is elevated exactly where cliffs are. A
similarity-based penalty does the opposite and **retains** them (+0.0424, Holm-significant)
because cliff compounds lie closer to the training set than non-cliff compounds. The same property
that makes an applicability-domain filter fail to anticipate cliffs
[alamri2026, harish2026roughness] makes it fail to exclude them.

**How far this replicates.** On the independent panel the dispersion direction repeats and
strengthens (−0.0793, Holm-significant), but the similarity inversion does **not** reproduce for
the conformal lower bound (−0.0066, p_Holm 0.57); it reproduces instead for the weaker pessimistic
rules there (reliability filter +0.0098, p_Holm 0.0069; penalty +0.0115, p_Holm 0.097). The
mechanism is supported on both panels; its magnitude and which strategy exhibits it are
panel-dependent, and the numbers above belong to one strategy on one protocol of one panel.

### X5. The withdrawn graph family, completed — including an architecture built for activity cliffs

*144 frozen test cells on the pre-declared 12-target subset, 8 clusters: GINE, MPNN and
**GraphCliff**, all at equal fitting data through the project's own entry point.*
`tables/graph_ratio_band.csv`, `tables/graph_ndse_summary.csv`,
`tables/graph_paired_cliff_rmse.csv`

* **G1.** Across all three graph families the cliff/non-cliff ratio spans **0.063** on official
  against the eleven fingerprint predictors' **0.116** on the same targets, inside the
  1.1297–1.2973 band of the full 22-predictor comparison bar 0.004 at the top. **GraphCliff's own
  band is the narrowest of any model in the study: 0.047 on official, 0.026 on scaffold.**
* **G2.** The comparison at **prospective, leakage-free sizing** — `frac_restricted`, the same
  rule as E1, **not** the strictly matched `cliff_observed` count, which was never computed for
  the graph families — is positive in **24 of 24** graph read-outs, resolving in 23, and it is
  *largest* for the cliff-aware architecture (+0.294 to +0.357 on official, 8 of 8 resolving).
* **G3.** At equal fitting data every graph family has higher cliff RMSE than a tuned Tanimoto
  kernel — **24 of 24**, 18 significantly; GraphCliff 8 of 8, 6 significantly — while beating a
  plain 16-neighbour average in 16 of 24.

**This closes limitation 13**, and it closes it with the strongest available version of the
point: an architecture whose stated purpose is to model critical activity changes caused by
subtle molecular differences produces the *most compressed* cliff ratio of anything tested, and
does not beat a Tanimoto SVR on cliff error when both see the same 70 % of the training data.

**What this is not.** It is not a refutation of GraphCliff's published results, which come from
their own protocol — 90 % of the training partition and a validation split stratified on the cliff
label — and are quoted unchanged elsewhere in this project. Removing those two confounds is the
contribution: it is the first comparison of a cliff-aware architecture against classical
baselines in which the fitting data and the partitions are identical and the cliff label chooses
nothing.

### X6. The ratio compresses on the independent panel

*192 frozen test cells, 11 predictors.* `tables/mtac_ratio_band.csv`

Across the 19 new targets the ratio spans **10.5 %** of its value on the official protocol and
**5.2 %** on scaffold, while cliff RMSE over the same predictors spans **30.5 %** and **25.1 %**.
The paired contrast between the tuned kernel model and a plain 16-neighbour average is
−0.0723 [−0.2127, −0.0144] on official and unresolved on scaffold — the same sign on official and
the same protocol instability that the corrected O1 reports.

### X7. Service measurements on the independent panel

* The deposited cliff labels reproduce from the structures at **agreement 1.0000 on all 33
  targets**, 0 mismatches in 43 800 — cleaner than MoleculeACE's 0.9999.
* The cliff-label leak replicates: **2.80 %** of non-test molecules owe their label only to a test
  partner (6 244 instances over 192 cells), against 2.97 % on MoleculeACE.
* **Two independent curations of ChEMBL five years apart reproduce 99.71 % of 12 252 shared
  molecule–target measurements bit-identically.** Re-curation is not re-measurement, and the six
  targets the panels share are a re-export rather than an external validation.
* The panel is **not** chemically independent even where it is independent by target: structural
  overlap with MoleculeACE runs from 0 % to 94.6 %, because kinase inhibitors are assayed against
  many kinases.

---

## 2. Replications of results this project or others already had

| | replicated on | note |
|---|---|---|
| random-forest ensemble variance is the strongest label-free difficulty axis (N11) | the independent panel: 1.540 against dispersion's 1.428 | found on data it was not discovered on |
| the ranking of the sixteen label-free signals | Spearman 0.72 (official) and 0.71 (scaffold) between panels | the ordering is a property of the signals, not of one benchmark |
| cliff compounds lie closer to the training set (R3, [alamri2026]) | the inverted sign of the similarity-penalty harm | an independent route to the same fact |
| the cliff-label leak (R2, [alamri2026]) | 2.80 % on a second panel | |
| the closed form's **aggregate** prediction (O2) | 1.2497 predicted against 1.2527 observed, implied noise 0.511 against 0.514 measured | on a panel it was never fitted to |
| fingerprints match or beat graph networks on this benchmark (R4, [vantilborg2022], [kim2026graphcliff], [harish2026roughness]) | GINE, MPNN and GraphCliff worse than the kernel model in 24 of 24 paired comparisons | under this project's protocol with the fitting data held equal, which published comparisons do not do |
| the compression of the ratio (O1) | 10.5 % against cliff RMSE's 30.5 % on 19 new targets | |

---

## 3. Negative, refuted and unresolved

| # | hypothesis | outcome |
|---|---|---|
| Y1 | uncertainty-penalised ranking improves Precision@K at a fixed budget (S1, direction declared positive) | **not supported, and not refuted either.** The pre-registered cell gives −0.0041 [−0.0119, +0.0014] on MoleculeACE and −0.0062 [−0.0165, +0.0023] on the panel: both intervals span zero, so the declared positive direction fails and no harm is demonstrated at the primary endpoint. In the exploratory grid the penalty is significantly worse in 2 of 20 cells under the primary active definition and in 4 of 20 under the secondary, and significantly better in 1 of 20 under the secondary |
| Y2 | the conformal lower bound is a sound screening score | **refuted, strongly**: significantly worse on hit rate in all eight panel × protocol × definition blocks, and on recall, enrichment and regret, for every signal. **and it survives the correction.** As implemented it is the lower edge of a two-sided 90 % interval, hence a ~95 % one-sided bound by construction (0.94–0.96 measured) and more conservative than intended. A post-hoc re-derivation with the correctly specified signed-score bound recovers 26–39 % of the hit-rate loss, leaves it significant in 16 of 20 panel × protocol × signal cells, and recovers **none** of the novel-scaffold loss |
| Y3 | reliability filtering before ranking helps | **refuted**: significantly worse on the scaffold protocol and on the independent panel |
| Y4 | the uncertainty penalty does not systematically exclude promising chemistry (S3, a harm check) | **the harm is real, on the protocol where the metric exists**: novel-scaffold share falls in 15 of 15 combinations on MoleculeACE official, 14 significant; 11 of 15 on the independent panel, 4 significant. On the scaffold protocol the metric is degenerate by construction (baseline 1.0, every difference 0) and those cells are excluded. Scaffold coverage *within* the selection fails to resolve and is not claimed either way |
| Y5 | "ten of sixteen label-free signals beat the cliff label after Holm correction" generalises | **does not reproduce** at 19 targets in 10 clusters: 0 of 16 on official, 7 of 16 on scaffold, although the ranking transfers at Spearman 0.72. The count is a MoleculeACE result |
| Y6 | the closed form predicts the **per-target** ratio | **does not reproduce.** Like for like in the Pearson form the closed phase quoted, the cross-target correlation falls from **+0.761 to +0.114** (p = 0.64) on the 19 primary targets; in Spearman, 0.396 → 0.274. E3 does not resolve after the declared Stage 1 correction (p_Holm 0.641). N12 is strengthened |
| Y7 | published repeated bioactivity measurements can resolve the selection mechanism (M1) | **cannot**: the attenuation is 10.8 % [−1.9 %, +22.0 %] against the 35–39 % that pure selection gives at the observed tie structure, and the design's leverage is too small to tell a weak mechanism from an insensitive test |
| Y9 | the pooled aggregate agreement of the closed form (residual −0.0031 over 32 targets) is a genuine external check | **withdrawn as stated.** It is a cancellation: +0.115 over-prediction on the six shared targets against −0.111 under-prediction on the seven disjoint ones. On the declared primary stratum the residual is +0.0086, which stands, but the mean absolute per-target residual there is 0.213 against 0.1226 on MoleculeACE |
| Y8 | the optimistic rule is worse at small budgets (no direction was declared for strategy 6) | **not supported, and the opposite is weakly supported — but it is not uniformly safe.** With the primary signal it is non-negative on the independent panel in all four protocol × definition blocks, and significantly better on Top-K regret there. On Precision@K it is significantly better in **two** exploratory cells (+0.0094 and +0.0100 with the neighbourhood-residual signal, 5 and 8 of 17 targets) and significantly **worse in three** with other signals. Averaged over all five signals its mean difference is negative in two of four panel×definition blocks. The sign depends on the signal, and no claim about it may be made without naming one |

---

## 4. Limitations the extension adds or sharpens

1. **The independent panel shares the formalism.** Both panels use MoleculeACE v3.0.0 and the same
   three-channel cliff rule, so a result that survives is robust to the data, not to the
   definition.
2. **It is not chemically independent.** Structural overlap reaches 94.6 % for some targets; only
   seven targets are close to disjoint, and those seven are the weakest-powered stratum.
3. **The panel is kinase-heavy**: 19 targets collapse into 10 shared-molecule clusters, one of 16
   kinases, so every family-wide test there is underpowered relative to MoleculeACE.
4. **Stage 2 is a null of the design, not of the mechanism.** The control quantifies the loss of
   leverage; it cannot restore it. Settling the mechanism needs measurements that are independent
   by construction — the same compounds assayed twice in one laboratory — which is not a
   computational experiment.
5. **The screening simulation is retrospective and single-shot.** It is not an active-learning
   loop, there is no synthesis cost model, and a real campaign does not buy its top-k in one
   batch. It bounds what a one-shot prioritisation rule can do on these data.
6. **"Novel scaffold" is Bemis–Murcko novelty relative to the fitting partition**, which is a
   proxy for chemical novelty and not a medicinal chemist's judgement of it.
7. **Six Stage 1 cells could not be computed** and are reported as failures; both targets were
   already excluded on sample size.
8. **The deposit carries no licence**, so none of its files may be redistributed and the public
   repository can carry only the fetch script and the pinned commit.
9. **Stage 3 covers 12 of 30 targets**, the pre-declared fallback subset, because the full grid
   needed about a day of wall clock the CPU families also needed. The subset was fixed from
   compound count and cliff fraction before any graph cell was read, and seven cells computed
   outside it before the restriction agree with it.
10. **The GraphCliff arm standardises the target on the fitting partition, and that decision was
    made after seeing a test number.** Their driver trains on `-log10(Ki/nM)`, near −1.5; this
    project's convention is pKi, near 7.5, and the regression head starts at zero, so the authors'
    own learning rate and epoch budget spent most of their steps walking the bias up. **The
    diagnosis came from the smoke cell's test RMSE of 1.49 against GINE's 0.69**; after centring
    and scaling on the fitting partition it was 0.67. The centre and scale themselves are computed
    from the fitting partition alone, and the architecture, loss, optimiser and schedule are
    untouched — but the *choice to standardise at all* was prompted by a test-set quantity, so
    **this arm must not be described as test-independent**. What would have been clean is to have
    diagnosed it on validation RMSE, which was equally diagnostic and was not consulted. The
    honest reading: the GraphCliff numbers are a fair comparison of a correctly-driven model, and
    one preprocessing decision behind them saw a test metric once. Recorded in
    `docs/EXTENSION_STATUS.md` as a deviation.
11. **ACANet was not retrained.** Only GraphCliff was brought onto this project's partitions;
    ACANet still enters through its released per-target results under its own protocol.
12. **Stage 4's grid is exploratory and is not family-wise controlled as a whole.** Holm runs
    within one protocol, one active definition, one signal and one metric — a family of four
    strategies — so the primary metric alone spans 20 such families per panel. Only the single
    pre-registered cell carries a confirmatory claim; every count over the 80-comparison grid
    describes the grid.
13. **σ̂ is an error scale, not a verified standard deviation**, and the conformal lower bound
    is, as Stage 4 implemented it, a two-sided interval's lower edge (one-sided coverage
    0.94–0.96, as symmetry implies) — a specification error in the strategy, corrected post hoc
    without changing the conclusion. The √(π/2) rescaling assumes a Gaussian
    residual; the ±2 σ̂ share is 0.90–0.93 against 0.954. Measured in
    `tables/screening_sigma_calibration_*.csv`. This is a limitation of the uncertainty
    machinery, and it is also the measured explanation for why the pessimistic rules lose.
14. **E3 is a consistency check with one fitted parameter per target, not a forecast.** The noise
    level is solved so the model reproduces that target's observed test cliff fraction, and the
    total error it is given is that target's observed test MSE; only the cliff / non-cliff split
    is free. The pooled residual across 32 targets was additionally a cancellation between strata
    (Y9), and the per-target correlation does not survive in the comparable Pearson form (Y6).
15. **The novel-scaffold harm endpoint exists on the official protocol only.** A scaffold-disjoint
    split makes every test scaffold novel relative to the fitting set by construction, so on the
    scaffold protocol the baseline is exactly 1.0 and every strategy difference is exactly 0. The
    endpoint is therefore demonstrated on one protocol of two, which is the weakest part of X3's
    evidence base even though the effect it reports is the strongest.

---

## 5. Comparison with prior art, at the level a reviewer will check

`LITERATURE_UPDATE.md` carries the detail and the resolved DOIs. In short:

* **[liang2026budget]** is the closest statement of the budgeted-prioritisation problem, and it is
  a single-author preprint with an unstated weight vector, one uncertainty signal, a constant
  interval width, no calibration to the property's units, no mention of activity cliffs and no
  exploration analysis. Cite it; it does not pre-empt X3.
* **[graff2021poolbased]** is the methodological ancestor and the reason the optimistic rule is in
  the comparison. Its setting is iterative acquisition against a noiseless docking oracle; X3 is a
  single-shot selection against experimental potencies with a declared harm endpoint.
* **[scalia2020uncertainty, hirschfeld2020uncertainty, tran2020comparing]** establish how to judge
  an uncertainty estimate. None of them puts a calibrated estimate into a budgeted selection and
  asks what it costs in chemical novelty.
* **[harish2026roughness]** remains the blocking citation: the neighbourhood-dispersion statistic
  is his, must appear in the introduction, and is never this project's contribution. X1 is the
  *comparison* replicated externally, not the statistic.
* **[alamri2026]** supplies the panel and two findings this work corroborates; X5 and X4 cite it
  as the source.

---

## 6. Recommended concept for the paper

**The central distinction, and it is the paper.** An uncertainty signal can be good at *predicting
where a model will err* and still be useless — or harmful — for *choosing which compound to
assay next*. Those are different questions, they are routinely conflated, and this study measures
both on the same molecules with the same predictions.

**Title direction.** *Predicting error is not choosing molecules: what a calibrated uncertainty is
and is not good for in activity prediction.*

**The argument, in five moves.**

1. A benchmark subset defined by the quantity being predicted plausibly measures selection as much
   as difficulty — the closed phase's thesis, now carrying an **external replication** in two
   sizing conditions (X1), a **replication across model families** (X5: a whole change from
   fingerprints to graph networks moves the ratio less than the choice of fingerprint predictor
   does, and the comparison at prospective leakage-free sizing survives it in 24 of 24 read-outs), a **replication of
   the compression** on the independent panel (X6), and three **honest weakenings** (Y5, Y6, Y9).
2. The mechanism can be tested directly, and the test is specified and run. It does not resolve,
   and the reason is measurable: **public repeated bioactivity data are not independent enough**
   (X2). That is a result about the field's data, not an evasion.
3. **The signals do predict error.** Risk–coverage and Spearman(σ̂, |e|) are positive on both
   panels, ensemble variance best, and the calibrated σ̂ reproduces the error *scale* to within a
   few per cent. This is the premise the field acts on, and it is true.
4. **The same signals do not choose molecules.** Under a fixed budget the pre-registered
   uncertainty penalty does not resolve on either panel; the conformal lower bound is
   significantly worse in every block; and the harm is specific — pessimistic rules remove novel
   chemotypes, 15 of 15 combinations on the benchmark (X3), with a per-signal mechanism that
   follows from what each signal measures (X4). The quantitative bridge between moves 3 and 4 is
   that Spearman(σ̂, |e|) is only 0.14–0.28: real information, far too weak to pay for distorting
   a potency ranking.
5. **The sign is the finding.** Subtracting uncertainty costs hit rate and novelty; *adding* it
   costs nothing anywhere and is significantly better in three exploratory cells on the
   independent panel, including Top-K regret. Exploration and exploitation are different
   objectives, and the screening literature's optimism is better founded than the
   applicability-domain literature's pessimism.

**Why this is publishable rather than a list of negatives.** The field's implicit recommendation —
compute an uncertainty, penalise what you are unsure about — is widespread, rarely tested at the
decision level, and wrong in the direction that matters for discovery. Showing that carefully, on
two panels, with the uncertainty calibrated into the units of the property and that calibration
*itself checked*, with the optimistic alternative included, and with the cost in novel chemistry
measured rather than speculated, is a contribution a screening group can act on.

**What the graph arm adds to the argument.** It removes the most obvious objection to the whole
diagnostic — "you only measured fingerprint models" — and it does so at equal fitting data, which
published comparisons do not. It also supplies a second, independent reason to doubt that the
metric reads model quality: the family that is supposed to be better at cliffs is worse than a
tuned kernel on cliff RMSE while sitting in a narrower ratio band.

**What the external validation adds.** Two things the closed phase could not have: the primary
diagnostic replicates on a panel curated by other people (X1), and the theory's per-target
pretensions do not (Y6, Y9). A paper that reports both is harder to dismiss than one that reports
either.

**How the statistics must be presented.** One primary endpoint per stage, named before the
numbers, with its declared family and its Holm correction; everything else labelled exploratory in
the text and not only in a table caption. The 80-comparison grid is a description of the grid. No
interval that spans zero may be called equivalence.

**Venue.** The closed phase's assessment (the closed phase's venue assessment) rated the diagnostic work
strong for IEEE Digital Generation and defensible for *J. Cheminform.*, *JCIM* or a NeurIPS
Datasets and Benchmarks track. X3 moves the centre of gravity towards *J. Cheminform.* or *JCIM*,
because the audience that needs the screening result is the one that runs the screens. The
six-page IEEE version would have to drop Stage 2 and the panel detail.

**What must not be claimed**, in addition to the six items in `docs/CONTRIBUTIONS.md`:

7. **Not** that the selection mechanism has been tested and rejected. Stage 2 is a null of the
   design (Y7).
8. **Not** that uncertainty estimates are useless. They rank errors (risk–coverage), they support
   calibrated intervals in pKi units, and the optimistic rule is non-negative in mean on the
   independent panel and significantly better in three exploratory cells there. What fails is the
   pessimistic decision rule. (The optimistic rule is not uniformly safe either: it is
   significantly worse in three exploratory cells, all with signals other than the neighbourhood
   residual, so the sign of its effect depends on the signal.)
9. **Not** that "ten of sixteen signals beat the cliff label" is a general fact (Y5).
10. **Not** that the independent panel is chemically independent (limitation 2).
11. **Not** that "no uncertainty-aware strategy ever beats ranking by predicted activity".
    Under the pre-registered active definition two of eighty exploratory comparisons are
    Holm-significantly better, both the optimistic rule on the independent panel. The defensible
    claim is directional and is stated in X3.
12. **Not** that σ̂ is a verified standard deviation. It is an error scale calibrated into pKi
    units; the ±2 σ̂ share is 0.90–0.93 against a Gaussian 0.954. And **not** that the bound
    over-covers: as Stage 4 implemented it, it is a two-sided 90 % interval's lower edge, so its
    ~95 % one-sided coverage is the construction, not miscalibration. Quote the post-hoc
    one-sided result instead (X3).
13. **Not** that the primary screening endpoint shows harm. It fails to resolve (Y1); the harm
    results come from strategies 4 and 5 and from the novel-scaffold endpoint.
14. **Not** that the closed form reproduces the panel's ratio in aggregate as published. The
    pooled residual of −0.0031 is a cancellation between strata (Y9); quote the primary
    stratum's +0.0086 with its mean absolute residual of 0.213.
15. **Not** that the GraphCliff arm is fully test-independent (limitation 10).
16. **Not** that ranking by P(Y ≥ t) improves screening. It is well calibrated and clearly better
    than any conformal lower bound, and it is **indistinguishable from ranking by ŷ** — 0
    significant wins in 8 blocks with the native pair — while still costing novel chemistry.
    State the comparison it wins and the one it does not.
17. **Not** that the optimistic rule is reliably useful. Its two significant wins are in the
    mismatched arm only and vanish with a native pair (R5).
18. **Not** that `Global-selected` is the Tanimoto SVR. It is a selection rule over SVR, RF and
    ET; the two differ (0.8008 against 0.7961) and the manuscript's graph table currently
    mislabels it (R14).
