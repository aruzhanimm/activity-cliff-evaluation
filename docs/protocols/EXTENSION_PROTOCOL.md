# Extension protocol — pre-registration

Frozen **2026-12-15**, after `docs/DATA_AUDIT_EXTENSION.md` and before any model was fitted, any error computed
or any result inspected on the data it governs. Deviations are recorded in
`docs/EXTENSION_STATUS.md` with their date and reason, never silently.

The extension builds on a closed research phase whose constraints carry over unchanged:

* `docs/CONTRIBUTIONS.md` — six claims that must not be made, and the blocking condition that
  the label-free neighbourhood-dispersion statistic is **prior art** (Harish, Research Square
  `rs-10071162/v1`, 9 July 2026) and is never presented as this project's contribution.
* `docs/CONTRIBUTIONS.md` — what is original (O1–O5), replicated (R1–R8), refuted
  (N1–N12) and unsupported.
* `../FINAL_INDEPENDENT_AUDIT.md` — the audit that set those boundaries.

---

## 0. What the extension is for

The closed phase produced a diagnostic result — a benchmark subset defined by the quantity being
predicted plausibly measures selection as much as difficulty — and no constructive one: every
attempt to improve cliff-subset point prediction failed, and limitation 14 records that nothing in
it shows that any recommendation changes a real decision.

The extension addresses exactly three gaps, in priority order:

1. **External validity.** The diagnostic rests on one benchmark, one curation effort, one cliff
   rule. Stage 1 re-runs the primary endpoints on an independent potency panel.
2. **Mechanism.** The selection account is *sufficient*, not demonstrated. Stage 2 attempts a
   direct test using independent repeated measurements, which is the only design that can
   separate conditioning on noise from genuine difficulty.
3. **Decision relevance.** Stage 4 asks whether uncertainty estimates change which molecules a
   screening campaign would buy, under a fixed assay budget.

Stage 3 completes the model coverage the closed phase withdrew for compute reasons.

**No stage is permitted to succeed.** Each has a declared primary endpoint, a declared direction,
and an explicit statement of what a null or adverse result means. Stage 2's feasibility is already
known to be limited and Stage 4 is not expected to be a clean win.

---

## 1. Shared machinery and partition discipline

Unchanged from the closed phase, and reused rather than rewritten:

* `common.py` — featurisation (Morgan r = 2, 2048 bits, chirality), `split_indices`, the metric
  suite, conformal quantiles.
* Partitions. **official**: the deposit's own train/test column, with the training partition cut
  into fit 70 % / validation 15 % / calibration 15 % at a fixed seed, no cliff label used for
  any cut. **scaffold**: Bemis–Murcko group splits over the whole dataset, reported as a stress
  test only, never as held-out confirmation.
* Roles. fit → model parameters and out-of-fold residuals; validation → every hyperparameter,
  every orientation, every κ and ρ; calibration → conformal quantiles and uncertainty
  calibration only; test → reporting only.
* Seeds 42, 43, 44 throughout. Per-target values are averaged over seeds before any
  across-target statistic.
* Across-target inference: `cluster_statistics.cluster_bootstrap`, size-weighted
  `cluster_ci_*` quoted as primary, 20 000 resamples, over clusters **recomputed for the panel in
  question** (`tables/mtac_target_clusters.csv`: 15 clusters for 33 targets, one of 16 kinases).
  `require_cells` guards every aggregation.
* Multiplicity: Holm correction within each declared family, stated with the family size.
* Every cell writes a provenance record (data hash, split hash, role counts, library versions);
  no stored cell is reused unless every field matches.

---

## 2. Stage 1 — independent potency validation

### 2.1 Data and strata

The MTAC panel as staged in `$MTAC_PANEL` (outside the repository), with the strata fixed in
`docs/DATA_AUDIT_EXTENSION.md` §1.6:

* **Primary: 19 `primary_new_target` targets**, 26 973 compounds, 5 433 test, 1 959 test cliff.
* Secondary: 6 `secondary_shared_target` targets — reported as a **reproduction**, never pooled.
* Strict robustness subset: the 7 primary targets whose test structures are ≤ 2 % shared with
  MoleculeACE.
* Excluded: 8 targets, for sample size alone.

### 2.2 Predictors

Eleven, reused unchanged from the fingerprint family of the closed phase so the comparison is
like for like: SVR-Tanimoto (the reference), random forest, extra trees, 1-nearest-neighbour,
similarity-weighted local mean at k = 5/16/50, local kernel ridge, and the three fingerprint
variants (count, radius 3, 8192 bits) on the reference model. Hyperparameters are selected on the
**validation** partition of each MTAC target, never carried over from MoleculeACE.

### 2.3 Endpoints

| id | endpoint | statistic | direction declared |
|---|---|---|---|
| **E1 (primary)** | At a prospectively available subset size, does a label-free difficulty axis separate test error better than the panel's own cliff subset? | paired per-target difference of (hard/easy RMSE ratio) minus (cliff/non-cliff RMSE ratio), SVR-Tanimoto predictions, group size from the **non-test cliff fraction with cliff labels restricted to non-test molecules** (`nontest_restricted`) | positive |
| E1b | the same at **strictly matched** size | identical statistic, group size equal to the target's observed test cliff **count** (`cliff_observed`) — this condition uses a test label directly and is reported as a separate experimental condition, never pooled with E1 | positive |
| E2 | Is the cliff/non-cliff ratio largely insensitive to the predictor? | band of the ratio across the 11 predictors, and the paired difference between SVR-Tanimoto and the k = 16 local mean | band narrow relative to the spread of cliff RMSE; paired difference near zero |
| E3 | Does the closed-form selection account predict the per-target ratio on a panel it was never fitted to? | correlation between predicted and observed per-target ratio, signed residual, and implied noise against the ChEMBL estimate. Reported **per stratum**, and in the **Pearson** form the closed phase used, so the comparison is like for like. The account is calibrated per target on that target's observed test cliff fraction, its observed test MSE and its degree distribution, leaving only the cliff / non-cliff split of the error free: it is a consistency check with one fitted parameter per target, not an out-of-sample forecast. | positive correlation; no threshold declared |
| E4 | Does the ranking of the 16 label-free signals transfer? | Spearman correlation between the MoleculeACE and MTAC signal rankings; and how many of 16 beat the cliff label after Holm correction | no direction declared |
| E5 | monotonicity of error across difficulty quartiles | macro RMSE per quartile, Q4/Q1 | increasing |

E1 is the single primary endpoint of Stage 1. E2–E5 are secondary and are reported whatever they
give. **E5 failed on all four external datasets in the closed phase (N9) and is expected to be the
weak point again.**

### 2.4 Analysis

Per target, average over three seeds, then the size-weighted cluster bootstrap over the panel's
own clusters. Holm correction over the family {E1, E2 paired, E3, E4, E5} of size 5 for the
primary stratum. The secondary stratum is analysed with the identical code and reported in its own
table, labelled a reproduction.

### 2.5 Stopping and reporting rules

Every eligible target is run and reported. A target that errors is reported as a failure with its
traceback, never dropped. **No target may be added to or removed from a stratum after any error
has been computed.** All three strata are reported in `docs/EXTENSION_RESULTS.md` even where they
disagree.

---

## 3. Stage 2 — direct verification of the selection mechanism

### 3.1 The identifying idea

Cliff membership is computed from the measured label. If the error excess on the cliff subset is
produced by conditioning on that label's noise, then membership assigned from measurement A
should inflate error measured against A and **not** error measured against an independent
measurement B of the same quantity. If instead the excess reflects genuine local difficulty, it
should survive the swap.

### 3.2 Sample

`docs/DATA_AUDIT_EXTENSION.md` §2 settles this in advance.

* **Primary sample: level L2, unconditioned** — molecules with measurements from ≥ 2 distinct
  ChEMBL documents *and* ≥ 2 distinct assays (7 676 molecules over 30 targets). For each molecule
  the **documents** are split at random into two halves at a fixed seed and each half is reduced to
  its median, giving y_A and y_B. The split is on provenance, never on values.
* Sensitivity: level L4 (2 492 molecules), where exact ties have been removed. This conditions on
  the very difference being measured, inflates the apparent effect, and is reported as such.
* Mapping ChEMBL identifiers to benchmark structures is by fragment-parent connectivity and is
  audited before any contrast is computed; molecules that do not map uniquely are dropped and
  counted.

### 3.3 Design

Predictions are **fixed once** and shared by both arms. The model is fitted on the fit partition
with both measurement versions of every replicate molecule excluded from training, so neither
y_A nor y_B influences the predictions.

| arm | cliff membership from | error measured against |
|---|---|---|
| A | y_A | y_A |
| B | y_A | y_B |
| A′ | y_B | y_B |
| B′ | y_B | y_A |

### 3.4 Endpoints

| id | endpoint | direction declared |
|---|---|---|
| **M1 (primary)** | difference between the cliff/non-cliff RMSE ratio in arm A and in arm B, per target, paired | positive — the ratio is lower when error is measured against an independent measurement |
| M2 | the same under the A′/B′ swap | positive, and of comparable size |
| M3 | observed attenuation against the attenuation the closed-form account predicts from the measured noise and the measured fold threshold | no numeric prediction is declared; agreement is reported, not required |
| M4 | semi-synthetic control: latent activity known, noise drawn Gaussian, Student-t(3) and a two-component mixture; the same four arms | the attenuation recovers the known selection share under Gaussian noise |

### 3.5 What may and may not be concluded

* A positive M1 with M2 agreeing is evidence that **part** of the excess is produced by
  conditioning on the evaluated measurement. It is **not** a causal decomposition. Quoting a share
  of the gap requires that the two measurements be exchangeable, that the noise be independent
  across them, and that no difficulty-related factor differ between documents — assumptions that
  cannot be verified here and that §3.6 lists as violated in part.
* Dependence between observations is handled by the cluster bootstrap over targets and, within a
  target, by resampling molecules rather than pairs.
* **If the usable sample is too small to resolve M1, that is reported as the result.** It is not
  repaired with duplicate records, and L4 is not promoted to primary.

### 3.6 Known threats, declared now

1. Cross-document duplication. Two thirds of cross-document pairs are bit-identical, so the
   primary sample's two halves are partly the same measurement. This attenuates M1 toward zero and
   makes a positive finding conservative and a null finding uninformative about magnitude.
2. Documents differ in assay protocol, so y_A and y_B differ in more than noise. The semi-synthetic
   arm (M4) exists because of this.
3. Replicate molecules are not a random sample of the panel: widely measured compounds are more
   likely to be potent, well-known chemotypes. Potency and neighbourhood density are reported for
   the replicate subset against the rest.
4. Restricting to molecules with replicates shrinks the neighbourhood from which cliff partners are
   drawn. Membership is therefore computed against **all** panel molecules, with partners taking
   their consensus value, so only the focal molecule's label varies between arms.

---

## 4. Stage 3 — modern molecular models

### 4.1 Scope

`graph_models.py` already implements GIN, GINE and MPNN and has a complete 30/30-target
development read-out; the closed phase withdrew the family from the frozen test evaluation for
declared compute reasons (`../PROTOCOL.md` D1), leaving limitation 13.

* **GINE and MPNN** on the MoleculeACE frozen test partitions, 30 targets × 2 protocols × 3 seeds
  = 180 cells per model.
* **One activity-cliff-aware architecture.** GraphCliff, retrained on *this project's* partitions
  so that the comparison is like for like. The released checkpoints already reproduce the
  published numbers (0.6645 / 0.7569 against 0.665 / 0.757), which is the evidence that the
  implementation is being driven correctly. ACANet enters only through its released per-target
  results, under its own protocol, as it already does.
* Classical baselines are kept, not replaced: SVR-Tanimoto and random forest on identical splits.

### 4.2 Comparability requirements, all mandatory

Identical `split_indices` partitions; identical fit data (70 % of the training partition — the
graph models do **not** get the validation and calibration molecules back); hyperparameters chosen
on validation only; the identical metric code in `common.evaluate`; per-molecule predictions saved
for every cell; three seeds.

> **Absolute errors of models trained on different fractions of the data are never compared as a
> head-to-head result.** Published GraphCliff and ACANet numbers come from their own protocols and
> larger fitting sets, and are quoted as such.

### 4.3 Budget and the pre-declared fallback

Two idle RTX A6000s. The closed phase measured roughly 36 GPU-hours for 180 graph cells. If the
full grid cannot finish, the fallback is a **representative 12-target subset fixed here, before
any graph test result is read**: the targets are ordered by compound count and split into three
terciles, and within each tercile the two targets nearest the tercile's median cliff fraction and
the two furthest from it are taken. The selection depends on compound count and cliff fraction
only — properties of the data — and is computed by `scripts/select_graph_subset.py`, which writes
the list before any model runs.

### 4.4 Endpoints

| id | endpoint | direction declared |
|---|---|---|
| **G1 (primary)** | Does O1 hold for graph models? cliff/non-cliff ratio for GINE, MPNN and GraphCliff on the frozen test partition, against the 1.13–1.30 band of the 22 fingerprint-family predictors | inside the band |
| G2 | Does O4 hold for graph predictions? the matched-size comparison recomputed with graph predictions | positive |
| G3 | Do graph models beat fingerprints at equal fitting data? paired per-target cliff RMSE against SVR-Tanimoto | no direction declared |

---

## 5. Stage 4 — uncertainty-aware screening under an assay budget

The main new constructive experiment. Everything in this section was fixed before any screening
result was computed.

### 5.1 Setting

Retrospective simulation, per target and protocol. The candidate pool is the **test partition**.
A strategy may use the structure of every candidate and the labels of fit, validation and
calibration molecules; it may not use any test label, including the candidate's own, the cliff
column, or the number of actives in the pool.

### 5.2 Definition of an active

* **Primary: pKi ≥ 8.0** (Ki or EC50 ≤ 10 nM), a fixed medicinal-chemistry potency criterion
  chosen on convention and not from these data. Targets whose pool contains fewer than 5 actives
  or more than 95 % actives under this threshold are reported separately as degenerate and are
  excluded from the primary aggregate; the list is produced before any strategy is scored.
* Secondary: the 90th percentile of the **fit ∪ validation** potency distribution of that target,
  so the threshold is computed only from allowed data.

### 5.3 Budgets

K = 5 % of the pool, floored at 10, is the primary budget. Secondary budgets: 1 %, 2 %, 10 %, and
the absolute budgets 10, 25, 50, 100, reported as curves.

### 5.4 Strategies

All six score the identical candidate pool with the identical base predictions.

| # | strategy | score |
|---|---|---|
| 1 | random | — (1 000 draws, plus the analytic expectation) |
| 2 | **ranking by predicted potency — the baseline every comparison is against** | ŷ |
| 3 | uncertainty-penalised ranking | ŷ − κ σ̂ |
| 4 | lower prediction bound | ŷ − q̂_α s(x), split conformal at α = 0.1 |
| 5 | reliability filter, then rank | discard the least reliable ρ of the pool, then ŷ |
| 6 | **optimistic ranking (upper confidence bound)** | ŷ + κ σ̂ |

Strategy 6 is the strong comparator from the active-learning and Bayesian-optimisation literature
on molecular screening, where optimism, not pessimism, is the standard treatment of uncertainty. It
is included because a pessimistic penalty is only obviously right when the aim is to avoid a wasted
assay, and a screening campaign is usually trying to find something.

### 5.5 Uncertainty signals and their calibration

Signals: random-forest ensemble variance; neighbourhood activity dispersion at k = 16;
nearest-neighbour similarity; a cross-fitted residual statistic over the neighbourhood; and a
learned combination (gradient boosting on the signals above) fitted on fit ∪ validation only.

The **primary signal is random-forest ensemble variance**, declared in advance as
`PRIMARY_SIGNAL` at the head of `screening_simulation.py` — the textbook estimator, and the one
the closed phase found strongest. The other four are **exploratory**: they are reported in full
and carry no family-wise claim.

**Comparable units are mandatory.** Each raw signal s(x) is mapped into pKi units by isotonic
regression of |residual| on s over the **validation** partition, then multiplied by √(π/2),
because an absolute residual drawn from a half-normal satisfies E|e| = σ√(2/π). That map is
applied unchanged to calibration and test. The split-conformal quantile q̂ at α = 0.1 is then
computed on the **calibration** partition from |y − ŷ| ÷ σ̂, and the lower bound is ŷ − q̂ σ̂. Only
after this mapping may a signal enter ŷ ± κ σ̂. κ ∈ {0.25, 0.5, 1.0} and ρ ∈ {0.1, 0.2, 0.3} are
selected on the **validation** partition by the primary metric and then frozen. **No raw score is
ever subtracted from a predicted activity.**

> **Corrected 2026-12-15.** This paragraph originally said the isotonic map was fitted on the
> *calibration* partition and rescaled so that the conformal quantile attained nominal coverage
> there. `screening_simulation.py` has always done what is now written above — isotonic on
> validation, conformal quantile on calibration — and the implementation is the right one: fitting
> the scale on validation leaves the calibration partition untouched, which is what the split-conformal
> coverage guarantee needs. The protocol text was wrong, not the code; no result changes.
>
> **σ̂ is an error scale in pKi units, not a proven standard deviation.** The √(π/2) factor assumes
> a Gaussian residual. Measured on the saved test predictions
> (`scripts/uncertainty_calibration.py`), the scale is accurate to 1–6 % and the ±1 σ̂ share is
> within 0.03 of Gaussian, but the ±2 σ̂ share is 0.90–0.93 against a nominal 0.954 — the residuals
> are heavier-tailed than the rescaling assumes. Note also that q̂ is taken on **absolute**
> normalised residuals, so ŷ − q̂ σ̂ is the lower edge of a two-sided 90 % interval and, under
> symmetric errors, a ~95 % one-sided bound (measured 0.94–0.96). That is the construction, not a
> defect; the correctly specified one-sided bound is examined post hoc in
> `scripts/signed_conformal_sensitivity.py`. Wherever this document or the results say "calibrated σ̂", it
> means *calibrated into pKi units*, never *verified as a standard deviation*.

### 5.6 Endpoints

| id | endpoint | direction declared |
|---|---|---|
| **S1 (primary)** | Precision@K at the primary budget, strategy 3 minus strategy 2 | positive, weakly — and a null or negative result is an equally reportable outcome |
| S2 | the same for strategies 4, 5, 6 against 2 | no direction declared for 6 |
| S3 | **harm endpoint:** share of selected molecules that are activity-cliff compounds, the share whose Bemis–Murcko scaffold is absent from the fitting set, and the share of pool scaffolds represented in the selection, strategy 3 minus strategy 2 | declared as a *harm* check; a negative value means the penalty systematically removes cliff compounds and chemotypes. **The novel-scaffold share is defined on the official protocol only**: a scaffold-disjoint split makes every test scaffold novel relative to the fitting set by construction, so on the `scaffold` protocol the baseline is exactly 1.0 and every difference is exactly 0. Those cells are excluded from the endpoint rather than counted as nulls. |
| S4 | Recall@K, enrichment factor, Top-K regret, cumulative actives against budget, risk–coverage | reported as curves |
| S5 | number of actives missed that the baseline would have found | reported |
| S6 | does any of this transfer to the independent panel? S1 and S3 recomputed on the 19 primary MTAC targets | same directions |

Holm correction over the family {strategies 3, 4, 5, 6 against 2} of size 4, applied **within
one protocol, one active definition, one signal and one metric** — which is how
`screening_readout.py` computes `p_holm`. The **primary endpoint is the single cell** {official
protocol, pKi ≥ 8 actives, ensemble variance, Precision@K, strategy 3 − strategy 2}; that family
of four is the only one carrying a confirmatory claim. The full grid of 5 signals × 2 protocols ×
2 definitions × 10 metrics is **exploratory**: 20 families of four per panel for the primary
metric alone, so a count of significant cells over the whole grid is a description of the grid and
not a family-wise-controlled result, and is reported as such.

**Equivalence is never inferred from non-significance.** A strategy whose interval spans zero has
failed to resolve; it has not been shown to match the baseline.

### 5.8 Post-hoc analyses, declared as such

Nothing in this section was pre-registered. Each entry records what prompted it, so that a reader
can tell a planned endpoint from a reaction to a result.

| added | analysis | what prompted it | where |
|---|---|---|---|
| 2026-12-15 | is σ̂ a standard deviation? empirical coverage, ±1 and ±2 σ̂ shares, the half-normal scale ratio, Spearman(σ̂, \|e\|) | the read-out used the word "calibrated" more strongly than the evidence supported | `scripts/uncertainty_calibration.py` |
| 2026-12-15 | **the correctly specified one-sided 90 % conformal lower bound**, from signed nonconformity scores | strategy 4 as implemented takes q̂ on *absolute* normalised residuals, so ŷ − q̂σ̂ is a two-sided interval's lower edge and a ~95 % one-sided bound under symmetry. Whether its poor screening performance was an artefact of that extra conservatism had to be settled | `scripts/signed_conformal_sensitivity.py` |

Both reuse frozen cells. The second recomputes the calibration partition's scores, which are not
saved, from the same data, the same partitions and the **stored** hyperparameters, and admits a
cell only after it reproduces that cell's frozen test predictions, frozen σ̂ and frozen
`conformal_q`. No model is selected, no architecture or dataset is added, and no result of either
analysis may be reported as pre-registered.

### 5.7 Interpretation rules, fixed in advance

1. Exploitation and exploration are distinct objectives and are reported separately. A strategy
   that finds fewer actives at K = 5 % but covers more scaffolds has not simply lost.
2. High uncertainty is a reason to measure a molecule, not to discard it. S3 exists because an
   uncertainty penalty that improves hit rate by refusing to look at unfamiliar chemistry is
   buying precision with the thing a screening campaign exists to find.
3. If uncertainty-aware screening does not beat plain ranking, that is the result. The follow-up
   is a diagnosis of why — which signal, which budget, which targets — and not a search for a
   framing in which it wins.

---

## 6. Statistical conventions

* Intervals are 95 % percentile bootstrap, size-weighted cluster resampling as primary, naive and
  equal-cluster intervals reported alongside.
* An interval spanning zero is reported as a failure to resolve, never as equivalence.
* Paired per-target differences are the primary form of every comparison; absolute numbers are
  reported but not compared across protocols or panels.
* Every table carries the partition it was measured on and whether its construction used a test
  label (`direct` / `indirect` / `none`), as the closed phase's tables do.
* Nothing from the development partitions is quoted as a test result.

---

## 7. Priority, and what blocks what

Stage 1 and Stage 4 are the priorities. Stage 2 depends on data whose adequacy is already known to
be limited; it runs on CPU alongside the others and is allowed to fail. Stage 3 runs on the GPUs
independently. **No single expensive experiment may block the rest**; each stage writes its own
tables and `docs/EXTENSION_STATUS.md` records resumable state after every step.

The manuscript is not rewritten until the new results have been checked. The existing manuscript
and paper package are preserved in `../backup_pre_extension_20261215/` with a checksum list.
