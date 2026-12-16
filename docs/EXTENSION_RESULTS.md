# Extension results

Written 2026-12-15 as the stages complete. Every number here was produced after
`docs/protocols/EXTENSION_PROTOCOL.md` was frozen, by the entry points listed in `EXPERIMENT_MANIFEST.csv`,
and every endpoint is reported whatever it gave. All four stages are complete.

**Revised twice on 2026-12-15 after review**, and `docs/EXTENSION_STATUS.md` lists all twelve
corrections with what each was. The largest in place here: Stage 4's headline
now uses the pre-registered active definition and separates the primary endpoint from the
exploratory grid; Stage 1 E3 is reported per stratum and in a correlation form comparable with
the closed phase; E1's prospective and strictly matched sizing conditions are no longer
conflated; the novel-scaffold harm endpoint is restricted to the protocol on which it is
defined; the conformal lower bound is no longer said to over-cover, because its ~95 % one-sided
coverage follows from taking the quantile on absolute residuals; and the optimistic rule is no
longer described as uniformly safe. Two **post-hoc** analyses were added and are declared as such
in `docs/protocols/EXTENSION_PROTOCOL.md` §5.8.

**Read `docs/DATA_AUDIT_EXTENSION.md` first.** It settles what the independent panel is and, in particular,
that the six targets it shares with MoleculeACE carry 99.71 % bit-identical measurements and are
therefore a reproduction, not a validation.

---

## Summary in one page

| stage | question | answer |
|---|---|---|
| **1** | Does the matched-size comparison hold on an independent potency panel? | **Yes, in both sizing conditions.** Under the pre-registered leakage-free *prospective* sizing the label-free axis beats the cliff subset by **+0.169 [+0.037, +0.289]** (official) and **+0.232 [+0.130, +0.472]** (scaffold) on 19 new targets; under *strictly matched* sizing, which uses the test cliff count directly, +0.174 and +0.226. The two conditions are reported separately and agree except on the 7-target robustness subset under official, where only the prospective one resolves. |
| **1** | Does the "ten of sixteen signals" statement reproduce? | **Not on the official protocol.** With 19 targets in 10 clusters, **0 of 16** survive Holm correction on official and **7 of 16** on scaffold, although the point estimates and their ranking transfer (Spearman 0.72, p = 0.001). The statement is power-limited, and must be weakened. |
| **1** | Does the closed-form selection account predict the panel's ratio? | **On the level, yes; per target, no — and the pooled agreement was a cancellation.** On the declared primary stratum the signed residual is +0.0086 (1.2668 predicted, 1.2583 observed), but the pooled figure of −0.0031 across 32 targets averaged a +0.115 over-prediction on the shared stratum against a −0.111 under-prediction on the disjoint one. In the like-for-like Pearson form the per-target correlation collapses from **0.761 to 0.114** (p = 0.64), and the closed phase's own 0.761 is carried by one outlier (its Spearman is 0.396). |
| **2** | Does the cliff error excess survive being measured against an independent repeat of the assay? | **The data cannot say.** The attenuation is +0.0186 [−0.0033, +0.0380], 10.8 % of the excess, against the 39 % that pure selection would produce at the observed tie structure. Published ChEMBL repeats are not independent enough to settle it, and the control quantifies by how much. |
| **3** | Do the results hold for graph models, including one built for activity cliffs? | **Yes for the metric, no for the models.** Across GINE, MPNN and **GraphCliff** the cliff ratio spans a band 0.063 wide against the fingerprint family's 0.116 on the same twelve targets — GraphCliff's own band is the narrowest at 0.047 — and the comparison at **prospective, leakage-free sizing** (the same rule as E1, not the strictly matched count) is positive in **24 of 24** graph readouts (23 resolve). At equal fitting data none of the three beats the kernel baseline: cliff RMSE is higher in **24 of 24** comparisons, significantly in 18. |
| **4** | Does uncertainty-aware screening find more actives under a fixed assay budget? | **The pre-registered endpoint does not resolve, pessimism hurts, and optimism occasionally helps a little.** The primary endpoint — ŷ − κσ̂ against ŷ, ensemble variance, official protocol, pKi ≥ 8 — is −0.0041 [−0.0119, +0.0014] on MoleculeACE and −0.0062 [−0.0165, +0.0023] on the independent panel: null on both. Across the exploratory grid of 80 comparisons per active definition, **2 are significantly better and 34 worse** under the primary definition (1 and 38 under the secondary). The conformal lower bound is significantly worse in all eight blocks, by up to 0.139 of hit rate, and a post-hoc re-derivation with the **correctly specified one-sided 90 % bound** recovers only 26–39 % of that loss and **none** of the novelty loss. The two positives are the *optimistic* rule with the neighbourhood-residual signal on the independent panel (+0.0094 and +0.0100), winning on 5 and 8 of 17 targets. Every pessimistic rule reduces the share of **novel scaffolds** on the protocol where that metric is defined, by up to 5.2 points on a 28.4 % base. |

The single most useful new sentence the extension supports: **an uncertainty estimate good
enough to rank errors is not thereby good enough to choose what to assay — the rank correlation
between the calibrated σ̂ and the realised error is only 0.14 to 0.28 — and the sign matters:
subtracting uncertainty from a potency ranking costs chemical novelty without buying hit rate,
while adding it costs nothing and sometimes gains a little.**

---

## Stage 1 — independent potency validation

The difficulty family on the independent panel produced per-molecule cells for 192 of its 198
target × protocol × seed combinations; those cells are regenerated rather than committed. The
six absent cells are
`CHEMBL331_Ki` (74 compounds) and `CHEMBL1827_Ki` (94) under splits that `common.split_indices`
refuses as too small; both targets are **excluded by the quality criteria anyway**, and the
refusal is reported rather than worked around.

### E1 — the primary endpoint replicates

Paired per-target difference between the hard/easy RMSE ratio of the k = 16 neighbourhood
dispersion and the cliff/non-cliff ratio, on identical SVR-Tanimoto predictions. Size-weighted
cluster bootstrap over shared-molecule clusters recomputed for this panel.

**Two sizing conditions, kept apart.** They answer different questions and one of them uses a
test label:

| condition | how the subset size is set | uses a test label? | what it answers |
|---|---|---|---|
| `nontest_restricted` — **the declared primary endpoint** (protocol §2.3) | the non-test cliff *fraction*, with cliff labels recomputed inside the non-test molecules alone | **no** | could a practitioner have drawn this subset prospectively, before any test label existed? |
| `cliff_observed` — **strictly matched size** | the test cliff *count* of that target, exactly | **yes, directly** | at exactly the cliff subset's own size, does the label-free axis separate error better? |

The prospective condition is the pre-registered endpoint and the one quoted in the summary; the
strictly matched condition is reported beside it because it is the cleaner like-for-like
comparison of subset sizes and the closed phase's O4 was stated in those terms. Both are in
`tables/mtac_sizing_sensitivity.csv` with the `sizing_depends_on_test_labels` tag, together with
five fixed-fraction sizings as sensitivity.

**Prospective, leakage-free sizing (`nontest_restricted`) — the primary endpoint:**

| stratum | protocol | cliff ratio | label-free ratio | difference | p | targets / clusters |
|---|---|---|---|---|---|---|
| **primary, 19 new targets** | official | 1.2583 | 1.4276 | **+0.1693 [+0.0370, +0.2889]** | 0.020 | 19 / 10 |
| **primary, 19 new targets** | scaffold | 1.1776 | 1.4092 | **+0.2316 [+0.1296, +0.4724]** | < 0.001 | 19 / 10 |
| robustness, 7 structurally disjoint | official | 1.3300 | 1.5193 | +0.1892 [+0.0059, +0.3815] | 0.042 | 7 / 7 |
| robustness, 7 structurally disjoint | scaffold | 1.1316 | 1.5244 | +0.3928 [+0.1414, +0.6594] | < 0.001 | 7 / 7 |
| secondary, 6 shared targets (**a reproduction**) | official | 1.1313 | 1.5210 | +0.3897 [+0.2879, +0.4868] | < 0.001 | 6 / 5 |
| secondary, 6 shared targets (**a reproduction**) | scaffold | 1.0591 | 1.3544 | +0.2952 [+0.2260, +0.3907] | < 0.001 | 6 / 5 |

**Strictly matched size (`cliff_observed`) — a separate, label-dependent condition:**

| stratum | protocol | difference | p | targets won |
|---|---|---|---|---|
| primary, 19 new targets | official | +0.1744 [+0.0332, +0.3177] | 0.023 | 13 of 19 |
| primary, 19 new targets | scaffold | +0.2256 [+0.1367, +0.4387] | < 0.001 | 16 of 19 |
| robustness, 7 disjoint | official | **+0.2128 [−0.0124, +0.4430]** | 0.067 | 5 of 7 |
| robustness, 7 disjoint | scaffold | +0.4064 [+0.2359, +0.6002] | < 0.001 | 7 of 7 |
| secondary, 6 shared | official | +0.3826 [+0.2866, +0.4675] | < 0.001 | 6 of 6 |
| secondary, 6 shared | scaffold | +0.2783 [+0.1912, +0.3621] | < 0.001 | 6 of 6 |

The two conditions agree everywhere except the robustness subset on the official protocol, where
the prospective sizing resolves (p = 0.042) and the strictly matched one does **not**
(p = 0.067). Seven targets in seven clusters is the smallest cell in the study and the subset
fractions differ — 0.334 prospective against 0.378 matched — so the disagreement is a power
statement, not a contradiction. It is reported rather than smoothed over.

For comparison, MoleculeACE gave +0.2617 [+0.1305, +0.3695] official and +0.1603 [+0.1003,
+0.2125] scaffold. Same direction, same order of magnitude, every primary-stratum interval
excluding zero, on a panel curated by other people from a later ChEMBL release with three targets
that are not in ChEMBL at all. **O4 is externally validated, in both sizing conditions, on the
primary stratum.**

**The declared Stage 1 family.** Protocol §2.4 fixes a family of five — {E1, E2 paired, E3, E4,
E5} — Holm-corrected within protocol on the primary stratum. **On the scaffold protocol only
four of the five are available**, because E3 solves the closed form on the official partitions
alone; Holm there runs over four, and the correction is correspondingly weaker. Applied
(`tables/mtac_stage1_families.csv`):

| endpoint | official: statistic, p, p_Holm | scaffold: statistic, p, p_Holm |
|---|---|---|
| **E1 (primary)** | +0.1693, p = 0.0201, **p_Holm = 0.0402** | +0.2316, p < 0.0001, **p_Holm < 0.0001** |
| E2 paired | −0.0723, p = 0.0114, p_Holm = 0.0342 | −0.0063, p = 0.773, p_Holm = 0.773 |
| E3 correlation | r = +0.114, p = 0.641, p_Holm = 0.641 | not applicable (solved on official only) |
| E4 transfer | ρ = 0.721, p = 0.0011, p_Holm = 0.0044 | ρ = 0.706, p = 0.0015, p_Holm = 0.0031 |
| E5 Q4 − Q1 | +0.3967, p < 0.0001, p_Holm < 0.0001 | +0.3929, p < 0.0001, p_Holm < 0.0001 |

**The primary endpoint survives the declared correction on both protocols**, on official with
little room to spare. E3 is the one family member that does not resolve.

### E4 — the signal family does not reproduce at this sample size

| protocol | label-free signals beating the cliff label after Holm, 16-signal family |
|---|---|
| official | **0 of 16** |
| scaffold | 7 of 16 |

The ranking of the signals transfers well — Spearman **0.72** (official, p = 0.0011) and **0.71**
(scaffold, p = 0.0015) against the MoleculeACE ranking — and the point estimates are positive for
14 of 16 signals on official. What does not survive is the multiplicity correction, with 19
targets collapsing into 10 clusters because the panel is kinase-heavy.

> **The "ten of sixteen after Holm correction" claim is a MoleculeACE result and must not be
> stated as a general one.** On an independent panel at this power the correct statement is that
> the pre-declared primary axis resolves and the family as a whole does not.

Within the family, **random-forest ensemble variance is again the strongest label-free axis**
(ratio 1.5399 against dispersion's 1.4276, official), replicating N11 on data it was not found on.
The oracle that reads the evaluated label reaches 2.598, so the best label-free axis recovers
about 34 % of the attainable excess separation — close to the 29 % measured on MoleculeACE.

### E3 — the aggregate agreement was a cancellation between strata

**What the account is calibrated on.** Per target, three observed quantities go in: that
target's **test cliff fraction**, its **test mean squared error**, and its consensus-graph
**degree distribution** (measured from the structures of all 43 800 panel molecules under the
benchmark's own three-channel rule: mean 6.49 neighbours, median 3, 20.7 % isolated). The noise
level σ is then solved by quadrature so the model reproduces that target's cliff fraction
exactly, and the remaining variance `v − σ²` is assigned to real structure. **The only quantity
the account is free to get wrong is how the error splits between the cliff and non-cliff
subsets.** This is a consistency check with one fitted parameter per target, not an
out-of-sample forecast, and the earlier draft did not say so.

**Reported per stratum, as every other Stage 1 endpoint is** (`tables/mtac_theory_by_stratum.csv`):

| stratum | n | predicted | observed | signed residual | mean abs. residual | Pearson r (p) | Spearman ρ (p) |
|---|---|---|---|---|---|---|---|
| **primary, new targets** | 19 | 1.26684 | 1.25828 | **+0.00857** | 0.2131 | **+0.114** (0.64) | +0.274 (0.26) |
| secondary, shared targets | 6 | 1.24618 | 1.13126 | **+0.11492** | 0.1277 | +0.659 (0.15) | +0.771 (0.07) |
| robustness, disjoint | 7 | 1.21862 | 1.33003 | **−0.11141** | 0.2481 | +0.074 (0.87) | +0.036 (0.94) |
| pooled, all 32 (**previously quoted**) | 32 | 1.24966 | 1.25273 | −0.00307 | 0.1932 | +0.239 (0.19) | +0.323 (0.07) |

The earlier draft quoted the pooled row and called the −0.0031 residual a striking aggregate
agreement. **It was a cancellation.** The account over-predicts the ratio by +0.115 on the six
targets shared with MoleculeACE and under-predicts it by −0.111 on the seven structurally
disjoint ones; pooling the two makes the residual nearly vanish. On the declared primary stratum
the residual is +0.0086 — genuinely small — but the mean *absolute* per-target residual there is
**0.213**, against 0.1226 on MoleculeACE, so individual targets are missed by nearly twice as
much.

**The correlation, in a comparable form.** The closed phase's **0.761** is a Pearson *r* on
per-target means (the closed phase's manuscript figure script, `theory_figure`). The earlier
draft compared it to a Spearman ρ, which is not like for like. Both forms, on both datasets:

| | MoleculeACE (30) | MTAC primary stratum (19) |
|---|---|---|
| Pearson r | **+0.761** (p = 1.1 × 10⁻⁶) | **+0.114** (p = 0.64) |
| Spearman ρ | +0.396 (p = 0.030) | +0.274 (p = 0.26) |

Two corrections follow. First, in the like-for-like Pearson form the cross-target correlation
**collapses**, from 0.761 to 0.114. Second, the MoleculeACE 0.761 is itself carried by one
distant target — its own Spearman is 0.396, and the figure code already noted the outlier — so
the closed phase's headline correlation was more fragile than its quotation implied. The rank
agreement that does survive, 0.396 → 0.274, is weak on both datasets and resolves on neither
after the declared Stage 1 correction (E3 p_Holm = 0.641).

The implied noise median is **0.511** log units on the primary stratum, against **0.514**
measured independently from ChEMBL replicate pairs — that part of the account does reproduce.

What this licenses: the closed form still shows that a landscape with no discontinuity anywhere
can reproduce the *level* of the cliff ratio, which is all that is needed for the selection
argument. It does **not** predict which targets have high ratios, on either dataset. This
strengthens limitation 3 and N12, and it is the same conclusion Stage 2 reaches from a different
direction.

### E5 — quartile monotonicity holds here, unlike on the ADMET arm

| stratum | protocol | Q1 | Q2 | Q3 | Q4 | Q4/Q1 | individually monotone |
|---|---|---|---|---|---|---|---|
| primary | official | 0.483 | 0.588 | 0.711 | 0.879 | **1.974** | 10 of 19 |
| primary | scaffold | 0.610 | 0.717 | 0.846 | 1.003 | **1.750** | 7 of 19 |
| robustness | official | 0.503 | 0.593 | 0.796 | 0.991 | 1.994 | 2 of 7 |

Pre-registered endpoint N9 **failed on all four external ADMET datasets** in the closed phase.
It **holds** on an independent potency panel, on both protocols, with every macro mean increasing
monotonically. The earlier failure was a property of porting a tenfold-gap cliff rule across
property scales, not of the endpoint.

### E2 — the ratio compresses on the independent panel too

192 of 192 possible fingerprint cells. Eleven predictors, frozen test partition.

| stratum | protocol | ratio band | width | relative spread of the ratio | relative spread of cliff RMSE |
|---|---|---|---|---|---|
| primary, 19 targets | official | 1.2539 (kernel SVR) – 1.3861 (1-nearest-neighbour) | 0.132 | **10.5 %** | **30.5 %** |
| primary, 19 targets | scaffold | 1.1705 – 1.2318 (extra trees) | 0.061 | **5.2 %** | **25.1 %** |
| robustness, 7 targets | official | 1.2830 – 1.4889 | 0.206 | 16.0 % | 26.1 % |
| secondary, 6 targets | official | 1.1130 – 1.1890 | 0.076 | 6.8 % | 39.1 % |

**The ratio compresses between a third and a fifth of the relative variation that cliff RMSE
itself shows across the same predictors** — the result O1 states, on a panel this project did not
build. As on MoleculeACE, the extremes are both local predictors, so locality does not order the
band.

The paired contrast between the validation-selected kernel model and a plain similarity-weighted
average of 16 fitting labels is **−0.0723 [−0.2127, −0.0144]** (official, p = 0.011) and
**−0.0063 [−0.0964, +0.0321]** (scaffold, p = 0.77). MoleculeACE gave −0.0318 and +0.0258. Same
sign and significance on official, no resolution on scaffold: this is the **protocol instability**
the corrected O1 describes, reproduced rather than repaired.

### Service findings from the panel

* **The deposited cliff labels reproduce from the structures at agreement 1.0000 on all 33
  targets**, 0 mismatches in 43 800 — a cleaner reproduction than MoleculeACE's 0.9999.
* **The cliff-label leak replicates independently.** 2.80 % of non-test molecules owe their cliff
  label only to a test partner (6 244 molecule-cell instances over 192 cells), against 2.97 % on
  MoleculeACE and the 9.7 % of *training* labels that [alamri2026] withdraw. R2 is confirmed on a
  second panel.

---

## Stage 2 — the direct test of the selection mechanism

28 of 30 targets reached the pre-declared minimum; 4 340 evaluation molecules, median 96 per
target. Documents are split at random into halves and each half reduced to its median, 25
re-splits per cell, three seeds. Predictions are fixed and no replicate molecule is in training.

| arm | membership from | error against | ratio |
|---|---|---|---|
| A | y_A | y_A | **1.1726** |
| B | y_A | y_B | **1.1540** |
| A′ | y_B | y_B | 1.1646 |
| B′ | y_B | y_A | 1.1528 |

* **M1 = +0.0186 [−0.0033, +0.0380]** — positive on 17 of 28 targets, **interval includes zero**.
* **M2 = +0.0118 [−0.0006, +0.0234]** under the swap — same direction, also unresolved.
* As a share of the excess: **10.8 % [−1.9 %, +22.0 %]**.

### What the control says the number should have been

The semi-synthetic arm keeps the real structures, the real similarity graph and the real
partitions, replaces the labels with a smooth kernel field plus noise — so that **no
structure-activity discontinuity exists anywhere** and every cliff label is produced by noise —
and solves the noise level per target so the synthetic cliff fraction matches the observed one.
30 targets, 10 repeats, three noise distributions.

| noise | ties | ratio A | ratio B | M1 | share of excess | cliff labels unchanged |
|---|---|---|---|---|---|---|
| Gaussian | none | 1.3453 | **1.0147** | +0.3306 | **95.7 %** | 0.814 |
| Gaussian | matched to the data | 1.3426 | 1.2080 | +0.1346 | **39.3 %** | 0.933 |
| Student-t(3) | none | 1.6407 | 1.0328 | +0.6079 | 94.9 % | 0.837 |
| Student-t(3) | matched | 1.6987 | 1.4509 | +0.2478 | 35.5 % | 0.940 |
| mixture | none | 1.5274 | 1.0209 | +0.5065 | 96.0 % | 0.836 |
| mixture | matched | 1.5131 | 1.3226 | +0.1905 | 37.1 % | 0.938 |

Under pure selection with no ties, **ratio B returns to 1.0 and M1 recovers 95–96 % of the
excess**, which is what the mechanism requires: membership assigned from one measurement cannot
inflate error measured against an independent one. Matching the observed tie structure cuts the
recoverable signal to **35–39 %**. The control runs on the 30 MoleculeACE targets and matches
their mean tie share, **0.618**; the replicate test's own 28 targets have a median tie share of
**0.667**, so if anything the control understates how much ties cost on the panel the test
actually used.

### The honest conclusion, and why it is not a null result about the mechanism

Observed 10.8 % against a 39 % reference is a large shortfall, and the point estimate does not
resolve. Two measurements settle how to read it:

1. **The two halves agree more closely than ties alone explain.** Cliff membership is unchanged
   between arms for **97.2 %** of real molecules, against **93.3 %** in the matched-tie control.
   Document halves share assay protocols, laboratories and in many cases the original
   measurement; they are not two draws from the same noise process.
2. **The measured spread is far below the implied noise.** The within-compound cross-document
   standard deviation is **0.190** log units, while the noise level the cliff metric implies for
   the same targets is **0.41–0.49**. The records disagree much less than the metric's own
   geometry says a measurement should.

> **Published repeated bioactivity measurements in ChEMBL are not independent enough to decide
> whether conditioning on the evaluated measurement produces the activity-cliff error excess.**
> The experiment runs, both arms point in the direction the account predicts, and the design's
> power is quantified rather than asserted. No causal share is claimed, in either direction, and
> the shortfall is **not** reported as evidence against the mechanism: it is equally consistent
> with a weak mechanism and with a design that cannot see a strong one.

Settling it needs measurements that are independent by construction — the same compounds assayed
twice in one laboratory, or a prospective replicate panel. That is the single most valuable
experiment this project could still run, and it is not a computational one.

---

## Stage 3 — modern molecular models

151 graph cells: 79 for GINE and MPNN, of which the 72 inside the pre-declared 12-target
fallback subset are reported and 7 are kept as supplementary, plus **72 for GraphCliff** on
exactly the same cells. GINE and MPNN run through `graph_models.run_target_graph` unchanged;
GraphCliff runs through `graphcliff_bridge.py`, which drives the authors' own architecture,
featurisation, collation and training step — vendored unmodified under MIT in
`vendor/graphcliff/` — on this project's partitions. In all three the partitions, the fitting
data (70 % of the training partition, so no model gets more than the kernel model did),
validation-only configuration selection and `common.evaluate` are the ones the fingerprint
families used. Every comparison below is restricted to cells that exist for both families,
12 targets in 8 clusters.

> **Two confounds removed, and they are the reason this arm exists.** GraphCliff's own driver
> carves its validation split out of the training partition **stratified on `cliff_mol`**, and
> trains on 90 % of that partition. This project never lets the cliff label choose a partition,
> and holds its fitting set to 70 %. Published GraphCliff numbers (macro RMSE 0.665, cliff 0.757)
> come from their protocol and are **not** comparable to the numbers below; they are not
> contradicted by them either. The question here is different: at equal data and equal
> partitions, does a cliff-aware architecture move the metric?

### G1 — the ratio is as insensitive to a graph model as to a fingerprint one

| family | protocol | band | width |
|---|---|---|---|
| **GraphCliff (cliff-aware, 4 read-outs)** | official | **1.2381 – 1.2851** | **0.047** |
| GINE and MPNN (8 read-outs) | official | 1.2490 – 1.3013 | 0.052 |
| fingerprint (11 predictors, same targets) | official | 1.2780 – 1.3941 | 0.116 |
| **GraphCliff** | scaffold | **1.2055 – 1.2312** | **0.026** |
| GINE and MPNN | scaffold | 1.2082 – 1.2506 | 0.043 |
| fingerprint | scaffold | 1.2305 – 1.2911 | 0.061 |

All three graph families together span 0.063 on official, against the fingerprint family's 0.116
on the same targets, and the whole range lies inside the 1.1297–1.2973 band the 22
fingerprint-family predictors occupied on the full MoleculeACE panel, bar 0.004 at the top (GINE's
three-seed ensemble, 1.3013). Graph cliff RMSE itself ranges 0.823–0.873 on official.

**The architecture built specifically for activity cliffs produces the most compressed ratio of
any model in this study.** A whole change of model family — including to a model whose stated
purpose is to handle the phenomenon the metric claims to measure — moves the ratio by less than
the choice of fingerprint predictor does. Limitation 13 is closed, and it is closed in the
direction the project predicted.

### G2 — the comparison holds when a graph model is the thing being scored

The label-free signals come from the frozen difficulty cells and the errors from the graph
predictions, joined on canonical SMILES within a cell with the labels checked for agreement.

**Which sizing this is.** G2 takes its subset size from `frac_restricted` in
`audit/final_independent/nontest_cliff_fraction.csv` — the **prospective, leakage-free**
non-test cliff fraction, the same rule as Stage 1's primary endpoint E1 and *not* the strictly
matched `cliff_observed` count. An earlier draft of this section called it matched-size. The
strictly matched condition was never computed for the graph families, so no G2 number here may
be read as one.

| protocol | GINE and MPNN | GraphCliff | intervals excluding zero |
|---|---|---|---|
| official | +0.199 to +0.306 | **+0.294 to +0.357** | 12 of 12 |
| scaffold | +0.086 to +0.158 | **+0.169 to +0.193** | 11 of 12 |

**24 of 24 read-outs positive, 23 of 24 resolving**, at prospective sizing, and the effect is
*largest* for the cliff-aware architecture (8 of 8 positive, 8 of 8 resolving). O4 is not a property of the
fingerprint model family, and a model designed for cliffs does not make the label-conditioned
subset a better stratification of its error.

### G3 — at equal fitting data the graph models do not beat the kernel baseline

Paired per-target cliff RMSE, 12 targets, 8 clusters.

| comparison | graph higher | significantly |
|---|---|---|
| against the validation-selected kernel SVR | **24 of 24** | 18 of 24 |
| ... GraphCliff alone | **8 of 8** | 6 of 8 |
| against a plain 16-neighbour local mean | lower in 16 of 24 | 3 of 24 |

Official protocol, three-seed ensembles: the reference kernel model (`Global-selected`, the validation-selected Tanimoto SVR) reaches **0.8008** cliff RMSE, GINE
**0.8228** (+0.022 [−0.021, +0.064]), **GraphCliff 0.8264** (+0.026 [−0.030, +0.078]), the plain
16-neighbour mean **0.8787**. Single seeds of every graph family are significantly worse than the
kernel model, by 0.032 to 0.090.

**All three graph families sit between a plain local average and a tuned Tanimoto kernel, nearer
the local average, and the cliff-aware one is indistinguishable from ordinary message passing.**
GraphCliff's ensemble does beat the local mean significantly on official (−0.052 [−0.105,
−0.005]), which is the one thing it clearly achieves here. This replicates R4 under this
project's own protocol with the fitting data held equal, which published comparisons do not do.

> Absolute errors here are **not** comparable to the published GraphCliff or ACANet numbers,
> which come from their own protocols and 90–100 % of the training partition against this
> project's 70 %, and in GraphCliff's case from a validation split stratified on the cliff label.
> Nothing above contradicts their reported performance; it answers a different question.

---

## Stage 4 — uncertainty-aware screening under an assay budget

180 cells on MoleculeACE and 114 on the independent panel: 30 and 19 targets, 2 protocols,
3 seeds, 5 uncertainty signals, 6 strategies, budgets from 1 % to 50 % of the candidate pool.

**The pre-registered degeneracy exclusion triggered on the independent panel.** A pool with
fewer than 5 actives or more than 95 % actives is excluded from the primary aggregate, and the
list is produced before any strategy is scored. No MoleculeACE pool is degenerate under either
definition. On the independent panel **2 of 19 targets are**, under both: `CHEMBL301_Ki` and
`CHEMBL4501_Ki` at pKi ≥ 8, and `CHEMBL203_Ki` and `CHEMBL301_Ki` at the train quantile. An
earlier draft of this section said the exclusion never triggered.

The surviving count is therefore **not uniform across blocks**, and each table below carries its
own: at pKi ≥ 8 both protocols aggregate **17 targets in 10 clusters**; at the train quantile,
official aggregates 17 and **scaffold aggregates 18**, because one of the two targets degenerate
there recovers a usable pool under the scaffold split.
`tables/screening_degenerate_pools_*.csv` carries the full list.

**What is primary and what is exploratory.** `docs/protocols/EXTENSION_PROTOCOL.md` §5.2 and §5.6 and the
constants at the head of `screening_simulation.py` fix one primary cell before any result
existed: Precision@K at the primary budget, **pKi ≥ 8.0 actives** (the fixed
medicinal-chemistry criterion — the train-derived 90th percentile is the *secondary*
definition), the **random-forest ensemble variance** signal (`PRIMARY_SIGNAL`), the **official**
protocol, strategy 3 (ŷ − κσ̂) minus strategy 2 (ŷ). Holm runs over the declared family of four
strategies within that cell. Everything else below — the other four signals, the scaffold
protocol, the secondary active definition, the other metrics — is **exploratory**, carries no
family-wise claim, and is reported because the protocol says every endpoint is reported.

An earlier draft of this section quoted the secondary active definition in the headline and
counted the whole 80-cell grid as though it were one corrected family. Both are corrected here.

### S1 — the primary endpoint does not resolve

Precision@K at the primary budget (5 % of the pool, floor 10), paired per-target difference
against ranking by predicted activity, cluster bootstrap, Holm over the family of four.

| panel | strategy 3 − strategy 2 | 95 % CI | p | p_Holm | targets won |
|---|---|---|---|---|---|
| MoleculeACE (30 targets, 12 clusters) | −0.0041 | [−0.0119, +0.0014] | 0.141 | 0.424 | 3 of 30 |
| independent panel (17 targets, 10 clusters) | −0.0062 | [−0.0165, +0.0023] | 0.118 | 0.229 | 3 of 17 |

**The declared primary endpoint fails to resolve on both panels.** The declared direction was
positive; the point estimate is negative on both; the interval spans zero on both. That is a
null, and under the protocol's own rule (§6) a null is reported as a failure to resolve and
never as equivalence. It is not a demonstration that the penalty is harmful — the harm result
below comes from other strategies and other endpoints.

### S2 — the three other strategies, and the split between pessimism and optimism

Primary signal, Precision@K at the primary budget, pKi ≥ 8 actives. `*` marks Holm-significant
within the family of four.

| panel / protocol | baseline | ŷ − κσ̂ | lower bound | reliability filter | ŷ + κσ̂ | random |
|---|---|---|---|---|---|---|
| MoleculeACE, official | 0.8876 | −0.0041 | **−0.0181\*** | −0.0005 | −0.0084 | −0.5819 |
| MoleculeACE, scaffold | 0.8115 | **−0.0098\*** | **−0.0345\*** | **−0.0154\*** | −0.0026 | −0.5043 |
| panel, official | 0.7279 | −0.0062 | **−0.1047\*** | **−0.0292\*** | +0.0102 | −0.4996 |
| panel, scaffold | 0.6600 | −0.0025 | **−0.0653\*** | **−0.0226\*** | +0.0075 | −0.4324 |

Under the secondary (train-quantile) definition the same four rows read, in the same order:
penalty −0.0087, −0.0104, −0.0146, +0.0008; lower bound −0.0877\*, −0.0725\*, −0.1386\*,
−0.0878\*; reliability filter −0.0062, −0.0219\*, −0.0246\*, −0.0197\*; optimistic +0.0007,
+0.0037, +0.0111, +0.0035.

Two statements survive both definitions and both panels:

* **The conformal lower bound is significantly worse in all eight blocks**, by 0.018 to 0.139 of
  hit rate. This is the clearest result in Stage 4.
* **The optimistic rule is the only one that is ever better, and it is not uniformly safe.** With
  the primary signal it is non-negative on the independent panel in all four protocol ×
  definition blocks (+0.0102, +0.0075, +0.0111, +0.0035). Across all five signals its mean
  difference is +0.0021 on the panel at pKi ≥ 8 but −0.0024 there at the train quantile, and
  −0.0027 and +0.0037 on MoleculeACE — it does not have a uniformly non-negative mean. On
  Precision@K it is Holm-significantly better in two exploratory cells and **worse in three**.
  Every statement about it has to name the signal.

### Where an uncertainty-aware rule does win

Across the exploratory grid — 4 strategies × 5 signals × 2 protocols on each panel, 80
comparisons per active definition — the counts are:

| active definition | Holm-significantly **better** | Holm-significantly worse |
|---|---|---|
| **pKi ≥ 8 (primary)** | **2 of 80** | 34 of 80 |
| train quantile 90 (secondary) | 1 of 80 | 38 of 80 |

The three positive cells, all on the independent panel, all exploratory:

| definition | protocol | strategy | signal | delta | 95 % CI | p_Holm | targets won |
|---|---|---|---|---|---|---|---|
| pKi ≥ 8 | official | **optimistic** | neighbourhood \|residual\| | **+0.00944** | [+0.0016, +0.0200] | 0.036 | 5 of **17** |
| pKi ≥ 8 | scaffold | **optimistic** | neighbourhood \|residual\| | **+0.00997** | [+0.0022, +0.0267] | 0.004 | 8 of **17** |
| train q90 | scaffold | uncertainty-penalised | 1 − NN similarity | +0.0112 | [+0.0009, +0.0181] | 0.038 | 5 of **18** |

What these do and do not support. They are real: the intervals come from the same cluster
bootstrap as everything else, and the two optimistic cells agree across both protocols on the
same panel with the same signal, which is more than a single test surviving by chance would
usually give. They are also small — about one percentage point of hit rate — they win on a
minority of targets (5, 8 and 5), they do not appear on the benchmark panel at all, and they
were not pre-specified. **They are evidence that an optimistic use of uncertainty is sometimes
mildly useful, on one panel, and no evidence of a generally effective method.** The honest form
of the Stage 4 headline is therefore directional, not absolute: *pessimistic* use of uncertainty
costs hit rate reliably and chemical novelty reliably; *optimistic* use costs nothing and
occasionally gains a little.

Also, the optimistic rule is not uniformly safe. On Precision@K it is Holm-significantly worse
in three exploratory cells and better in two — worse with 1 − NN similarity on the MoleculeACE
scaffold protocol (−0.0084) and on the panel's official protocol (−0.0046), and with
neighbourhood dispersion on the panel's scaffold protocol under the secondary definition
(−0.0141); better with the neighbourhood residual on both of the panel's protocols. **The sign
of its effect depends on the signal**, and the signal that pays is the one that measures how
large the residuals are nearby, not how far the molecule is from the training set.

### Is σ̂ a standard deviation? Not in the tail

Measured on the saved test predictions alone, no refitting
(`scripts/uncertainty_calibration.py`, `tables/screening_sigma_calibration_*.csv`):

| quantity | nominal | MoleculeACE | independent panel |
|---|---|---|---|
| one-sided coverage of the conformal lower bound | 0.900 | 0.946 – 0.960 | 0.940 – 0.961 |
| share within ± 1 σ̂ | 0.683 | 0.656 – 0.685 | 0.648 – 0.681 |
| share within ± 2 σ̂ | 0.954 | 0.918 – 0.926 | 0.902 – 0.917 |
| mean \|e\| ÷ σ̂ √(2/π) | 1.000 | 1.026 – 1.051 | 1.006 – 1.057 |
| Spearman(σ̂, \|e\|) | — | 0.137 – 0.275 | 0.165 – 0.282 |

Three things follow, and they are the mechanism behind the rest of Stage 4.

1. **σ̂ is a good error *scale* and not a calibrated standard deviation.** The half-normal
   rescaling is accurate to 1–6 % in the body of the distribution, and the ±1 σ̂ share is close
   to Gaussian — but the ±2 σ̂ share falls 3–5 points short of 0.954 on every signal and both
   panels. The residuals are heavier-tailed than the rescaling assumes. The protocol's word
   "calibrated" is corrected to "calibrated in pKi units" throughout: the units are right, the
   distributional shape is not.
2. **Strategy 4 is a 95 % lower bound wearing a 90 % label, and that is a property of its
   construction, not a calibration defect.** It scores by ŷ − q̂ σ̂ where q̂ is the conformal
   quantile of the **absolute** normalised residual at α = 0.1 — the half-width of a two-sided
   90 % interval. Under a symmetric error distribution the lower edge of such an interval is a
   ~95 % one-sided bound, so the measured 0.94–0.96 is exactly what the construction implies.
   The earlier draft called this over-coverage and read it as miscalibration; it is neither. What
   it does mean is that **Stage 4's strategy 4 was more conservative than the pessimistic rule it
   was meant to test**, which is a reason to check the correctly specified one-sided bound — done
   as a post-hoc sensitivity analysis below.
3. **The rank information is weak.** Spearman(σ̂, |e|) is 0.14 to 0.28. The signals are
   informative about error — significantly so — but far too weakly to pay for distorting a
   potency ranking. This is the quantitative core of the concept the paper is built on.

### Post-hoc sensitivity: the correctly specified one-sided lower bound

**This analysis was not pre-registered.** It was prompted by a review remark after Stage 4 had
been read out, it is declared in `docs/protocols/EXTENSION_PROTOCOL.md` §5.8, and nothing it finds may be quoted
as a planned result.

**What was wrong with strategy 4, and what was not.** The strategy scores by ŷ − q̂ σ̂ where q̂ is
the split-conformal quantile of the **absolute** normalised residual at α = 0.1 — the half-width
of a two-sided 90 % interval. The lower edge of such an interval is, under symmetric errors, a
~95 % one-sided bound, so the measured one-sided coverage of 0.94–0.96 is what the construction
implies and is **not** a calibration defect. The correct 90 % lower bound takes the (1 − α)
quantile of the **signed** score s = (ŷ − y)/σ̂, because y ≥ ŷ − q σ̂ ⟺ s ≤ q. Under symmetry that
sits at the 0.80 quantile of |s| rather than the 0.90 one, so the signed bound is **less
pessimistic**. The question this section settles is whether Stage 4's negative result for
strategy 4 was an artefact of that extra conservatism.

**How it was computed.** The frozen cells save per-molecule predictions for the test partition
only, so the calibration scores the signed quantile needs are not on disk. They were recomputed
from the same data, the same partitions and the **stored** `svr_C` — no grid searched, no
hyperparameter selected, no architecture or dataset added — and every cell had to reproduce its
frozen test predictions, its frozen σ̂ and its frozen `conformal_q` before it was used.
**180 of 180 and 114 of 114 cells passed all three gates**, to 1 × 10⁻⁸. Scoring then used the
saved test columns alone. `scripts/signed_conformal_sensitivity.py`,
`tables/signed_conformal_{per_cell,endpoints}_*.csv`.

**The quantile does shrink, as the algebra says it must**: mean q̂ falls from 1.82–1.92 to
1.31–1.44 on MoleculeACE and from 2.06–2.30 to 1.52–1.53 on the independent panel.

**Hit rate: the loss shrinks by about a third and does not go away.** Mean over the five signals,
Precision@K at the primary budget, pKi ≥ 8 actives:

| panel / protocol | two-sided edge (as used) | one-sided 90 % (post hoc) | recovered | Holm-significant |
|---|---|---|---|---|
| MoleculeACE, official | −0.0212 | **−0.0132** | 38 % | 5 of 5 → **4 of 5** |
| MoleculeACE, scaffold | −0.0475 | **−0.0288** | 39 % | 5 of 5 → **4 of 5** |
| panel, official | −0.0744 | **−0.0457** | 39 % | 5 of 5 → **5 of 5** |
| panel, scaffold | −0.0678 | **−0.0504** | 26 % | 4 of 5 → **3 of 5** |

No cell turns positive. On the independent panel every signal remains significantly worse on the
official protocol, the ensemble-variance bound still costing 0.064 of hit rate against 0.105
before. **Y2 survives the correction**: a conformal lower bound is a poor screening score because
it reorders candidates by a quantity that is only weakly related to potency, not because the
particular bound was too wide.

**Novel chemistry: nothing is recovered.** Official protocol, where the metric is defined:

| panel | two-sided edge | one-sided 90 % |
|---|---|---|
| MoleculeACE | −0.0337 mean, 5 of 5 significant | **−0.0344 mean, 5 of 5 significant** |
| independent panel | −0.0396 mean, 1 of 5 significant | −0.0333 mean, 2 of 5 significant |

On MoleculeACE the correctly specified bound loses *slightly more* novel chemistry than the
over-conservative one, for three signals of five. **The novelty cost is therefore not a side
effect of excessive width at all** — it comes from the reordering itself, from preferring
candidates the model has already seen, and it is the part of X3 that the correction leaves
completely intact.

**What this changes in the paper.** One sentence of mechanism is withdrawn — the bound was never
miscalibrated — and replaced by a sharper one: *even a correctly specified 90 % lower bound costs
hit rate and costs novel chemistry.* That is a stronger statement than the original, because it
can no longer be answered with "you used the wrong quantile".

### S4 — secondary metrics, official protocol, primary signal

Secondary active definition (where the effect is largest), MoleculeACE:

| metric | baseline | lower bound | difference | targets worse |
|---|---|---|---|---|
| Recall@K | 0.3730 | 0.3255 | **−0.0476 [−0.0643, −0.0315]** | 30 of 30 |
| enrichment factor | 6.759 | 5.937 | **−0.822 [−1.063, −0.558]** | 30 of 30 |
| Top-K regret (log units) | 0.4250 | 0.5239 | **+0.0989 [+0.0700, +0.1253]** | 26 of 30 |

The uncertainty penalty and the reliability filter also raise regret significantly (+0.0131 and
+0.0170): they systematically buy molecules whose true potency is lower than those the baseline
would have bought. On the independent panel the lower bound costs −0.1297 of recall and 1.351 of
enrichment, and the optimistic rule is significantly *better* on Top-K regret
(−0.0206 [−0.059, −0.003]).

### S3 — the harm endpoint, and why it is an official-protocol result only

Share of the selected molecules whose Bemis–Murcko scaffold is **absent from the fitting set**.

**This metric is defined only on the official protocol.** The scaffold protocol splits on
Bemis–Murcko groups, so every test molecule's scaffold is absent from the fitting set by
construction: the baseline share is exactly 1.0000 and every strategy's difference is exactly
0.0000, for all five signals and both panels. Those 20 cells per panel carry no information and
are excluded from the harm claim. An earlier draft pooled them into the counts.

Official protocol, MoleculeACE, baseline 0.2838 — both active definitions give the same table to
four decimals, because the selection does not depend on the threshold:

| signal | − κσ̂ | lower bound | reliability filter | + κσ̂ |
|---|---|---|---|---|
| ensemble variance | **−0.0246** | **−0.0519** | **−0.0109** | +0.0080 |
| neighbourhood dispersion | **−0.0140** | **−0.0263** | −0.0044 | **−0.0072** |
| neighbourhood \|residual\| | **−0.0157** | **−0.0298** | **−0.0127** | **−0.0102** |
| 1 − nearest-neighbour similarity | **−0.0161** | **−0.0398** | **−0.0076** | +0.0079 |
| learned combination | **−0.0139** | **−0.0207** | **−0.0118** | +0.0020 |

Bold marks Holm-significant. **Every pessimistic rule reduces the share of novel scaffolds, for
every signal: 15 of 15, 14 of them Holm-significant** — the conformal lower bound by 5.2 points
on a 28.4 % base, an 18 % relative loss of unfamiliar chemistry. On the independent panel
(baseline 0.3212) the direction repeats in **11 of 15** with **4** Holm-significant, so the loss
of novel chemistry is established on the benchmark and supported, not established, on 19 targets
in 10 clusters.

Scaffold *coverage within the selection* **does not resolve**: of the same 15 combinations, 13
are negative on MoleculeACE official but only 2 reach Holm significance, and none do on the
panel. Under §6 that is a failure to resolve and not a demonstration that coverage is unchanged.
What is established is the narrower statement: the molecules lost are specifically ones whose
chemotype the model has never seen.

**The cliff-compound share moves in a signal-dependent direction.** For the conformal lower
bound on MoleculeACE official, a dispersion or residual penalty removes cliff compounds
(−0.0467 and −0.0381, Holm-significant) because dispersion is elevated exactly where cliffs
are, while a similarity-based penalty does the **opposite** and retains them (+0.0424,
Holm-significant), because cliff compounds lie closer to the training set than non-cliff
compounds — the finding [alamri2026] report and this project corroborated (R3). On the
independent panel the dispersion direction repeats and strengthens (−0.0793, Holm-significant)
but the similarity inversion does **not** reproduce for the lower bound (−0.0066, p_Holm 0.57);
it reproduces instead for the weaker pessimistic rules (reliability filter +0.0098,
p_Holm 0.0069). The mechanism is supported; its magnitude is panel-dependent.

### Risk–coverage: the signals do rank errors

| signal | AURC (official) | Spearman with \|error\| |
|---|---|---|
| **ensemble variance (RF)** | **0.4109** | **0.290** |
| neighbourhood dispersion | 0.4225 | 0.263 |
| neighbourhood \|residual\| | 0.4316 | 0.240 |
| 1 − nearest-neighbour similarity | 0.4471 | 0.210 |
| learned combination | 0.4479 | 0.217 |

The signals are informative about error — ensemble variance best, as in the closed phase — and
that is exactly the point. **Ranking errors well and choosing assays well are different
problems.** A molecule is uncertain because the model has little relevant training data near it,
and in a potency pool that is correlated with being *interesting*, not with being inactive. A
pessimistic rule removes the molecules the campaign most needs to see; an optimistic rule, which
uses the same signal with the opposite sign, does not.
---

## Reviewer-motivated extension — native pairing and probability ranking

**Not pre-registered.** `docs/protocols/REVIEWER_EXTENSION_PROTOCOL.md` was written and frozen before any number
in this section was computed, in response to review of the finished manuscript. Nothing here is a
planned endpoint and nothing here changes the status of Stage 1–4.

294 cells recomputed from the same data, the same partitions and the **stored** hyperparameters.
**180 of 180 and 114 of 114 reproduced their frozen SVR predictions, their frozen RF predictions
and their frozen σ̂ to 1 × 10⁻⁸.** No grid was searched, no model was added.

### N1 — the result does not depend on the mismatched pair; it gets slightly stronger

Arm A is the Stage 4 pairing (SVR point predictions, random-forest variance). Arm B is native:
point predictions and uncertainty from the **same** random forest. The two baselines are close
enough to compare — potency-only ranking gives 0.8876 (SVR) against 0.8895 (RF) on MoleculeACE
official, and 0.7279 against 0.7210 on the panel — so the arms differ in the pairing, not in the
quality of the ranking they start from.

Precision@K, counted over all eight blocks (2 panels × 2 protocols × 2 active definitions):

| strategy | arm A better / worse | arm B better / worse | arm A mean Δ | arm B mean Δ |
|---|---|---|---|---|
| uncertainty penalty ŷ − κσ̂ | 0 / 2 | 0 / 2 | −0.0078 | −0.0084 |
| reliability filter | 0 / 6 | 0 / 3 | −0.0250 | −0.0282 |
| optimistic ŷ + κσ̂ | **2** / 0 | 0 / **1** | +0.0045 | −0.0026 |
| two-sided conformal edge | 0 / 7 | 0 / 7 | −0.0759 | −0.0893 |
| one-sided 90 % bound | 0 / 7 | 0 / 6 | −0.0517 | −0.0621 |
| **P(Y ≥ t), gaussian** | **1** / 0 | 0 / 0 | +0.0032 | +0.0057 |
| **P(Y ≥ t), empirical** | **1** / 0 | 0 / 0 | +0.0017 | +0.0033 |

At the primary cell — official protocol, pKi ≥ 8 — the native penalty gives **+0.0001** on
MoleculeACE and **−0.0016** on the panel, neither resolving. By the decision rule fixed in
advance (§2 of the reviewer protocol), **the Stage 4 conclusion survives the native pairing**: the
penalty does not resolve above zero on either panel and both conformal bounds stay negative.

Two things are worth stating beyond that.

* **Pessimism is *more* costly when the pair is native**, not less: the conformal bounds lose
  −0.089 and −0.062 of hit rate on average in arm B against −0.076 and −0.052 in arm A. Sharing
  the model between the prediction and the uncertainty does not rescue the rule; it sharpens the
  penalty's grip on the same ranking.
* **The optimistic rule's advantage does not survive the change.** Its two Holm-significant wins
  in arm A become zero wins and one significant loss in arm B. The manuscript already describes
  it as signal-dependent; it is also **pairing-dependent**, and that qualification belongs in the
  text.

### N2 — ranking by P(Y ≥ t) is well calibrated, and still does not beat ranking by potency

The comparator the manuscript's own Discussion argues for. Two estimators, both using
fit/validation/calibration only: Φ((ŷ − t)/σ̂), and the empirical distribution of the signed
normalised calibration residuals. They agree at Spearman **0.98 and 0.98 in the median cell**
(mean 0.981 and 0.950), so the distributional assumption drives nothing in the typical target —
but not in every one: the two orderings fall below 0.80 in **0.8 % of MoleculeACE cells and 3.7 %
of the panel's**, the worst at 0.43. Both estimators give the same conclusion below, so the
disagreement changes no finding; it is reported because "the assumption does not matter" would be
too strong a reading of an average.

**The probabilities are good.** On the test partition, averaged over targets:

| panel / arm | Brier | constant at the training rate | skill | reliability | resolution | ECE |
|---|---|---|---|---|---|---|
| MoleculeACE, RF | 0.1078 | 0.1871 | **0.424** | 0.0095 | 0.0858 | 0.059 |
| MoleculeACE, SVR | 0.1050 | 0.1871 | **0.439** | 0.0096 | 0.0885 | 0.059 |
| panel, RF | 0.0804 | 0.1327 | **0.394** | 0.0157 | 0.0640 | 0.064 |
| panel, SVR | 0.0789 | 0.1327 | **0.405** | 0.0149 | 0.0647 | 0.063 |

The reliability term is an order of magnitude below the resolution term, the expected calibration
error is 4–7 points, and the reliability curve sits close to the diagonal and slightly
under-confident on both panels. These are usable probabilities, not a formality.

**And ranking by them does not beat ranking by predicted potency.** In the native arm: **0
Holm-significant wins and 0 significant losses** out of eight blocks, positive in six, mean
+0.0057 (gaussian) and +0.0033 (empirical). In arm A, one significant win and no losses. They are
the **only strategies never significantly worse in either arm** — which is a real distinction
from every pessimistic rule — but the gain over the baseline never resolves.

**They are not free either.** On MoleculeACE official with the native pair they reduce the
unseen-scaffold share by −0.029 (gaussian) and −0.027 (empirical) and raise Top-K regret by +0.08
to +0.10, while recall moves by +0.002. The probability rule buys its small, unresolved hit-rate
gain with the same currency the pessimistic rules spend: familiar chemistry.

**What this does to the manuscript's argument.** Section IV says that maximising expected hits
requires ranking by P(Y ≥ t | x, D) rather than by a lower quantile of potency. The comparative
half of that claim is **confirmed, decisively**: probability ranking beats both conformal bounds
by 6 to 13 points of hit rate in every block. The absolute half is **not confirmed**: with σ̂ as
it is available in practice, probability ranking is statistically indistinguishable from simply
ranking by ŷ. The reason is visible in the diagnostics — the probabilities are well calibrated,
but σ̂ varies too little relative to the spread in ŷ for Φ((ŷ − t)/σ̂) to reorder the top of the
list much, and where it does reorder, it moves unfamiliar chemistry down.

### Absolute values, not only differences

`tables/native_screening_absolute_{moleculeace,mtac}.csv` carries every metric for every
strategy, arm, protocol and active definition. MoleculeACE, official, pKi ≥ 8, native arm:

| strategy | Precision@K | Recall@K | EF | Top-K regret | unseen scaffolds |
|---|---|---|---|---|---|
| random | 0.2893 | 0.0516 | 0.92 | 2.265 | **0.3946** |
| potency-only | **0.8895** | 0.2093 | 3.724 | 0.4354 | 0.2846 |
| ŷ − κσ̂ | 0.8895 | 0.2084 | 3.707 | 0.4453 | 0.2670 |
| reliability filter | 0.8769 | 0.1969 | 3.550 | 0.4865 | 0.2744 |
| ŷ + κσ̂ | 0.8761 | 0.2059 | 3.660 | 0.4583 | 0.2961 |
| two-sided edge | 0.8639 | 0.1897 | 3.421 | 0.5581 | 0.2452 |
| one-sided 90 % | 0.8701 | 0.1939 | 3.490 | 0.5269 | 0.2484 |
| P(Y ≥ t) gaussian | **0.8918** | **0.2115** | **3.755** | 0.5172 | 0.2562 |
| P(Y ≥ t) empirical | 0.8903 | 0.2113 | 3.752 | 0.5346 | 0.2575 |

The absolute table makes one point the difference tables hide: **random selection has the highest
unseen-scaffold share of any strategy** (0.39 against 0.28 for potency-only). Every informed rule
trades novelty for yield, and the pessimistic ones trade the most of it for the least.

### Individual models on the 12 common targets

`tables/model_comparison_12_targets.csv`, one row per predictor, no family pooled with a model:

| official protocol | RMSE | cliff RMSE | non-cliff RMSE | cliff / non-cliff |
|---|---|---|---|---|
| Tanimoto SVR | 0.6925 | **0.7961** | 0.6390 | 1.280 |
| GINE | 0.7089 | 0.8228 | 0.6578 | 1.299 |
| GraphCliff | 0.7114 | 0.8264 | 0.6609 | 1.284 |
| Random forest | 0.7230 | 0.8327 | 0.6667 | 1.303 |
| MPNN | 0.7369 | 0.8437 | 0.6924 | 1.271 |
| 16-neighbour local mean | 0.7502 | 0.8787 | 0.6867 | 1.307 |
| 1-nearest neighbour | 0.8706 | 1.0424 | 0.7664 | 1.393 |
| *selection rule:* validation-selected classical | 0.6983 | 0.8008 | 0.6443 | 1.277 |

**A labelling correction the table forces.** The closed phase's reference row, `Global-selected`,
is not a model: it is whichever of SVR, random forest and extremely randomised trees had the
lowest validation RMSE on that target. Its cliff RMSE is **0.8008**; the pure Tanimoto SVR's is
**0.7961**. A table that prints 0.8008 under the name "Tanimoto SVR" is mislabelled. The G3
conclusion is unaffected and in fact slightly strengthened — every graph read-out is above the
true SVR by more than it is above the selection rule — but the row must be renamed.

### The estimand check

`tables/estimand_check.csv`. For all 36 Stage 1 and Stage 4 endpoints the bootstrap median lies
within **1.8 % of the interval width** of the point estimate, and the largest departure of the
draw *mean* is +0.020 (E1 scaffold). The reported point estimate is the unweighted mean over
targets; the cluster bootstrap's ratio-of-means has the same population target, which the medians
confirm. The visible asymmetry of some intervals is bootstrap skewness at ten clusters, not a
second estimand. **No interval needed recomputation.** The genuinely different estimand — the
unweighted mean of cluster means — gives +0.149 against +0.169 on E1 official and is not used
anywhere in the study.
---

## What the extension changes about the project's claims

1. **O4 is externally validated** and should be stated with the independent panel's numbers
   beside the benchmark's, **in both sizing conditions and labelled as two conditions**: the
   prospective leakage-free sizing that was pre-registered (+0.169 / +0.232) and the strictly
   matched size that uses the test cliff count (+0.174 / +0.226).
2. **The "ten of sixteen" statement is benchmark-specific.** At 19 targets in 10 clusters the
   family-wide result does not reproduce on the official protocol, even though the ranking
   transfers at Spearman 0.72. The paper must state the primary axis result and the ranking
   transfer, not the count.
3. **O2 is weakened, consistently, from three directions.** The per-target correlation
   collapses from **0.761 to 0.114** in the like-for-like Pearson form; the apparently exact
   aggregate agreement turns out to be a **cancellation between strata** (+0.115 against
   −0.111), leaving +0.0086 on the primary stratum with a mean absolute per-target residual of
   0.213; and the direct replicate test cannot find the attenuation the mechanism requires. The
   selection account remains a *sufficient* account of the **level** of the gap, which is all the
   diagnostic argument needs; the evidence that it is the operative per-target mechanism has got
   weaker, not stronger.
4. **N9 is overturned in the right direction**: quartile monotonicity fails when a tenfold cliff
   rule is ported to ADMET property scales, and holds on an independent potency panel.
5. **A new result with a constructive edge, and it is directional rather than absolute**: the
   pre-registered uncertainty penalty does not resolve on either panel; pessimistic variants are
   significantly worse on hit rate, recall, enrichment and regret, and cost novel chemistry; and
   the *optimistic* use of the same signals costs nothing and is significantly better in three
   exploratory cells on the independent panel. This is the decision-level validation limitation
   14 said the project lacked — and the answer is that the field's recommendation fails in the
   sign that matters, not that uncertainty is worthless.

7. **A measurement of the uncertainty machinery itself**, which the closed phase did not have:
   the calibrated σ̂ reproduces the error scale to a few per cent but has a lighter tail than the
   data (±2 σ̂ covers 0.90–0.93 against 0.954), the bound Stage 4 used is a two-sided 90 %
   interval's lower edge and therefore a ~95 % one-sided bound by construction (measured
   0.94–0.96), and Spearman(σ̂, |e|) is 0.14–0.28. The last number is the bridge between "the
   signals predict error" and "the signals do not choose molecules".
6. **A measurement about the literature's data**: two independent curations of ChEMBL five years
   apart reproduce 99.71 % of shared measurements bit-identically, and cross-document repeats
   disagree by 0.19 log units against an implied noise of 0.41–0.49. Public bioactivity repeats
   cannot stand in for independent measurement.
