# Verified results package for the manuscript

Assembled 2026-12-15, after the review pass recorded in `docs/EXTENSION_STATUS.md`. **Every number
below was read back from the table named beside it on the day this file was written**; nothing is
quoted from memory or from an earlier draft. The manuscript should take its numbers from here, and
anything not listed here is not ready to be published.

Three columns decide how a number may be used:

* **role** — `primary` means a pre-registered endpoint with a declared direction and a declared
  Holm family; `secondary` means pre-registered but not the endpoint the stage turns on;
  `exploratory` means reported in full and carrying no family-wise claim; `service` means a
  measurement about the data rather than a hypothesis test.
* **label use** — whether constructing the quantity touched a test label (`none` / `indirect` /
  `direct`). A `direct` number is a legitimate experimental condition, not a leak, but it must
  never be presented as something a practitioner could have computed in advance.
* **source** — the file under `results/extension/` the number comes from.

---

## 1. Stage 1 — independent potency validation

Panel: MTAC, commit `d7e6ddcbe71ce5ef01b3c00a50056eff91454636`, 33 targets staged, 19 in the
primary stratum. 192 frozen cells. **The deposit carries no licence and none of its files may be
redistributed.**

| # | quantity | value | role | label use | source |
|---|---|---|---|---|---|
| 1.1 | **E1, official**: label-free axis minus cliff subset, prospective sizing | **+0.1693 [+0.0370, +0.2889]**, p = 0.0201, **p_Holm = 0.0402** over a family of **five**, 14 of 19 targets | primary | none | `mtac_sizing_sensitivity.csv`, `mtac_stage1_families.csv` |
| 1.2 | **E1, scaffold** | **+0.2316 [+0.1296, +0.4724]**, p < 0.0001, p_Holm < 0.0001 over a family of **four** — E3 solves the closed form on the official partitions only, so only four of the five declared endpoints exist on scaffold and the correction there is weaker | primary | none | same |
| 1.3 | E1b, strictly matched size, official | +0.1744 [+0.0332, +0.3177], p = 0.0231, 13 of 19 | secondary | **direct** | `mtac_sizing_sensitivity.csv` |
| 1.4 | E1b, strictly matched size, scaffold | +0.2256 [+0.1367, +0.4387], p < 0.0001, 16 of 19 | secondary | **direct** | same |
| 1.5 | robustness subset (7 disjoint targets), official | prospective +0.1892 [+0.0059, +0.3815], p = 0.042; strictly matched +0.2128 [−0.0124, +0.4430], p = 0.067 — **the two conditions disagree on resolution** | secondary | none / direct | same |
| 1.6 | robustness subset, scaffold | +0.3928 [+0.1414, +0.6594] and +0.4064 [+0.2359, +0.6002] | secondary | none / direct | same |
| 1.7 | secondary stratum (6 shared targets, **a reproduction**) | +0.3897 and +0.2952 prospective | secondary | none | same |
| 1.8 | MoleculeACE comparison for 1.1–1.2 | +0.2617 [+0.1305, +0.3695] official, +0.1603 [+0.1003, +0.2125] scaffold | — | none | `../paper_package/tables/` |
| 1.9 | **E2** ratio band across 11 predictors, official | 1.2539–1.3861, i.e. **10.5 %** of its value, against **30.5 %** spanned by cliff RMSE | secondary | none | `mtac_ratio_band.csv` |
| 1.10 | E2, scaffold | 5.2 % against 25.1 % | secondary | none | same |
| 1.11 | E2 paired, SVR − 16-NN mean | −0.0723 [−0.2127, −0.0144], p = 0.0114, p_Holm = 0.0342 (official); −0.0063 [−0.0964, +0.0321], **unresolved** (scaffold) | secondary | none | `mtac_ratio_paired.csv` |
| 1.12 | **E3, primary stratum**: predicted vs observed ratio | 1.26684 vs 1.25828, signed residual **+0.00857**, mean absolute residual **0.2131** | secondary | **direct** (σ solved per target from that target's observed test cliff fraction and test MSE) | `mtac_theory_by_stratum.csv` |
| 1.13 | **E3 correlation, like for like** | Pearson **+0.114** (p = 0.64) against MoleculeACE's **+0.761**; Spearman +0.274 against +0.396. **p_Holm = 0.641: does not resolve** | secondary | direct | same, `mtac_stage1_families.csv` |
| 1.14 | E3 across strata — **the pooled agreement is a cancellation** | shared +0.1149, disjoint −0.1114, pooled −0.0031 | secondary | direct | `mtac_theory_by_stratum.csv` |
| 1.15 | implied noise | median **0.511** log units, against **0.514** measured from ChEMBL replicate pairs | service | direct | same |
| 1.16 | **E4** signal-ranking transfer | Spearman **0.721** (p = 0.0011, p_Holm = 0.0044) official, **0.706** (p = 0.0015, p_Holm = 0.0031) scaffold | secondary | none | `mtac_stage1_summary.json` |
| 1.17 | E4 count of signals beating the cliff label | **0 of 16** on official, **7 of 16** on scaffold — the MoleculeACE "ten of sixteen" does **not** reproduce | secondary | none | `mtac_signal_comparison.csv` |
| 1.18 | best label-free axis | ensemble variance, ratio **1.5399**, ahead of dispersion at k = 50 (1.4519) and the primary k = 16 axis (1.4276). The label-using oracle `abs_deviation_from_local_mean` reaches 2.5982 and is not a candidate | exploratory | none | same |
| 1.19 | **E5** quartile monotonicity | Q4/Q1 = **1.974** official, **1.750** scaffold; Q4 − Q1 = +0.3967 and +0.3929, both p_Holm < 0.0001 | secondary | none | `mtac_quartile_summary.csv` |

**Service measurements on the panel** (all `role = service`):

| # | quantity | value | source |
|---|---|---|---|
| 1.20 | deposited cliff labels reproduced from structures | agreement **1.0000** on all 33 targets, 0 mismatches in 43 800 | `mtac_cliff_rule_reproduction.csv` |
| 1.21 | cliff-label leak | **2.80 %** of non-test molecules (6 244 instances over 192 cells), against 2.97 % on MoleculeACE | `mtac_cliff_label_leakage_summary.json` |
| 1.22 | the six shared targets | **99.71 %** of 12 252 shared measurements bit-identical — a re-export, not a validation | `mtac_shared_molecule_pairs.csv` |
| 1.23 | structural overlap with MoleculeACE | 0 % to **94.6 %** by target; the panel is independent by target, not by chemistry | `mtac_overlap_molecules.csv` |
| 1.24 | target dependence | 19 primary targets collapse into **10** shared-molecule clusters, one of 16 kinases | `mtac_target_clusters.csv` |
| 1.25 | cells that could not be computed | 6, on `CHEMBL331_Ki` (74 compounds) and `CHEMBL1827_Ki` (94); both targets already excluded on size | `docs/EXTENSION_RESULTS.md` §Stage 1 |

---

## 2. Stage 2 — the direct test of the selection mechanism

| # | quantity | value | role | source |
|---|---|---|---|---|
| 2.1 | sample | 28 targets, 4 340 molecules with repeats from distinct documents and assays | service | `replicate_selection_summary.json` |
| 2.2 | ratio A (membership and error from the same measurement) | 1.1726 | primary | same |
| 2.3 | ratio B (error from an independent repeat) | 1.1540 | primary | same |
| 2.4 | **M1 attenuation** | **+0.0186 [−0.0033, +0.0380]** — 10.8 % of the excess, **interval includes zero** | primary | same |
| 2.5 | M2, symmetric arm | +0.0118 [−0.0006, +0.0234] | secondary | same |
| 2.6 | control, pure selection, no ties | returns ratio_B to 1.01–1.03 and recovers **95–96 %** of the excess | primary | `semisynthetic_selection_summary.csv` |
| 2.7 | control, tie share matched (mean 0.618 on the 30 control targets; the 28 test targets' own median is 0.667) | recovers **35–39 %** | primary | same |
| 2.8 | why the design cannot settle it | membership agreement 0.972 in the data against 0.933 in the control; repeat sd **0.190** against an implied σ of 0.41–0.49 | service | `replicate_selection_per_target.csv` |

**The only admissible conclusion: a null of the design, not of the mechanism.** Settling it
requires the same compounds assayed twice in one laboratory.

---

## 3. Stage 3 — modern molecular models

12 targets in 8 clusters, the fallback subset declared before any graph cell was read. 79
GINE/MPNN cells (72 in subset, 7 supplementary) and 72 GraphCliff cells.

| # | quantity | value | role | source |
|---|---|---|---|---|
| 3.1 | **G1 ratio band, official** | GraphCliff **1.2381–1.2851 (0.047)**; GINE/MPNN 1.2490–1.3013 (0.052); fingerprints 1.2780–1.3941 (**0.116**) | primary | `graph_ratio_band.csv` |
| 3.2 | G1, scaffold | GraphCliff 1.2055–1.2312 (**0.026**); all graph families together 0.063 official | primary | same |
| 3.3 | **G2** label-free axis minus cliff subset with a graph model scored, at **prospective leakage-free sizing** (`frac_restricted`, the same rule as E1 — the strictly matched `cliff_observed` count was never computed for the graph families) | positive in **24 of 24** read-outs, 23 resolving; GraphCliff **+0.294 to +0.357** official, 8 of 8 resolving — the largest of any family | primary | `graph_ndse_summary.csv` |
| 3.4 | **G3** cliff RMSE at equal fitting data vs tuned Tanimoto SVR | higher in **24 of 24**, 18 significantly; GraphCliff alone 8 of 8, 6 significantly | primary | `graph_paired_cliff_rmse.csv` |
| 3.5 | G3 vs a plain 16-neighbour mean | graph lower in 16 of 24, 3 significantly | secondary | same |
| 3.6 | official ensembles, cliff RMSE | reference kernel model (`Global-selected` Tanimoto SVR) **0.8008**, GINE 0.8228, GraphCliff 0.8264, 16-NN mean 0.8787 | secondary | `graph_ratio_band.csv` |

**What this is not.** It is not a refutation of GraphCliff's published numbers, which come from
90 % training data and a validation split stratified on `cliff_mol`. The contribution is removing
those two confounds. **And the arm is not test-independent**: the target standardisation was
introduced after seeing the smoke cell's test RMSE (limitation 10).

---

## 4. Stage 4 — uncertainty-aware screening under an assay budget

180 cells on MoleculeACE (30 targets, 12 clusters) and 114 on the panel (19 targets staged, 10
clusters). The pre-registered degeneracy exclusion removes 2 panel targets, and **the surviving
count differs by block**: pKi ≥ 8 aggregates **17** targets on both protocols; the train quantile
aggregates **17** on official and **18** on scaffold. Quote the count with the block.

**The primary cell, declared before any result:** official protocol, **pKi ≥ 8** actives,
**ensemble variance**, Precision@K at 5 % of the pool, strategy 3 (ŷ − κσ̂) minus strategy 2 (ŷ),
Holm over the family of four strategies.

| # | quantity | value | role | source |
|---|---|---|---|---|
| 4.1 | **S1, MoleculeACE** | **−0.0041 [−0.0119, +0.0014]**, p = 0.141, p_Holm = 0.424, 3 of 30 targets — **does not resolve** | primary | `screening_endpoints_moleculeace.csv` |
| 4.2 | **S1, independent panel** | **−0.0062 [−0.0165, +0.0023]**, p = 0.118, p_Holm = 0.229, 3 of 17 — **does not resolve** | primary | `screening_endpoints_mtac.csv` |
| 4.3 | S2, conformal lower bound | significantly worse in **all eight** panel × protocol × definition blocks: −0.0181, −0.0345, −0.1047, −0.0653 (pKi ≥ 8) and −0.0877, −0.0725, −0.1386, −0.0878 (train q90) | secondary | both files |
| 4.4 | S2, reliability filter | significantly worse in 5 of 8 blocks | secondary | both |
| 4.5 | S2, optimistic rule | **with the primary signal** non-negative on the panel in all four protocol × definition blocks (+0.0102, +0.0075, +0.0111, +0.0035), none of them resolving. Averaged over all five signals its mean is negative in two of four panel×definition blocks, so it is **not uniformly safe** and no claim about it may omit the signal | secondary | both |
| 4.6 | **exploratory grid, pKi ≥ 8** | **2 of 80 significantly better, 34 of 80 worse** | exploratory | both |
| 4.7 | exploratory grid, train q90 | 1 of 80 better, 38 of 80 worse | exploratory | both |
| 4.8 | **the two positives** | optimistic × neighbourhood \|residual\| on the panel: **+0.00944 [+0.0016, +0.0200]**, p_Holm = 0.036, 5 of **17** (official) and **+0.00997 [+0.0022, +0.0267]**, p_Holm = 0.004, 8 of **17** (scaffold). The one positive under the secondary definition is uncertainty-penalised × 1−NN similarity, scaffold, +0.0112, 5 of **18** | exploratory | `screening_endpoints_mtac.csv` |
| 4.9 | the optimistic rule's losses | significantly **worse** in 3 exploratory cells on Precision@K against 2 better, all the losses with signals other than the neighbourhood residual. **"Uniformly safe" is not an available claim** | exploratory | both |
| 4.10 | S4, lower bound, MoleculeACE official, train q90 | Recall@K −0.0476 [−0.0643, −0.0315] (30 of 30 worse); EF −0.822 [−1.063, −0.558] (30 of 30); Top-K regret +0.0989 [+0.0700, +0.1253] (26 of 30) | secondary | `screening_endpoints_moleculeace.csv` |
| 4.11 | S4, lower bound, panel | Recall −0.1297, EF −1.351, regret +0.2511 | secondary | `screening_endpoints_mtac.csv` |
| 4.12 | S4, optimistic rule on Top-K regret, panel | **−0.0206**, p_Holm = 0.037 — significantly better | exploratory | same |
| 4.13 | **S3 harm, novel-scaffold share, official only** | falls in **15 of 15** pessimistic strategy × signal combinations on MoleculeACE, **14 Holm-significant**; lower bound −0.0519 on a **0.2838** base. Panel: 11 of 15, 4 significant, base 0.3212 | secondary | both |
| 4.14 | **the metric is degenerate on the scaffold protocol** | baseline exactly 1.0000, every difference exactly 0.0000, all 20 cells per panel | — | both |
| 4.15 | S3, scaffold coverage within the selection | 13 of 15 negative, only 2 Holm-significant — **fails to resolve**, not "unchanged" | secondary | both |
| 4.16 | S3, cliff share, lower bound, MoleculeACE official | dispersion **−0.0467**, \|residual\| **−0.0381**, 1 − NN similarity **+0.0424**, all Holm-significant — the sign depends on the signal | exploratory | `screening_endpoints_moleculeace.csv` |
| 4.17 | 4.16 on the panel | dispersion repeats and strengthens (−0.0793, significant); the similarity inversion does **not** reproduce for the lower bound (−0.0066, p_Holm 0.57) but does for the reliability filter (+0.0098, p_Holm 0.0069) | exploratory | `screening_endpoints_mtac.csv` |
| 4.18 | **σ̂ is an error scale, not a standard deviation** | scale ratio 1.006–1.057; ±1 σ̂ share 0.648–0.685 against 0.683; **±2 σ̂ share 0.902–0.927 against 0.954** | service | `screening_sigma_calibration_*.csv` |
| 4.19 | **the bound Stage 4 used is a two-sided interval's lower edge** | one-sided coverage 0.940–0.961, which is what a two-sided 90 % half-width implies under symmetry — **not** a calibration defect. Do not call it over-coverage | service | same |
| 4.20 | **Spearman(σ̂, \|e\|)** | **0.137 – 0.282** | service | same |
| 4.21 | risk–coverage | ensemble variance best: AURC 0.4109, Spearman 0.290 | secondary | `screening_risk_coverage_moleculeace.csv` |
| 4.22 | degeneracy exclusion | fired on 2 of 19 panel targets under each definition; 0 of 30 on MoleculeACE | service | `screening_degenerate_pools_*.csv` |

**Post-hoc sensitivity, declared in `docs/protocols/EXTENSION_PROTOCOL.md` §5.8.** Not pre-registered; prompted
by review after Stage 4 was read out. The calibration-partition scores are not on disk, so they
were recomputed from the same data, the same partitions and the **stored** `svr_C`; every cell
had to reproduce its frozen test predictions, σ̂ and `conformal_q` first, and **180 of 180 and
114 of 114 did**. Role for all of these: `post-hoc`.

| # | quantity | value | source |
|---|---|---|---|
| 4.23 | the conformal quantile, signed vs absolute | mean q̂ falls 1.82–1.92 → 1.31–1.44 (MoleculeACE) and 2.06–2.30 → 1.52–1.53 (panel) — the one-sided bound is strictly looser, as the algebra requires | `signed_conformal_endpoints_*.csv` |
| 4.24 | **Precision@K: the loss shrinks by about a third and stays** | MoleculeACE official −0.0212 → **−0.0132** (38 % recovered, 5 → 4 of 5 significant); scaffold −0.0475 → **−0.0288** (39 %, 5 → 4); panel official −0.0744 → **−0.0457** (39 %, **5 → 5**); panel scaffold −0.0678 → **−0.0504** (26 %, 4 → 3). **No cell turns positive** | same |
| 4.25 | **novel-scaffold share: nothing is recovered** | MoleculeACE official −0.0337 → **−0.0344** (5 of 5 significant both ways — the correct bound loses slightly *more* for three signals of five); panel official −0.0396 → −0.0333 (1 → 2 significant) | same |
| 4.26 | **empirical one-sided coverage of the signed bound** | **0.895–0.909** against a nominal 0.900, both panels, both protocols, all five signals — against 0.940–0.961 for the two-sided edge. The correct construction is correctly covered **and** still loses hit rate | `screening_sigma_calibration_*.csv`, column `signed_bound_coverage` |
| 4.27 | what this licenses | **Y2 survives**: a conformal lower bound is a poor screening score because of the reordering, not because the bound was too wide. The novelty cost is not a side effect of excess conservatism at all | `docs/EXTENSION_RESULTS.md` §post-hoc |

---

## 4R. Reviewer-motivated extension (role: `reviewer`, **not pre-registered**)

Pre-registered in `docs/protocols/REVIEWER_EXTENSION_PROTOCOL.md` before any of these numbers existed. 294 cells
recomputed from the same data, same partitions and **stored** hyperparameters; **180/180 and
114/114 reproduced their frozen SVR predictions, RF predictions and σ̂ to 1e-8**. Arm A = SVR
point predictions with RF-variance uncertainty (the Stage 4 pairing); arm B = **native**, both
from the same random forest.

| # | quantity | value | source |
|---|---|---|---|
| R1 | baselines are comparable between arms | potency-only 0.8876 (SVR) vs 0.8895 (RF) MoleculeACE official; 0.7279 vs 0.7210 panel | `native_screening_absolute_*.csv` |
| R2 | **primary cell, native arm**: ŷ − κσ̂ vs ŷ | **+0.0001** MoleculeACE, **−0.0016** panel, neither resolving → **the Stage 4 conclusion survives the native pairing** by the rule fixed in advance | `native_screening_endpoints_*.csv` |
| R3 | penalty over all 8 blocks | arm A 0 better / 2 worse, mean −0.0078; arm B 0 / 2, mean −0.0084 | same |
| R4 | **conformal bounds are *more* harmful when native** | two-sided mean −0.0759 (A) → **−0.0893** (B); one-sided −0.0517 → **−0.0621**; 6–7 of 8 significant in both | same |
| R5 | **the optimistic rule is pairing-dependent** | 2 significant wins and 0 losses in arm A; **0 wins and 1 loss** in arm B | same |
| R6 | reliability filter | 6 of 8 worse in arm A, 3 of 8 in arm B | same |
| R7 | **P(Y ≥ t) probability quality** | Brier 0.079–0.108 against a training-rate constant of 0.088–0.187 → **skill 0.26–0.44**; reliability 0.008–0.016 against resolution 0.033–0.089; **ECE 0.041–0.066**; curve close to the diagonal, slightly under-confident | `native_probability_quality_*.csv`, `native_probability_curve_*.csv` |
| R8 | the two estimators agree, in the typical cell | Spearman(gaussian, empirical) median **0.992** (MoleculeACE) and **0.976** (panel); mean 0.981 and 0.950. They fall below 0.80 in **0.8 %** and **3.7 %** of cells, worst 0.43. Both give the same conclusion, so the distributional assumption changes no finding — but do not write that it "does not matter" | `native_probability_quality_*.csv` |
| R9 | **probability ranking vs potency-only** | native arm **0 significant wins, 0 significant losses** over 8 blocks, positive in 6, mean +0.0057 (gaussian) and +0.0033 (empirical); arm A 1 win, 0 losses. **The only strategies never significantly worse in either arm** | `native_screening_endpoints_*.csv` |
| R10 | and not free | MoleculeACE official, native arm: unseen-scaffold share −0.029 (gaussian) / −0.027 (empirical), Top-K regret +0.082 / +0.099, recall +0.002 | same |
| R11 | what it does to the manuscript's §IV argument | the **comparative** half is confirmed (probability beats both conformal bounds by 6–13 points of hit rate in every block); the **absolute** half is not (indistinguishable from ranking by ŷ) | `docs/EXTENSION_RESULTS.md` §reviewer |
| R12 | **absolute values for every strategy** | random has the **highest** unseen-scaffold share of any strategy (0.3946 vs 0.2846 for potency-only): every informed rule trades novelty for yield | `native_screening_absolute_*.csv` |
| R13 | **individual models, 12 common targets** | SVR 0.7961 cliff RMSE, GINE 0.8228, GraphCliff 0.8264, RF 0.8327, MPNN 0.8437, 16-NN mean 0.8787, 1-NN 1.0424 | `model_comparison_12_targets.csv` |
| R14 | **a labelling correction** | the reference row `Global-selected` (0.8008) is a **selection rule** over SVR / RF / ET, not the Tanimoto SVR (0.7961). A table printing 0.8008 as "Tanimoto SVR" is mislabelled; G3 is unaffected and slightly strengthened | same |
| R15 | **estimand check** | 36 of 36 endpoints: bootstrap median within **1.8 % of the interval width** of the point estimate; largest draw-mean departure +0.020. Same estimand, skewed draws. **No interval recomputed** | `estimand_check.csv` |

---

## 5. Figures

All thirteen are vector PDF plus 600 dpi PNG, single- or double-column IEEE widths, generated by
`scripts/extension_figures.py` from the tables above. No decorative image. Figures marked **post
hoc** or **reviewer** must be captioned as such.

| file | what it shows | numbers it carries |
|---|---|---|
| `fig_cliff_pair` | a real cliff pair, CHEMBL4792, with the differing substructure highlighted | ΔpKi 2.82 (667-fold); ECFP4 Tanimoto 0.61, generic framework 0.97 — the pair qualifies through a channel the model does not use |
| `fig_dataset_overview` | both panels: activity distributions, sizes, cliff prevalence, chemical space | 1.20–1.24 |
| `fig_methodology` | partitions, sizing rules and what each endpoint compares | — |
| `fig_selection_effect` | the closed form per target (primary stratum filled), the replicate test, the control | 1.12–1.14, 2.2–2.7 |
| `fig_signal_comparison` | label-free signals with intervals, both panels | 1.17, 1.18 |
| `fig_independent` | E1 under every sizing rule with its label-use tag, and the quartile curve | 1.1–1.7, 1.19 |
| `fig_screening` | discovery and hit rate against budget, and the novel-scaffold cost | 4.1–4.5, 4.13 |
| `fig_graph` | the three model families' ratio bands, GraphCliff marked | 3.1–3.4 |
| `fig_conformal_sensitivity` | **post hoc**: two-sided interval edge against a true one-sided 90 % bound, both metrics, both panels | 4.23–4.25 |
| `fig_potency` | **reviewer**: potency distributions of both panels with the pKᵢ ≥ 8 line; 30 % of MoleculeACE records against 19 % of the panel's | Table I counts |
| `fig_budget` | **reviewer**: cumulative actives found and hit rate against assay budget, single column, per-target curves interpolated onto a common fraction | 4.1–4.5 |
| `fig_native_arms` | **reviewer**: every strategy in both arms on hit rate and unseen-scaffold share | R2–R10 |
| `fig_probability_calibration` | **reviewer**: reliability curve for both P(Y ≥ t) estimators, both panels | R7 |

---

## 6. What the package does **not** contain

* **ACANet retrained on these partitions.** Closed by the user's decision on 2026-12-15; it enters
  only through its released per-target results under its own protocol.
* **Any MTAC data file.** `data/mtac_raw/` and `data/mtac_panel/` carry no licence and must stay
  out of any public repository. The fetch script and the commit hash may be published; the
  vendored GraphCliff source may be released, because it is MIT and its `LICENSE` travels with it.
* **The manuscript.** Deferred by instruction. `docs/EXTENSION_CONTRIBUTIONS.md` §6 carries the
  recommended concept and §6's final list the fifteen claims that must not be made.

---

## 7. How to re-derive everything here

```
.venv/bin/python -m pytest tests/ tests/ -q          # 63 tests
.venv/bin/python -I activity_cliff/extension/stage1_readout.py  ...   # Stage 1 tables
.venv/bin/python -I activity_cliff/extension/screening_readout.py ... # Stage 4 tables
.venv/bin/python -I activity_cliff/extension/uncertainty_calibration.py ...
.venv/bin/python -I activity_cliff/extension/stage3_readout.py  ...   # Stage 3 tables
.venv/bin/python -I activity_cliff/extension/extension_figures.py ... # all eight figures
.venv/bin/python -I activity_cliff/extension/build_manifest.py  ...   # the manifest
```

The exact invocations, with every argument, are in each script's module docstring and in
`EXPERIMENT_MANIFEST.csv`. No step in this list refits a model or touches a GPU: every read-out
consumes frozen cells that are already on disk.
