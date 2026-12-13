# Experimental protocols

A self-contained description of everything that was run, at the level of detail a methods
section needs. The authoritative pre-registrations are `docs/protocols/PROTOCOL.md` (frozen evaluation),
`docs/protocols/PROTOCOL_FRONTIER.md` (deviation amplification) and `docs/protocols/PROTOCOL_NDSE.md` (the
stratification comparison, with its section 8 correction). Where this file and those differ,
those govern; nothing here was written after the fact to fit a result.

---

## 1. Data

**Source.** `molML/MoleculeACE` [vantilborg2022, moleculeace_software], revision
`7e6de0bd2968c56589c580f2a397f01c531ede26` (2025-02-15, MIT), archive SHA-256
`3112ecd7dd6278a6b1bcdc5d46552f10c84cf65fd55d10bf8d99bb886e582443`, subpath
`MoleculeACE/Data/benchmark_data`. **30 targets, 48 714 molecules**, 23 `Kᵢ` and 7 `EC₅₀`
endpoints. Every CSV is hashed in `data/manifest.json` and the hash is re-verified at the start
of every run; a mismatch aborts.

**Potency.** `y = 9 − log₁₀(exp_mean [nM])`, which agrees with the official `y [pEC50/pKi]`
column to **3.6 × 10⁻¹⁵** over all molecules. The 2023 correction changed 1 739 cliff labels,
11 372 split assignments and 5 004 concentrations, so pre- and post-correction results are not
comparable; the pre-correction release is kept in `data/pre_correction/` for provenance only and
is never fitted or evaluated.

**Cliff labels.** Taken from the benchmark's published `cliff_mol` column. The upstream rule
labels a molecule a cliff compound when it forms at least one pair with another molecule in the
same dataset such that (a) the pair reaches similarity ≥ 0.9 in **at least one** of three
measures — ECFP4 Tanimoto (Morgan radius 2, **1024 bits, no chirality**), Tanimoto of the same
fingerprint on the generic graph framework (`MakeScaffoldGeneric` applied to the whole molecule,
not to its Murcko scaffold), or length-normalised Levenshtein similarity of the SMILES strings —
and (b) the ratio of their nM concentrations is **strictly greater than ten**. Two implementation
details must be matched for an exact reproduction: `MakeScaffoldGeneric` applies to the molecule,
and NumPy's `+` on boolean arrays is logical OR, so the upstream `sim == 1` means "at least one
measure". Reproduced here at **0.99991 agreement** (5 mismatching molecules in 48 714).

**Known property of the benchmark, disclosed rather than corrected.** Cliff membership is
computed over the complete dataset before any split is drawn, so a training molecule can owe its
label to a test partner [alamri2026]. Measured here: **2.97%** of non-test molecules carry a label
that only a test partner supports, inflating the non-test cliff fraction by **+0.0296**. The
official split is additionally cliff-stratified by construction. Neither is corrected; both are
disclosed and handled where they matter (§5).

**Target dependence.** 103 target pairs share molecules; `CHEMBL233_Ki` and `CHEMBL237_Ki` share
1 979, which is 76% of the smaller set. At a sharing threshold of 0.10 on the share of the smaller
compound set, the 30 targets form **12 connected components** of sizes 7, 6, 4, 3, 2, 2 and six
singletons. All inference respects this (§6).

**External data.** (i) Ten ADMET regression sets of the DeepDelta benchmark
[fralish2023deepdelta] as redistributed with ACANet [shen2026mpcd, cui2026acanet]: Caco2, FUBrain,
FreeSolv, HalfLife, HemoTox, HepClear, MicroClear, RenClear, Sol, VDss; 253–1 321 molecules each,
8 460 in total; **six were degenerate** under the tenfold-gap rule and four are usable. (ii) An
autotaxin (ENPP2) IC₅₀ set from Zenodo 16762332, deduplicated against every benchmark molecule by
standardised fragment-parent connectivity; 43 test molecules, 5 cliff compounds.

---

## 2. Featurisation and partitions

**Features.** Morgan fingerprint, radius 2, **2048 bits, with chirality**
(`rdFingerprintGenerator.GetMorganGenerator`), binary, unless a comparison names another
representation. Note this differs deliberately from the 1024-bit chirality-free fingerprint the
cliff *rule* uses: the model's space and the label's space are not the same space, which is itself
one of the findings.

**Four disjoint partition roles** (`common.split_indices`):

| role | share | used for |
|---|---|---|
| **fit** | 70% of the official training partition | model fitting; cross-fitted out-of-fold residuals; training the difficulty model |
| **validation** | 15% of training | every hyperparameter, every correction knob, every signal orientation |
| **calibration** | 15% of training | conformal quantiles only |
| **test** | the official test partition | reporting only, once |

No activity-cliff label is ever used to form a partition. Development runs never featurise the
test partition at all (`ROLES = ['val','cal']`), which is enforced by a regression test.

**Two protocols.** **official** — the benchmark's own train/test split, primary. **scaffold** —
the whole dataset repartitioned by Murcko scaffold with `GroupShuffleSplit`, secondary. The
scaffold protocol's test set therefore holds official-train molecules and its fitting set holds
official-test molecules: it is internally leakage-free but is **a stress test, not an independent
confirmation**, and the conformal exchangeability assumption is not claimed to hold under it.

**Three fitting seeds**, 42/43/44. A cell is one (family, target, protocol, seed).

---

## 3. Models

**Fingerprint family** (`src/activity_cliff/experiments/experiment.py`), 11 predictors × 2 interval types = 22 rows per cell:
random forest and extra trees (400 trees; `min_samples_leaf ∈ {1,2}`, `max_features ∈ {0.3,0.7}`),
Tanimoto-kernel SVR (`C ∈ {0.3,1,3,10,30}`, `ε = 0.1`, precomputed kernel), 1-nearest reference,
similarity-weighted k-NN (k = 16, weights ∝ Tanimoto⁴), the validation-selected global model, a
global/k-NN blend, three residual corrections (fixed, similarity-adaptive, heterogeneity-gated)
and a mean ensemble. All hyperparameters are selected on **validation only**; the out-of-fold
residual bank is built by 3-fold cross-fitting **within the fitting partition** (`GroupKFold` by
scaffold under the scaffold protocol), so no reference molecule's error is obtained from a model
fitted on it.

**Representation family** (`src/activity_cliff/experiments/baselines.py`), 11 representation/model combinations: random forest on
ECFP r=1/2/3 binary, ECFP r=2 counts, FCFP r=2, atom-pair counts, MACCS, RDKit descriptors; plus
SVR-Tanimoto, a local kernel ridge and a 1-NN rule on the reference representation.

**Graph family** (`src/activity_cliff/experiments/graph_models.py`): GIN, GINE and MPNN, three initialisation seeds. Run to
completion on the **development** partition (30/30 targets). **Withdrawn from the frozen test
evaluation** before any frozen result was inspected (`docs/protocols/PROTOCOL.md` D1): at the observed rate it
needed roughly 36 GPU-hours while starving the CPU families, and the test-partition graph
comparison already exists through [kim2026graphcliff] and [cui2026acanet], verified to use the
identical test molecules and cliff labels. **No graph test read-out exists and none may be
implied.**

**Difficulty family** (`src/activity_cliff/experiments/difficulty_analysis.py`), 6 interval scales per cell, plus a per-molecule
table of 21 difficulty signals. Base model: Tanimoto-kernel SVR.

---

## 4. Difficulty signals and the stratification comparison

**The signals.** For a query molecule, its `k` nearest **fitting** molecules `N_k` are found by
Tanimoto similarity on the reference fingerprint, with weights `w_j ∝ max(T_j, 1e-8)⁴` normalised
to sum to one. For `k ∈ {5, 16, 50}`: the weighted mean of the neighbours' labels; the weighted
standard deviation `h(x) = sqrt(Σ_j w_j (y_j − μ(x))²)`; the label range; the weighted mean
absolute out-of-fold residual; the share of neighbour pairs more than one log unit apart. Plus
nearest-neighbour similarity, mean similarity, random-forest ensemble variance, and a learned
error model trained on **validation** residuals.

**Every one of these consumes the query's structure and the fitting labels only.** None reads the
query's own activity, so each is computable before the molecule is assayed. One oracle quantity,
`|y − μ(x)|`, does read it, and is reported only as an upper reference, always flagged.

> **Attribution.** The neighbourhood-dispersion signal `h(x)` is the similarity-weighted form of
> the activity-free dispersion `D(i) = std{y_j : j ∈ N_k(i)}` published by
> [harish2026roughness] on these same 30 targets in July 2026. It is used here, cited, and
> **not claimed**. The comparison in §4.2 is what this work contributes.

**4.1 Orientation.** Fixed by meaning, not fitted: a similarity signal says a molecule is hard
when similarity is **low**, every other signal when the quantity is **high**. (The per-cell
validation-fitted orientations agree with this almost everywhere.)

**4.2 The matched-size contrast.** For a sizing rule giving a fraction `f`, the hard subset is the
`⌈f·n⌉` highest-scoring test molecules, ties broken by stable sort order. The statistic is

&nbsp;&nbsp;&nbsp;&nbsp;`R(signal, f) = RMSE(hard subset) / RMSE(its complement)`,

and the reported quantity is the paired per-target difference `R(signal, f) − R(cliff label)`,
where the cliff ratio uses the published subset and its exact complement. **Identical predictions
are scored for every signal**, so the comparison isolates the stratification.

**4.3 The seven sizing rules**, with their dependence on the evaluated labels made explicit:

| rule | `f` | depends on test labels |
|---|---|---|
| `cliff_observed` | the test set's own cliff fraction | **directly** |
| `nontest_published` | mean of the published `cliff_mol` column over non-test molecules | **indirectly** — the published label of a non-test molecule can be switched on by a test partner |
| `nontest_restricted` | the same, with the three-channel pair rule re-evaluated **inside the non-test subset alone** | **no** |
| `fixed_0.20`, `fixed_0.25`, `fixed_0.3333`, `fixed_0.50` | fixed a priori | **no** |

`nontest_restricted` is the deployable rule and the one quoted. `cliff_observed` is a
fair-comparison device, not a workflow. `nontest_published` is retained only for comparability
with earlier tables and is flagged `indirect` everywhere
(`docs/reports/RESEARCH_HISTORY.md` H24, `docs/protocols/PROTOCOL_NDSE.md` §8).

**4.4 Pre-registered claims** (`docs/protocols/PROTOCOL_NDSE.md` §3) and their outcomes on the frozen test
partition: **N1** (macro RMSE increases monotonically across `h` quartiles on both protocols) —
**holds**; **N2** (the method ranking differs from the cliff-RMSE ranking) — **holds**, Spearman
0.864 official and 0.709 scaffold; **N3** (prospective by construction) — holds by construction;
**N4** (the ratio is not predicted by the cliff fraction) — **fails**, r = −0.470, p = 0.0087.

---

## 5. Conformal intervals and selective prediction

Split-conformal intervals at nominal 0.90. The quantile is taken from the **calibration**
partition and the scale function is fitted on **validation**, so the two roles are disjoint in
production. Six scales: constant width, similarity only, local dispersion only, local residual
only, similarity + local residual, and a learned error model. Reported: marginal coverage,
coverage conditional on each cliff subset, mean width, and the Winkler interval score.

A known defect of the *development* read-out is disclosed rather than hidden: there the learned
scale is trained on validation while the quantile is **also** taken from validation, so it fits
its own calibration data and marginal coverage collapses to 0.687. Production mode is unaffected;
the development row carries the caveat (`docs/reports/LEAKAGE_AUDIT.md` §E).

Selective prediction discards the highest-scoring fraction by a signal and reports the
risk–coverage curve plus the change in the cliff share of the discarded set, with the orientation
fixed on validation and fractional retention for values tied at the cut.

---

## 6. Statistical rules

1. Per-target values are **averaged over seeds** before any across-target statistic.
2. Across-target intervals come from a **cluster bootstrap** over the 12 shared-molecule
   clusters: 20 000 draws, seed 42, whole clusters resampled, each draw's statistic
   **size-weighted** so the interval brackets the **mean over targets**, matching the point
   estimate. Equal-cluster intervals are computed alongside and kept in the CSVs but not quoted.
   Naive target-level intervals are also reported; a comparison is called significant only when
   both agree.
3. Two-sided p-values are read from the same bootstrap distribution as
   `2·min(P(draw ≤ 0), P(draw ≥ 0))`.
4. Multiplicity across the family of sixteen label-free signals is corrected by **Holm** and, in
   parallel, by **Benjamini–Hochberg**; results are quoted at the Holm level.
5. No endpoint was added after the test evaluation. The analyses added during the final audit
   (sizing sensitivity, signal comparison, predictor robustness) are labelled **post-hoc
   robustness checks** in every table they produce, not pre-registered endpoints.

---

## 7. The frozen evaluation as executed

`run_frozen.py <family> <shard> <shards>` writes
`results_frozen_20261213/<family>/<target>/<protocol>/<seed>/`. Each cell is `flock`-protected,
built in a staging directory, **validated on write** (row counts, partition labels, no missing
error, no duplicated method/interval, unique structures) and renamed into place atomically, so a
partial cell can never be read. A cell that already exists is re-validated and skipped, which
makes the run restartable. The frozen run reuses the **validation-selected hyperparameters**
through `experiment.run_target(..., validation_audit=...)`, which refuses to proceed unless the
development audit's target, seed, protocol, data hash, partition sizes **and library versions**
match.

**Completed: 540 of 540 reportable cells** — 3 families × 30 targets × 2 protocols × 3 seeds — no
recorded failures. Independently audited rather than counted: 540/540 data hashes matching the
files on disk, one software environment across all cells, 0 reused pilot artefacts, 0
cross-family partition-size disagreements, and every molecule correspondence verified by chemical
identity in 180/180 cells (`REPRODUCIBILITY.md` §4).

**One deviation and one defect, both recorded.** The graph family was withdrawn (§3). Eight
fingerprint cells had been reused from a pilot run under scikit-learn 1.10.0 while the rest used
the pinned 1.9.0; they were recomputed and quarantined, the measured effect of the version change
being at most 0.0197 on the ratio in a single cell with a mean signed shift of −0.0002, against a
seed-to-seed spread of 0.085 (`docs/reports/RESEARCH_HISTORY.md` H21). The reuse check now compares library
versions and is covered by 18 regression tests.
