# Final independent audit

Written 2026-12-13 as an independent check: none of the results below were produced by the
audit, and no earlier conclusion was accepted as given. The remit was a last methodological and
technical check of the completed study. No new model was built, no completed experiment was
re-run, and no result was adjusted to an expected outcome.

Everything stated here is traceable to a CSV or JSON under `audit/final_independent/` or
`report/`, and to a script in the repository root. New code written for this audit:
`src/activity_cliff/audit/audit_join_integrity.py`, `src/activity_cliff/audit/audit_cliff_label_leakage.py`, `src/activity_cliff/audit/audit_ndse_signals.py`,
`src/activity_cliff/audit/audit_ndse_predictors.py`, `src/activity_cliff/audit/audit_artifact_uniformity.py`, `src/activity_cliff/analysis/external_ndse_readout.py`,
`tests/test_frozen_provenance.py`,
`src/activity_cliff/audit/audit_ndse_monotonicity.py` and
`src/activity_cliff/audit/audit_h21_recheck.py` (the last two were written on the compute
host and are published here with their paths made into arguments).

---

## 1. One-paragraph verdict

The evaluation infrastructure is sound and is now verified rather than asserted: 540 of 540
frozen cells, one software environment, no reused artefact, and every molecule correspondence
confirmed by chemical identity. Four defects were found, three of them real. The most
consequential is not a computational error but a **claim of novelty that the literature does
not support**: the label-free neighbourhood-dispersion statistic at the centre of the project's
constructive half was published five months earlier on this same benchmark, and the project's
own matched-size comparison shows a textbook uncertainty estimator doing the job at least as
well. The project's central results — the invariance of the cliff/non-cliff ratio, the
selection-conditioning theory, the affine-recombination bound, and the matched-size
demonstration that the benchmark's cliff subset is a worse stratification of error than any of
sixteen label-free alternatives — all survive the audit intact, two of them strengthened.
**The research is ready for write-up as a benchmark-critique paper. It is not ready, and must
not be written, as a paper proposing a new difficulty metric.**

---

## 2. Hypotheses checked, and what came of each

| # | what was checked | outcome |
|---|---|---|
| A | indirect test-label leakage into the "prospective" NDSE sizing | **confirmed, real, repaired**; conclusion survives |
| B | molecule correspondence in cross-table joins | **no defect**; positional join was correct and is now proven by identity |
| C | environment and provenance checks when reusing stored cells | **defect confirmed in code, fixed, regression-tested**; artefacts themselves are clean |
| D | NDSE against the alternative prospective difficulty signals | **NDSE is not the best**; the project's claim must be reframed |
| E | independent verification of scientific novelty | **one much closer prior work found**; one earlier accusation withdrawn |
| F | reproducibility of every reported table from saved code | **one gap found and repaired** |
| G | mathematical derivations and their assumptions | **both derivations verified correct**; assumptions must be stated |
| H | statistical sufficiency, multiplicity, target dependence | **adequate**, with the qualifications in section 6 |
| I | exploratory / development / frozen / external boundaries | **sound**, with the soft exposure already disclosed |

---

## 3. Errors found and what was done about them

### 3.1 A — "no test label enters at any point, sizing included" was false (H24)

**The check.** `docs/protocols/PROTOCOL_NDSE.md` section 7.1, `PROVENANCE.md` and `FINDINGS.md` section 10.2
all asserted that the prospective NDSE arm uses no test label whatsoever, because it sizes each
target's hard subset from the cliff fraction among that target's non-test molecules. Read
directly in `ndse_analysis.non_test_cliff_fraction`, that function takes the mean of the
benchmark's published `cliff_mol` column over non-test rows. The upstream rule labels a molecule
a cliff compound when **any** molecule in the whole file forms a qualifying pair with it, and the
partner may lie in the test partition. The asserted property therefore cannot hold.

**The measurement** (`src/activity_cliff/audit/audit_cliff_label_leakage.py`, which rebuilds the three-channel upstream
rule — ECFP4 1024-bit no-chirality Tanimoto, generic-framework Tanimoto, length-normalised
Levenshtein, each at 0.9, with a strictly greater than tenfold concentration ratio — verifies it
reproduces the published labels at **0.99991** agreement, 5 mismatching molecules in 48 714, and
only then re-evaluates it with the test partition removed from both sides of every pair):

| quantity | value |
|---|---|
| non-test cliff fraction, published labels | 0.3585 |
| non-test cliff fraction, labels restricted to the non-test subset | **0.3288** |
| mean bias of the published fraction | **+0.0296** (8.3% of the cliff subset) |
| share of non-test molecules whose label only a test partner supports | **2.97%**, worst cell 7.69% |
| molecule-cell instances over the 180 frozen cells | 7 137 |

Corroboration from outside the project: Alamri et al. (*Int. J. Mol. Sci.* 2026, 27, 10230)
recompute MoleculeACE cliff labels inside the training partition for their own model selection
and withdraw **9.7%** of training cliff labels, against our 8.3%.

**The repair and its result.** The arm was recomputed with restricted labels, and independently
at four fractions fixed a priori that depend on no label at all. Frozen test partition, 180/180
cells, seeds averaged within a target, cluster bootstrap over the 12 shared-molecule clusters,
20 000 draws, size-weighted to the mean-over-targets estimand
(`results/frozen_test/ndse_sizing_sensitivity.csv`):

| sizing of the hard subset | depends on test labels | official | scaffold |
|---|---|---|---|
| observed cliff fraction (matched arm) | directly | +0.2582 [+0.1207, +0.3669] | +0.1524 [+0.0919, +0.2073] |
| published non-test fraction (old "prospective") | indirectly | +0.2570 [+0.1232, +0.3614] | +0.1698 [+0.1154, +0.2175] |
| **non-test fraction, restricted labels** | **no** | **+0.2617 [+0.1305, +0.3695]** | **+0.1603 [+0.1003, +0.2125]** |
| fixed 0.20 | no | +0.2601 [+0.1152, +0.3718] | +0.1691 [+0.1237, +0.2073] |
| fixed 0.25 | no | +0.2699 [+0.1135, +0.3988] | +0.1609 [+0.1105, +0.2054] |
| fixed 1/3 | no | +0.2666 [+0.1176, +0.3984] | +0.1713 [+0.1237, +0.2154] |
| fixed 0.50 | no | +0.2858 [+0.1317, +0.4323] | +0.2028 [+0.1530, +0.2525] |

The finding does not depend on the leak. `src/activity_cliff/analysis/ndse_analysis.py` now emits three arms carrying
`sizing_depends_on_test_labels` with values `direct`, `indirect`, `none`, and the restricted arm
is the one quoted. The two independent implementations of the restricted arm — `src/activity_cliff/analysis/ndse_analysis.py`
and `src/activity_cliff/audit/audit_ndse_signals.py` — agree to six decimals.

The external ADMET arm received the same treatment and also holds: **+0.3583 [+0.1351, +0.5255]**,
4 of 4 datasets in the same direction, against +0.3256 matched.

### 3.2 B — molecule correspondence: no defect, and now proven

**The check.** A previous pass had switched to positional joining after noticing SMILES
canonicalisation discrepancies, licensing it only by equal table length and an equal `split`
column. That is not a proof of correspondence.

**What was done.** `src/activity_cliff/audit/audit_join_integrity.py` re-canonicalises every benchmark SMILES with the
identical RDKit call used by `common.load_target` (`MolToSmiles(m, isomericSmiles=True)`, so
stereochemistry is retained and `load_target` already rejects any target whose canonical
structures are not unique) and compares it **element by element** against each cell's stored
`canonical` column; then compares the test partitions of all three families, and the
per-molecule and prediction tables, as sets of canonical structures.

**Result: 180/180 cells pass all seven checks, 0 positional mismatches.** The discrepancy the
earlier pass saw is real and harmless: **1 804 of 48 714** raw SMILES strings differ from their
canonical form, in 162 of 180 cells, but row order is identical, because `load_target` only adds
columns and `split_indices` works on positional indices. The positional join was correct. It is
now asserted in `ndse_analysis.non_test_cliff_fraction` by identity rather than by proxy, and
`src/activity_cliff/audit/audit_ndse_predictors.py` joins across families on the canonical structure and additionally
asserts that the two families' cliff flags agree per molecule.

### 3.3 C — the provenance gate on reused cells (closing H21 in code)

**The check.** `src/activity_cliff/experiments/run_frozen.py` reused a stored pilot cell after verifying only the benchmark
data hash and split equality. This is how eight cells computed under scikit-learn 1.10.0 entered
a run pinned to 1.9.0 (H21).

**The fix.** `run_frozen.check_reuse_provenance` now refuses a stored cell unless **every**
provenance field matches the environment now running — target, protocol, seed, data hash,
production mode, and `sklearn`, `rdkit`, `python` — and a field that is simply *absent* from an
older artefact counts as a mismatch rather than passing by omission. The reuse path additionally
requires that the pilot's selected hyperparameters equal those the frozen run would load.
`tests/test_frozen_provenance.py` pins this with 18 tests covering each version field, each
missing field, the data hash, development/fast cells, cell identity, and the end-to-end gate in
`experiment.run_target`. The full suite is 34 tests and passes.

**The artefacts themselves are clean**, verified independently rather than by cell count
(`src/activity_cliff/audit/audit_artifact_uniformity.py`): 540/540 cells present; **one** software environment
(rdkit 2026.09.3, scikit-learn 1.9.0, Python 3.13.14); 540/540 data hashes matching the files on
disk; 540/540 production, non-fast cells of the expected shape; **0** reused pilot artefacts;
**0** cross-family partition-size disagreements. H21's own measured effect reproduces exactly
(max absolute change in the ratio 0.01970 in a single cell, mean signed −0.00024, splits
identical). The six frozen artefacts in `report/` are byte-identical to the outputs of the run
that produced them.

One hygiene problem was found and corrected: the compute host's project root held **stale** copies
of `src/activity_cliff/cluster_statistics.py` and `src/activity_cliff/experiments/experiment.py`, and its `report/` directory held superseded NDSE
tables from the incomplete run. The reported tables were produced from the working directory
the frozen run imported from, whose copies match the local repository byte for byte, so no
result was affected. Both locations
are now synchronised and the superseded tables moved to `report/superseded_2026-12-13/`.

### 3.4 F — a reported result with no saved code (H26)

`report/table_ndse_external_admet.csv`, cited for the external endpoint, was produced by a script
that was never written to the repository, contradicting the project's own claim that every number
is traceable to code. `src/activity_cliff/analysis/external_ndse_readout.py` now regenerates the read-out from the stored
per-molecule artefacts and asserts agreement with the published table at `rtol = 1e-9` on all four
datasets. It reproduces exactly, and it adds the leakage-free prospective arm and the per-quartile
table that the next item needed.

### 3.5 An unreported pre-registered endpoint that fails

`docs/protocols/PROTOCOL_NDSE.md` section 5 declared monotonicity of error across h quartiles as a **secondary**
endpoint of the external arm. It was computed in the original run and never reported. It **fails
on all four** usable external datasets. On the benchmark the corresponding **primary**
pre-registered claim N1 holds on the frozen test partition on both protocols: macro RMSE
0.4994 / 0.6097 / 0.7096 / 0.8840 across quartiles on official (Q4/Q1 = 1.770, 23 of 30 targets
individually monotone) and 0.6122 / 0.7381 / 0.8362 / 0.9620 on scaffold (1.571, 22 of 30).

---

## 4. Scientific novelty, verified against the primary sources

This is the part of the audit that changes what the paper may claim. The earlier positioning
rested on works that had been named but not read.

### 4.1 The statistic is prior art, on this benchmark, five months earlier

**K. Harish, "Local structure-activity landscape roughness detects the activity-cliff failure
mode that standard QSAR reliability methods miss", Research Square `rs-10071162/v1`, posted
9 July 2026**, code MIT, data and Zenodo snapshot public. It defines the neighbourhood activity
dispersion `D(i) = std{y_j : j in N_k(i)}` over a test compound's nearest **training** compounds,
states that it is computable before any assay of the query, and evaluates it on **the same 30
MoleculeACE targets** with the benchmark's own cliff annotations and splits.

Five of this project's results are replications of his:

| this project | Harish 2026 |
|---|---|
| local dispersion ranks error at rho = 0.284 [0.246, 0.297] | median rho = 0.28 over 30 targets, 0.23 after controlling for the applicability domain |
| similarity filters *retain* cliff compounds, −8.7 to −11.9 pp | the distance-based applicability domain flags cliffs at ROC-AUC 0.35, inverted |
| ensemble spread does not concentrate cliffs (−0.9 pp, n.s.) | ensemble variance at chance on cliffs (0.51) |
| dispersion-scaled conformal intervals beat similarity-scaled ones on cliff coverage | roughness-conditioned Mondrian intervals lift cliff coverage to 89.5% against 82.0% for the applicability domain |
| graph models lose to fingerprints, and not because of cliffs | the GIN deficit is largest in the *smoothest* quartile |

Independent replication has value and will be reported as replication. Priority is his.

### 4.2 And the statistic is not the best member of its family for this purpose

`src/activity_cliff/audit/audit_ndse_signals.py` gave sixteen label-free signals and one oracle the identical group size,
the identical predictions and the identical leakage-free sizing, with Holm and
Benjamini-Hochberg correction over the family of sixteen and cluster-robust intervals. Official
protocol, frozen test, 180 cells:

| signal | hard/easy ratio | minus cliff ratio | Holm p | NDSE minus signal |
|---|---|---|---|---|
| oracle `abs(y − local mean)` | 2.6563 | +1.4420 | — | −1.1803 |
| **random-forest ensemble variance** | **1.5086** | +0.2944 | <0.0001 | **−0.0327 [−0.0939, +0.0355]**, p 0.70 |
| local dispersion k = 16 (NDSE) | 1.4759 | +0.2617 | <0.0001 | 0 |
| local dispersion k = 50 | 1.4556 | +0.2414 | 0.0056 | +0.0203, p 0.37 |
| nearest-neighbour similarity | 1.4342 | +0.2200 | 0.0319 | +0.0417 [−0.0171, +0.1103], p 0.43 |
| local absolute residual k = 16 | 1.4023 | +0.1881 | 0.0370 | +0.0736, p 0.0011 |
| learned error model | 1.3572 | +0.1430 | 0.0414 | +0.1187, p <0.0001 |
| `abs(prediction − local mean)` | 1.2290 | +0.0148 | 0.7855 | +0.2469, p <0.0001 |
| cliff label (the benchmark's own subset) | 1.2142 | — | — | — |

Readings that follow, on both protocols:

* **Ten of sixteen** label-free signals beat the cliff label after Holm correction (thirteen
  under Benjamini-Hochberg). The cliff subset is a poor stratification of error relative to a
  *family*, not relative to one bespoke statistic.
* **No signal is significantly better than dispersion, and dispersion is significantly better
  than only 11 of 15 on official and 7 of 15 on scaffold.** Ensemble variance is nominally better
  on both protocols and the difference does not survive multiplicity control. Nearest-neighbour
  similarity is indistinguishable.
* The oracle that reads the evaluated label reaches 2.66, so dispersion recovers about **29%**
  of the attainable excess separation on the official protocol. There is a great deal of headroom
  and no claim that the statistic is near optimal.

There is no conflict with Harish: he measures *detection of the cliff label*, at which ensemble
variance is at chance; this measures *separation of error*, at which it is excellent. Both results
say the same thing from opposite sides — cliff membership and prediction error are different
targets.

### 4.3 Hu et al., stated accurately, and one accusation withdrawn

arXiv:2605.17265v1 (17 May 2026) contributes **CliffSplit**, which bins test molecules into four
severity groups and reports the ratio of **mean absolute error** (not RMSE) in the top to the
bottom group, and **CliffLoss**, a train-time reweighting; on three QM9 targets and MoleculeNet's
ESOL, FreeSolv and Lipophilicity, over five backbones.

Their severity **is** conditioned on the evaluated molecule's own property. Their pair score
(Eq. 4) is built from the global rank of `|y_i − y_j|`, their molecule-level severity (Eq. 9) is a
maximum over edges to training neighbours, and their section 5.1 writes the binned quantity as
`D(i) = max over training neighbours of s_ij |y_i − y_j|`, in which `y_i` is the test molecule's
own label. That part of the project's earlier reading was correct and stands.

**The charge that their definitions contradict their own claim is withdrawn.** Their sentence
that "no information derived from the test set itself enters the assignment" is, in context, a
statement that the *reference pool* is training-side only, which their construction honours, and
they say plainly that the construction "uses ground-truth labels offline". The correct and
narrower observation is that their severity conditions on the quantity being predicted, so part
of the severity-error association they report follows from the conditioning; they do not discuss
this, and nothing in the paper claims they do. Two further corrections: only FreeSolv overlaps
the ADMET sets of our external arm, so the earlier phrase "the comparison to it is direct"
overstated the overlap; and their CliffLoss result, a train-time reweighting that reduces the
cliff-to-smooth gap by up to 30%, sits **outside** the family bounded in section 10.1 of
`FINDINGS.md` and is therefore published evidence that the narrow scope of that bound is the
right scope.

### 4.4 The rest of the lineage, by what each quantity conditions on

SALI (Guha & Van Drie 2008) scores a *pair* as `|y_i − y_j| / (1 − s_ij)`: label-conditioned on
both members. SARI (Peltason & Bajorath 2007), MODI (Golbraikh et al. 2014), RMODI (Luque Ruiz &
Gómez-Nieto 2018), ROGI (Aldeghi et al. 2022) and its successors all summarise a **whole
dataset's** landscape from its labels; Harish confirms a dataset-level index cannot resolve which
compounds will be mispredicted. Sheridan et al. 2004 established that nearest-training similarity
and neighbour count discriminate prediction accuracy — a label-free, prospective, molecule-level
difficulty axis, and the ancestor of all of this. Toplak et al. 2014, Bosnić & Kononenko, Aniceto
et al.'s reliability-density neighbourhood and Sahlin's kNN error estimates populate the same
family. Alamri et al. 2026 independently report that cliff compounds lie closer to the training
set (0.807 against 0.694) and that the cliff labels leak across the split. Full table in
`LITERATURE_REVIEW.md` section 10.3.

---

## 5. Mathematical and statistical audit

### 5.1 Both derivations are correct

**Selection conditioning** (`FINDINGS.md` section 5). With `y = mu + e`, `e ~ N(0, sigma^2)`, a
predictor recovering `mu`, and `u = e_i − e_j`, `v = e_i + e_j`: `u` and `v` are jointly Gaussian
with zero covariance, hence independent, `Var(u) = Var(v) = 2 sigma^2`, and `e_i = (u+v)/2`. The
cliff event constrains `|u| > tau` alone, so
`E[e_i^2 | cliff] = (E[u^2 | |u|>tau] + 2 sigma^2)/4`, and with `a = tau/(sigma sqrt 2)` the
truncated second moment is `2 sigma^2 (1 + Q)`, `Q = a phi(a)/(1 − Phi(a))`. This gives
`sigma^2 (1 + Q/2)`, as stated. With `p = 2(1 − Phi(a))` and the non-cliff moment obtained by
subtraction from the unconditional `sigma^2`, the ratio
`sqrt[(1+Q/2)(1−p)/(1 − p(1+Q/2))]` follows exactly. **Verified line by line; both expressions
are right**, and the subtraction is the correct way to handle the complement.

Assumptions that must be stated in the paper, none of them hidden in the current `FINDINGS.md`
but none stated together either: the regression function is locally constant over a cliff pair;
the noise is Gaussian and independent across molecules; the predictor is unbiased for `mu`; and
the single-pair form holds at degree one, which the Gauss-Legendre quadrature over the measured
degree distribution replaces. The threshold maps exactly, since a tenfold concentration ratio is
one log unit in `pKi`.

**Affine recombination** (`FINDINGS.md` section 10.1). For `y_lambda = f + lambda(f − mu)`, with
`r = y − f` and `d = f − mu`, the residual is `r − lambda d`, so
`MSE(lambda) = mean[r^2] − 2 lambda mean[r d] + lambda^2 mean[d^2]` and
`lambda* = C/V`. **Correct.** The scope statement already in the document is the right one and
must not widen: it bounds affine recombinations of *these two predictors* with oracle
coefficients fitted on the evaluated subset. It bounds nothing non-linear, nothing with extra
inputs, nothing per-stratum, and nothing learned during training. Hu et al.'s CliffLoss is a
published counterexample to the wider claim and should be cited at exactly that point.

### 5.2 Statistical adequacy

**Adequate.** Seeds are averaged within a target before any across-target statistic; intervals
resample whole shared-molecule clusters, so the 103 target pairs that share compounds — including
one pair sharing 1 979 molecules, 76% of the smaller set — cannot inflate precision; the point
estimate and the interval are both the mean over targets, which was the estimand mismatch fixed
in H11; and the equal-cluster variant is kept alongside. This audit added two-sided p-values read
from the same cluster-bootstrap distribution, with Holm and Benjamini-Hochberg correction across
the family of sixteen signals. The conclusions in section 4.2 are stated at the Holm level, the
stricter of the two.

**Where it is thin**, and these are the honest limits:

* **The external arms are underpowered by construction.** The ENPP2 arm has 43 test compounds and
  5 cliff compounds and cannot resolve the effect it was built to test. The ADMET arm bootstraps
  over four datasets. Neither is a confirmation; both are consistency checks.
* **Six of the ten declared ADMET sets were degenerate** under the tenfold-gap rule, which is a
  real limitation of the cliff formalism and is worth a sentence in the paper, but it also means
  the external arm was selected to the four sets where the rule happened to produce a non-trivial
  subset.
* **The selection theory's quantitative claims are not robust to the noise distribution**: under
  heavy-tailed noise the cross-target correlation collapses from 0.761 to 0.053. This is already
  documented and the theory must be presented as a sufficient account the metric cannot
  distinguish from alternatives, never as the established cause.
* **The implied per-target noise does not track the measured per-target noise** (r = 0.169,
  p = 0.52). The aggregate agreement of 0.519 against 0.514 is a one-number coincidence.

### 5.3 Partition discipline and the effect of prior test exposure

The boundaries hold: no test label entered any fitting routine, no hyperparameter or method
configuration was chosen on test performance, and development runs never featurise the test
partition (enforced by a test). The two real exposures are already declared and are restated
rather than softened:

1. **Two pivotal research decisions were made after looking at test-partition descriptive
   statistics** (`LEAKAGE_AUDIT.md` section C). No later analysis removes this. The only thing
   that can be said in mitigation is that the frozen evaluation, run afterwards, changed two
   results and both went *against* the project's prior expectation — the residual correction
   reversed sign and the ratio band widened.
2. **The analyses in this audit were specified after the test partition had been read many
   times.** They are therefore **post-hoc checks of an already-reported direction**, not
   pre-registered endpoints, and they are labelled so in every table they produce. They were run
   once, with the signal set, orientations and fixed fractions written into the script before
   execution, and every outcome is reported — including the one that is unflattering to the
   project.

The practical consequence for the paper: the confirmatory weight of the frozen evaluation
applies to the pre-registered endpoints (N1 to N4, the representation sweep, the residual
correction, the amplification prediction). The sizing-sensitivity, signal-comparison and
predictor-robustness analyses are robustness checks and must be presented as such, however
strongly they come out.

### 5.4 Claims that must not be made

Checked against the current documents; all four are currently respected and must stay that way.

* **The cliff/non-cliff ratio is not universally independent of the model.** Measured across 22
  predictors on the frozen test partition the band is 1.1297 to 1.2973 on official and 1.0770 to
  1.1985 on scaffold. H23's one-line summary says "1.13 to 1.30", which is the official protocol
  only; including scaffold the band is 1.08 to 1.30. `FINDINGS.md` section 4 states it correctly
  per protocol. The defensible form is *largely, not wholly, insensitive to the predictor*, which
  still defeats the metric's intended use.
* **NDSE does not improve prediction accuracy.** It is a reporting axis. Nothing in this project
  shows any gain in point prediction; the one attempt at that is refuted on held-out data (H22).
* **The affine bound does not extend to non-linear or neural post-hoc corrections.**
* **ACANet dominates its own fingerprint baseline on both subsets**, so architecture does improve
  absolute error even though the ratio stays put. "Invariance" is a property of the ratio, never a
  claim that cliff-aware learning is futile.

---

## 6. Confirmed contributions

Ranked by how hard a reviewer with the literature in hand would find it to dispute them.

**C1 — The cliff/non-cliff error ratio is largely insensitive to the predictor.** Frozen test
partition, 22 predictors, 360 method-protocol readouts, 30 targets, 3 seeds, both protocols. The
band is 1.13 to 1.30 on official and 1.08 to 1.20 on scaffold, across predictors whose cliff RMSE
differs by far more, and the ratio is statistically indistinguishable between a tuned kernel model
and a crude 16-neighbour local average. Confirmed on per-target numbers the project did not
produce (GraphCliff from checkpoints, GraphCliff retrained, ACANet released results). Alamri et
al. 2026 report no cliff/non-cliff ratio at all, so nothing in the recent literature touches this.
**No prior art found. Strongest result.**

**C2 — A closed-form account of why the ratio moves, predicted without fitting the ratio.** The
derivation is verified correct. With the consensus-graph degree distribution *measured* from the
structures (mean 5.27 neighbours, median 3, 22% of molecules isolated) and the selection moments
integrated by Gauss-Legendre quadrature, the only remaining freedom is the noise level, solved
per target to match that target's cliff fraction exactly. It then predicts the ratio at 1.2733
against 1.2411 observed, a signed residual of +0.0322, correlating with the per-target ratio at
r = +0.761, and implies a noise level of 0.525 log units against 0.514 measured directly from
ChEMBL replicate pairs. **Novel; fragile under the noise distribution, and must be presented as a
sufficient account rather than the cause.**

**C3 — A bound on post-hoc affine recombination.** An oracle fitting the best affine combination
of a global model and a local average *directly on the evaluated subset* gains 4.01% of cliff
RMSE on official and 6.56% on scaffold, and gains essentially the same on the non-cliff subset, so
the attainable gain is **not cliff-specific**. Within the one-parameter amplification family,
`C_cliff` is approximately zero, so there is nothing to amplify. **Novel, correct, and correctly
scoped.** It deserves to be stated as a proposition.

**C4 — At matched subset size, a label-free axis separates error better than the benchmark's
label-conditioned cliff subset.** This is the surviving form of the constructive claim, and it is
the comparison, not the statistic:

* Frozen test partition, 180/180 cells, both protocols, leakage-free sizing: **+0.2617
  [+0.1305, +0.3695]** official, **+0.1603 [+0.1003, +0.2125]** scaffold.
* Robust to every sizing rule, including four fixed a priori.
* Robust to the predictor: **22 of 22** predictor-protocol readouts positive, **22 of 22**
  intervals excluding zero, from +0.078 to +0.358.
* **Ten of sixteen** label-free signals beat the cliff label after Holm correction, including two
  textbook uncertainty estimators. The result is about the family, not about one statistic.
* Pre-registered claim N1 holds on held-out data on both protocols; N2 holds (Spearman 0.864 and
  0.709 against the cliff-RMSE ranking); N4 **fails**.
* Independent property domain: +0.3583 [+0.1351, +0.5255] under leakage-free sizing, 4 of 4.

**The statistic itself is Harish's (July 2026) and must be cited, not claimed.** What is new is
putting a label-free axis and the label-conditioned subset on the same footing and asking which
separates error better, and the explanation the selection theory supplies for the answer.

**C5 — Service findings.** The attainable RMSE floor from molecule-level representation
collisions with its three-way decomposition (hashing 5 groups, none harmful; binarisation 229;
genuine representation limits 74), 0.0046 on the cliff subset with 26 of 30 targets at exactly
zero, independently re-derived from raw structures at 1e-12. The upstream metadata table
disagreeing with the corrected data on 28 of 30 cliff counts. The published cliff labels
reproducing at 0.9999 once two implementation details are matched. GraphCliff's checkpoints
reproducing its paper (0.6645 / 0.7569 against 0.665 / 0.757) while retraining with the authors'
own defaults gives 0.7136 / 0.8073. Modest novelty, high service value, a paragraph each.

**C6 — Documented honest failures.** The pre-registered residual correction reversing from
−0.0034 on development to **+0.0044 [+0.0018, +0.0079]** on the frozen test partition; the
validation-based per-target selection overfitting, so a fixed SVR *beats* the selected model on
test (−0.0042); the deviation-amplification prediction refuted by its own pre-registered test
(`lambda*_cliff` = +0.024 [−0.139, +0.194]); endpoint N4 failing; and external monotonicity
failing on 4 of 4 datasets. These are the project's strongest credibility asset and belong in the
abstract, not an appendix.

---

## 7. Hypotheses that were not confirmed

| hypothesis | status |
|---|---|
| representation collisions explain the cliff gap | **refuted**; floor 0.0046 against an observed 0.78 |
| a richer representation repairs the gap | **refuted**; only a model change helps, on both partitions |
| local residual correction improves cliff error | **refuted on held-out test data** (H22); transfers negatively |
| deviation amplification `y = f + lambda(f − mu)` helps | **refuted by its own pre-registered test** (H15) |
| NDSE escapes dependence on the cliff fraction (N4) | **failed**; r = −0.470, slightly stronger than the cliff ratio's −0.364 |
| the cliff-fraction correlation confirms label-conditioned selection specifically | **withdrawn** (H18); a label-free stratification reproduces it |
| the learned difficulty model is a useful uncertainty signal | **rejected externally**; +2.601 [+1.798, +3.444] on ENPP2, and worst interval score of six scales |
| error is monotone across h quartiles on external data | **fails**, 0 of 4 datasets |
| the label-free statistic or its behaviour versus the applicability domain is new here | **not confirmed**; Harish 2026, five months earlier, same benchmark |
| NDSE is the best prospective difficulty signal | **not confirmed**; ensemble variance is at least as good |
| per-target noise can be inferred from the cliff metric | **not confirmed**; r = 0.169, p = 0.52 |

---

## 8. Remaining limitations

1. **No prospective or decision-level validation.** Nothing here shows that any recommendation
   changes a real selection outcome. The closest is selective prediction: discarding the hardest
   half by local dispersion lowers mean absolute error by 16.3% and raises the cliff share of the
   discarded set by 5.1 points on a 35.5% base. Both are modest.
2. **The external validation is underpowered and partly selected.** ENPP2 cannot resolve its own
   primary contrast; the ADMET arm bootstraps over four datasets, chosen because six of the ten
   were degenerate.
3. **The selection theory is sensitive to the noise distribution** and the per-target noise
   inference does not validate.
4. **The scaffold protocol repartitions the whole dataset**, so it is a stress test, not an
   independent confirmation relative to analyses that read official test labels.
5. **Absolute errors are not comparable to published ones**: this project fits on 70% of the
   official training partition against 90–100% elsewhere.
6. **The graph family has no frozen test read-out** (8 of 180 cells, deliberately withdrawn). The
   test-partition graph comparison exists only through GraphCliff and ACANet, under their
   protocols.
7. **Two pivotal decisions were made with test descriptive statistics in view**, and this audit's
   own analyses are post-hoc robustness checks rather than pre-registered endpoints.
8. **The constructive statistic is not novel**, and a standard uncertainty estimator matches it on
   the project's own benchmark.
9. **Headroom is large and unexplained**: an oracle that reads the evaluated label separates error
   at a ratio of 2.66 against 1.48 for the best label-free signal. No mechanism is offered for the
   gap, and none should be read into the band of ratios across predictors either.

---

## 9. Readiness for publication

**Ready to write, with the framing fixed first.**

| dimension | assessment |
|---|---|
| data integrity and provenance | verified independently; 540/540 cells, one environment, identity-level joins |
| reproducibility | high, and the one gap found is repaired; two platforms, 34 passing tests |
| statistical rigour | cluster-robust, seed-averaged, estimand-matched, multiplicity-corrected |
| originality of the critique (C1–C3) | high; no prior art found for any of the three |
| originality of the constructive half (C4) | **the comparison only**; the statistic is prior art |
| strength of evidence for C4 | strong: 7 sizing rules, 11 predictors, 16 signals, 2 protocols, 1 external domain |
| external validation | weak and honestly labelled |
| practical significance | weak, and should be claimed as weak |
| fit for IEEE Digital Generation | **clear accept** |
| fit for *J. Cheminform.*, *JCIM*, NeurIPS D&B | **defensible**, decided by the framing in section 10 |

The single blocking condition: **the paper must cite Harish 2026 in the introduction, not in a
late related-work paragraph, and must not present the dispersion statistic as its own
contribution.** A reviewer who finds that preprint after reading such a claim will reject the
paper, and would be right to.

---

## 10. Recommended central concept for the paper

> **A benchmark subset defined by the quantity being predicted plausibly measures selection
> as much as difficulty — and on the benchmark's own data, ten of sixteen label-free axes
> stratify error significantly better than it does.**

The argument in five steps, each already evidenced:

1. **The metric does not measure what it is read as measuring.** The cliff/non-cliff error ratio
   sits in a narrow band across 22 predictors on held-out data, including a tuned kernel model and
   a crude local average, so comparing methods on cliff RMSE largely compares operating points and
   dataset composition. *(C1)*
2. **Here is a mechanism that would produce exactly this, and it fits.** A closed form for
   conditioning a subset on the label being predicted, validated against Monte Carlo and then
   against a measured degree distribution and two per-target scalars, reproducing the observed ratio, its
   cross-target variation, and a noise level that matches an independent ChEMBL measurement. It
   is presented as a **sufficient account that the metric cannot distinguish from the
   alternatives**, never as the established or sole cause — competing accounts are not excluded,
   the fit is fragile under heavy-tailed noise, and the per-target noise inference does not
   validate. *(C2)*
3. **The obvious fix is closed off.** No affine recombination of a global and a local predictor —
   not even with oracle coefficients fitted on the evaluated subset — has cliff-specific leverage;
   the attainable gain is ordinary recalibration. *(C3)*
4. **And the project tried anyway, and failed, on the record.** A pre-registered correction that
   gained on development reversed sign on held-out test data; the amplification prediction was
   refuted by its own test. *(C6)*
5. **So report something else.** At matched subset size, every one of sixteen difficulty axes that
   never sees the evaluated label — including a random-forest ensemble variance and a
   nearest-neighbour similarity that any practitioner already computes — separates error better
   than the cliff subset does, on both protocols, for all eleven predictors, under label-free
   sizing, and on an independent property domain. The recommendation is to report error stratified
   by a prospective neighbourhood statistic, citing Harish 2026 for the statistic, and to quote
   cliff RMSE only alongside its complement and its subset size. *(C4)*

Title in that spirit, not as a proposal of a metric: something on the order of *"Conditioning on
the outcome: what the activity-cliff error gap measures, and what to report instead"*.

Secondary framing to avoid: "we propose NDSE", "a new difficulty metric", "a method for activity
cliffs". All three are refuted or pre-empted by the material above.

---

## 11. Compact inventory for the write-up

### Formulas

| # | content | source |
|---|---|---|
| F1 | collision floor: `MSE_T(f) >= (1/|T|) sum_g |g ∩ T| Var(y over g ∩ T)` | `FINDINGS.md` §2 |
| F2 | `E[e_i^2 | cliff] = sigma^2 (1 + Q/2)`, `Q = a phi(a)/(1 − Phi(a))`, `a = tau/(sigma sqrt 2)` | §5, verified §5.1 here |
| F3 | `RMSE_cliff / RMSE_noncliff = sqrt[(1+Q/2)(1−p)/(1 − p(1+Q/2))]`, `p = 2(1 − Phi(a))` | §5, verified |
| F4 | degree-mixed version: F2–F3 integrated by quadrature over the measured degree distribution | §5 |
| F5 | `MSE_S(lambda) = MSE_S(0) − 2 lambda C_S + lambda^2 V_S`, `lambda*_S = C_S/V_S` | §10.1, verified |
| F6 | oracle affine bound `a f + b mu + c` fitted on the evaluated subset | §10.1 |
| F7 | `h(x) = sqrt( sum_j w_j (y_j − mu(x))^2 )`, `w_j ∝ max(T,1e-8)^4`, k = 16, fitting labels only — **cite Harish 2026** | `docs/protocols/PROTOCOL_NDSE.md` §2 |
| F8 | matched-size contrast `R(s, f) = RMSE(top f by s) / RMSE(rest)`, with `f` from a sizing rule | §10.2 |

### Tables

| # | content | file |
|---|---|---|
| T1 | cliff/non-cliff ratio across 22 predictors, both protocols, frozen test | `results/frozen_test/table_frozen_ratios.csv` |
| T2 | ratio from external implementations: GraphCliff ×2, ACANet, local mean | `results/external/graphcliff_per_target.csv`, `results/external/acanet_per_target.csv` |
| T3 | degree-null prediction of the per-target ratio, not fitted to the ratio | `results/descriptive/dev_degree_null.csv` |
| T4 | representation sweep, paired cliff-RMSE, development **and** frozen test | `results/frozen_test/table_frozen_paired.csv` |
| T5 | residual correction: development gain, test reversal, fixed SVR beating selection | `results/frozen_test/table_frozen_paired.csv` |
| T6 | `lambda*` per subset and the oracle affine bound | `report/table_frontier_statistics_{official,scaffold}.csv` |
| T7 | **NDSE sizing sensitivity, 7 rules including 4 label-independent** | `results/frozen_test/ndse_sizing_sensitivity.csv` |
| T8 | **sixteen label-free signals at matched size, Holm and BH corrected** | `results/frozen_test/ndse_signal_comparison.csv` |
| T9 | **the contrast across 11 predictors, 22/22 significant** | `results/frozen_test/ndse_predictor_robustness.csv` |
| T10 | conformal interval quality by scale, including cliff and tight-80 coverage | `results/development/table_interval_quality.csv` |
| T11 | signal enrichment: which filters concentrate cliffs and which invert | `results/development/table_signal_enrichment.csv` |
| T12 | collision taxonomy and attainable floors per representation | `results/descriptive/table_collision_taxonomy.csv`, `results/descriptive/table_representation_floors.csv` |
| T13 | external ADMET arm, matched and leakage-free prospective | `results/external/table_ndse_external_admet_v2.csv` |
| T14 | **audit provenance: 540/540 uniform, 180/180 identity-verified joins** | `results/audit/artifact_uniformity_summary.json`, `results/audit/join_integrity_summary.json` |

### Figures

| # | content | file |
|---|---|---|
| G1 | per-target cliff ratio against the label-free ratio, matched and prospective arms overlaid | `figures/fig_ndse_matched.png` |
| G2 | paired cliff-RMSE differences by representation on the frozen test partition | `figures/fig_representations_frozen.png` |
| G3 | selection-theory fit: predicted against observed per-target ratio | `figures/fig_selection_theory.png` |
| G4 | attainable floors by representation against observed error | `figures/fig_representation_floors.png` |
| G5 | risk-coverage and selective prediction | `figures/fig_risk_coverage.png`, `figures/fig_selective_prediction.png` |
| G6 | conformal coverage by scale, marginal and on cliff compounds | `figures/fig_conformal_coverage.png` |
| G7 | deviation-amplification curve with `lambda*` marked | `report/fig_frontier_{official,scaffold}.png` |
| G8 | **new, to draw:** the sixteen-signal matched-size comparison as a forest plot against the cliff ratio | from T8 |

A paper of this scope needs roughly: F2, F3, F5 and F7 in the text; F1, F4 and F6 in an appendix;
T1, T7, T8 and T5 as main tables; T3, T4, T6, T9, T13 and T14 as supplementary; and G1, G8, G3
and G2 as the four main figures.

---

## 12. What this audit did not do

* It did not re-run any completed experiment. The 540 frozen cells were audited, not recomputed.
* It did not read the Harish preprint's code or attempt to reproduce his numbers; the comparison
  rests on his reported values.
* It did not verify the sections of Hu et al. beyond Table 2, which were not retrievable as text.
* It did not re-derive the ENPP2 external arm, whose artefacts are local only.
* It did not re-examine the ten assumption sets of the noise-robustness analysis, the ChEMBL
  replicate extraction, or the GraphCliff and ACANet reproductions, all of which were checked by
  earlier passes and whose artefacts are present and complete.
* It did not extend to the manuscript, which is prepared separately.

---

## 13. Addendum, 2026-12-13: claims tightened and the paper package assembled

The research phase closed with this audit. Two wording changes and one deliverable followed.

**Two claims were tightened**, in this file and in `FINDINGS.md`,
`RESEARCH_HISTORY.md`, `REVIEW_ASSESSMENT.md` and `FINAL_RESEARCH_REPORT.md`:

1. **"Any of sixteen label-free axes" became "ten of sixteen".** The statistically supported count
   after Holm correction is **10 of 16** on each protocol (13 of 16 under Benjamini-Hochberg); the
   remaining six point the same way but are not resolvable. The recommended central concept in
   section 10 was reworded accordingly.
2. **The selection-conditioning account is now stated throughout as a possible explanatory
   mechanism, never as the demonstrated or sole cause.** `FINDINGS.md` section 5 gained an
   explicit three-part scope — what is established, what is not, and why — and
   `FINAL_RESEARCH_REPORT.md` C2 gained the same paragraph beside the result rather than after it.

**The paper package** assembled at the close of that phase held 118 files, checksummed and
verified, and its documents are published here under `docs/`:
`CONTRIBUTIONS.md` (original contributions, replications of prior work, negative results and
limitations, four strictly separated lists), `DERIVATIONS.md` (every step, with each assumption
stated where it is used), `PROTOCOLS.md`, `REPRODUCIBILITY.md`, `references.bib` (45 entries, 43
generated directly from Crossref or DataCite records with the retrieval evidence preserved),
47 tables, 21 figures, 9 reports, 3 pre-registrations, and the analysis code with its 34-test
suite. Three figures were built for the paper from stored tables, at 600 dpi with PDF companions
and IEEE two-column sizing: the sixteen-signal forest plot, the sizing-sensitivity panel and the
predictor-robustness panel. No experiment was re-run and no model was fitted to produce them.
