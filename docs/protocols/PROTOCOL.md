# Frozen protocol

Declared 2026-12-13, before any evaluation on the official test partition by our own
methods. Nothing below may change on the basis of test results. Deviations, if any
become necessary, are to be appended with a date and a reason rather than edited in
place.

## 1. Data

Upstream `molML/MoleculeACE`, revision `7e6de0bd2968c56589c580f2a397f01c531ede26`
(2025-02-15), archive SHA-256 `3112ecd7…`, 30 targets, 48 714 molecules. Every CSV is
hashed in `data/manifest.json` and the hash is re-checked at run time. Potency is
`9 − log10(exp_mean [nM])`, which agrees with the official `y [pEC50/pKi]` column to
3.6 × 10⁻¹⁵. The pre-correction release is kept in `data/pre_correction/` for
provenance only and never used for fitting or evaluation.

## 2. Partitions

Four disjoint roles, from `common.split_indices`:

| role | share | use |
|---|---|---|
| fit | 70% of the official training partition | model fitting; cross-fitted out-of-fold residuals; training the difficulty model |
| validation | 15% of training | all hyperparameters, correction knobs, signal orientations, epoch selection |
| calibration | 15% of training | conformal quantiles only |
| test | the official test partition | reporting only, once |

Activity-cliff labels are never used to form our partitions. The benchmark's own
official split *is* cliff-stratified, which is disclosed, not corrected.

Protocols: **official** (the benchmark's own split) is primary; **scaffold-disjoint**
(grouped by Murcko scaffold) is a secondary stress test under which the conformal
exchangeability assumption is not claimed to hold. Three fitting seeds, 42/43/44.

## 3. Primary and secondary endpoints

**Primary.** Macro-averaged cliff RMSE over the 30 targets, equal weight per target,
official split, using the benchmark's published `cliff_mol` labels. Paired per-target
differences against the validation-selected global model, with cluster-bootstrap
intervals.

**Secondary, pre-specified.**
1. Overall test RMSE and non-cliff RMSE; the cliff/non-cliff ratio per target.
2. Cliff RMSE on representation-consistent subsets: Tanimoto ≥ 0.8 and ≥ 0.9 in the
   2048-bit ECFP with chirality, potency gap above one log unit.
3. Conformal interval quality at nominal 0.90: marginal coverage, coverage conditional
   on each cliff subset, mean width, and the Winkler interval score.
4. Selective prediction: risk–coverage behaviour of label-free difficulty signals,
   and the enrichment of cliff compounds in the discarded set.
5. Scaffold-disjoint results for all of the above.

Counts are reported for every subset. No endpoint is added after test evaluation.

## 4. Statistical rules

* Per-target values are averaged over seeds before any across-target statistic.
* Across-target intervals use the cluster bootstrap of `src/activity_cliff/cluster_statistics.py`:
  targets are grouped into connected components of the shared-molecule graph at a
  threshold of 0.10 on the share of the smaller compound set, giving **12 clusters**
  for 30 targets; whole clusters are resampled with equal weight, each represented by
  its own mean. Naive target-level intervals are reported alongside, and a comparison
  is called significant only when both agree.
* Target dependence is disclosed quantitatively: 103 target pairs share molecules, and
  CHEMBL233_Ki/CHEMBL237_Ki share 1 979, 76% of the smaller set.
* No multiple-comparison correction is applied across the exploratory tables; the
  primary comparison is the single pre-specified one in section 3.

## 5. Methods to be compared

Fingerprint protocol (`src/activity_cliff/experiments/experiment.py`): random forest, extra trees, Tanimoto-kernel
SVR, nearest reference, weighted k-NN, mean ensemble, validation-selected global
model, global/local blend, and the fixed, adaptive and heterogeneity-gated residual
corrections, each with constant and locally scaled conformal intervals.

Representations (`src/activity_cliff/experiments/baselines.py`): random forest on ECFP r=1/2/3 binary, ECFP r=2
counts, FCFP r=2, atom-pair counts, MACCS, RDKit descriptors; plus Tanimoto SVR,
tuned weighted k-NN and local kernel ridge on the reference representation.

Graph models (`src/activity_cliff/experiments/graph_models.py`): GIN, GINE, MPNN in plain PyTorch, four-configuration
validation search, three initialisation seeds, epochs chosen on validation only.

External published baselines, under their authors' own protocols and clearly labelled
as such: GraphCliff (official implementation, both retrained and from the released
checkpoints) and ACANet (released per-target results).

## 6. What would falsify the main claims

* *The gap is method-invariant.* Falsified by any method whose per-target cliff/non-cliff
  ratio differs from the 1.21–1.26 band by more than the cluster interval.
* *Representation does not repair the gap.* Falsified by any representation whose paired
  cliff-RMSE advantage over ECFP r=2 binary has a cluster interval excluding zero.
* *The ratio reflects label-conditioned selection.* Falsified if the ratio does not fall
  with the cliff fraction across targets, or if a selection model with measured
  neighbourhood size cannot match the observed ratio under any plausible noise level.
* *Unreliability is partly predictable, cliff membership is not.* Falsified by a
  label-free signal that enriches cliff compounds in the discarded set.

## 7. Analyses already run on test data, declared

Listed in `docs/reports/LEAKAGE_AUDIT.md`. In short: the data audit, the representation floors, the
cliff-selection ratios and the four-target pilot read official test labels for
descriptive purposes, and the two published external baselines were evaluated on the
official test partition under their own protocols. No model, hyperparameter or method
configuration of ours was chosen using test outcomes, and all development of our own
methods used validation and calibration only.

## 8. Audit amendment, 2026-12-13, before staged final scoring

The primary pair is Residual-heterogeneity minus Global-selected (as in the
original README). Average the paired seed differences within each target, then
weight targets equally. Preserve the §4 equal-cluster analysis as a sensitivity
analysis. For the primary cluster percentile interval draw 12 components with
replacement and divide their summed target differences by their summed target
counts within each draw. Count each repeated component with its multiplicity.
Use 20,000 draws, seed 42. Interval width alone says nothing about correctness.
Report both protocols separately. Missing subset scores carry their denominators.

Freeze all method grids, partition seeds, stopping rules, uncertainty scales and
validation-based orientations. Evaluate the existing production entry points;
reuse an already completed full-grid pilot fingerprint configuration when its
data hash, role counts and artifacts agree. Flag the eight reused pilot cells and
their different environment. Retain them in the fixed 30-target benchmark.
Reported endpoints use all 30 targets, both protocols and split seeds 42–44.
For graphs, initialization seeds 0/1/2 run within each split; compute ensemble
metrics from averaged predictions. Store the original scores and any post hoc
verification separately. No interim test scores enter any method decision.

The official benchmark has already influenced research choices. The scaffold
stress test repartitions the entire data source, so some official-test labels
were even used for fitting separate scaffold models. Full-dataset cliff subset
construction also accessed labels. The final readout is retrospective and
protocol-fixed. Independent external validation requires separate provenance.

---

## Declared deviations

### D1, 2026-12-13: graph family excluded from the frozen test evaluation

The frozen test readout covers the **fingerprint**, **difficulty** and **baselines**
families on all 30 targets, both protocols and seeds 42-44. Our own GIN, GINE and MPNN
models are **not** evaluated on the test partition.

Reason, recorded before any frozen test result was inspected. At the observed rate the
graph family needed roughly 36 GPU-hours while competing for the ten CPU cores that the
other three families depend on, and it would have added no new scientific content:

* the development result is already complete on all 30 targets, both protocols and three
  initialisation seeds, and is reported as such;
* a test-partition comparison against graph methods already exists from two published
  models, GraphCliff and ACANet, whose evaluation sets were verified here to carry
  **identical test SMILES and cliff labels** to the official data for 30 of 30 targets
  (`audit/independent/authors_per_target.csv`);
* the quantity the study turns on, the cliff/non-cliff ratio, is invariant across both
  families in development, so a test readout of our graph models would not discriminate
  between any hypothesis under test.

Eight graph cells had already completed when the family was stopped. They are retained
on disk but are **not** reported, because eight of 180 cells is not a readout and
selecting which cells to report after the fact would be exactly the freedom this
protocol exists to remove.

### D2, 2026-12-13: eleven cells recomputed after operator error

Eleven frozen cells (five fingerprint, four difficulty, two baselines) were destroyed
in flight when staging directories belonging to live workers were deleted
(`docs/reports/RESEARCH_HISTORY.md` H14). They are being recomputed by a sweep invocation of the same
entry point with the same frozen configuration, so the recomputed cells are not
distinguishable from the rest; no cell was reported before being recomputed, and no
configuration changed. `scripts/sweep_missing_cells.py` records the before and after counts per
family in its own log.
