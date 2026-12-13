# Activity Cliff Evaluation

A systematic investigation of prediction reliability, selection effects, and evaluation
protocols in molecular machine learning. The study combines mathematical analysis with
large-scale experiments on the MoleculeACE benchmark to examine prediction errors across
complex structure–activity landscapes.

[![License: MIT](https://img.shields.io/badge/license-MIT-orange)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.11%2B-blue)](pyproject.toml)
[![Tests](https://img.shields.io/badge/tests-34%20passing-brightgreen)](tests)
[![Benchmark](https://img.shields.io/badge/benchmark-MoleculeACE-lightgrey)](https://github.com/molML/MoleculeACE)

| Activity records | Biological targets | Experimental configurations | Predictor configurations |
|:---:|:---:|:---:|:---:|
| **48,714** | **30** | **540** | **22** |

## Overview

Potency prediction models are routinely scored twice: once over all test molecules, and once
over the subset labelled as **activity cliffs** — molecules that closely resemble another
compound in the dataset yet differ in measured potency by more than an order of magnitude. The
excess error on that subset is widely used to compare architectures.

This project examines what that excess measures. Membership in the cliff subset is decided by
the activity being predicted, so subset membership and prediction error share a common cause
before any model is involved. Three lines of work follow from that observation: how far the
cliff/non-cliff error ratio distinguishes one predictor from another; what conditioning an
evaluation subset on the predicted quantity implies analytically; and how the cliff subset
compares against difficulty measures that never read the evaluated label, given the same
molecules, the same predictions and the same subset size.

![Experimental pipeline](figures/fig_pipeline.png)

*Experimental design. The held-out evaluation produced 540 result cells. All three analyses
read the same stored per-molecule artefacts, so they score identical predictions on identical
molecules.*

## Research Highlights

**The error ratio is a compressed, protocol-dependent summary.** Across 22 predictor
configurations cliff RMSE spans a relative range of 31.0%, the ratio built from it only 14.8%.
Ranking predictors by cliff RMSE transfers between protocols almost perfectly (Spearman
ρ = +0.95); by the ratio it transfers weakly (ρ = +0.45). Paired comparisons do resolve some
predictor differences, so the ratio is not model-invariant, but it is a narrower and less
stable signal than its use implies.

**Conditioning alone reproduces the reported gap.** A closed-form treatment of subset selection
predicts a ratio of 1.2733 against an observed 1.2411, per-target correlation r = +0.761. It
uses a degree distribution measured from the structures and is calibrated on each target's
cliff fraction and overall error, never on the ratio itself — so a landscape with no
structure–activity discontinuity reproduces the quantity read as evidence of discontinuity.

**Label-free difficulty measures stratify error better.** At matched subset size with
leakage-free sizing, **ten of sixteen** measures that never read the evaluated label separate
error significantly better than the cliff subset after Holm correction (thirteen under
Benjamini–Hochberg), on each protocol; the strongest is a random-forest ensemble variance. The
neighbourhood dispersion statistic used here was introduced by Harish
([2026](https://doi.org/10.21203/rs.3.rs-10071162/v1), preprint) on these same 30 targets, and
the matched-size comparison against the label-conditioned subset builds on it.

**Post-hoc recombination has no cliff-specific leverage.** Inside the cliff subset a model's
departure from its neighbourhood is essentially uncorrelated with the label's departure
(C ≈ −0.003); the best affine combination of a global and a local predictor, fitted by an
oracle on the evaluated subset, removes 3.94% of cliff RMSE against 3.39% of non-cliff RMSE.

## Dataset

| | |
|---|---|
| Source | [MoleculeACE](https://github.com/molML/MoleculeACE) ([van Tilborg et al., 2022](https://doi.org/10.1021/acs.jcim.2c01073)), MIT |
| Revision | `7e6de0bd2968c56589c580f2a397f01c531ede26` (2025-02-15), archive SHA-256 pinned |
| Scale | 30 targets, 48,714 target-specific activity records, 23 Kᵢ and 7 EC₅₀ |
| Potency | `y = 9 − log₁₀(exp_mean [nM])` |
| Cliff rule | similarity ≥ 0.9 in at least one of three measures, and more than tenfold potency difference |
| Target dependence | 103 target pairs share molecules; at a 10% sharing threshold the targets form **12 connected components** |

The benchmark CSVs are fetched rather than redistributed: `scripts/fetch_benchmark.sh`
downloads them at the pinned revision and verifies every file against `data/manifest.json`.
Because targets are not independent, across-target intervals resample whole components.

Two properties of the benchmark are handled explicitly. Its official train/test split is
**cliff-stratified by construction**, and cliff membership is computed over the whole dataset
before that split is drawn, so a training molecule can owe its label to a test partner —
measured here at 2.97% of non-test molecules, consistent with the independent report by
[Alamri et al. (2026)](https://doi.org/10.3390/ijms272210230). Sizing rules that depend on the
evaluated labels, directly or indirectly, are flagged as such in every table.

## Methodology

**Partitions.** The benchmark's own training split is divided internally into three disjoint
roles: 70% for model fitting and cross-fitted out-of-fold residuals, 15% for validation,
carrying every hyperparameter and signal orientation, and 15% for conformal calibration. No
cliff label takes part in forming these internal partitions. The benchmark's held-out test
split is used for reporting. A secondary **scaffold** protocol repartitions the whole dataset
by Bemis–Murcko scaffold; it is internally leakage-free but places official-training molecules
in its test set, so it serves as a stress test and is never pooled with the official protocol.

**Models.** 22 predictor configurations across two families: tree ensembles, a Tanimoto-kernel
support vector regression, a nearest reference, a similarity-weighted 16-neighbour average, a
validation-selected global model, a global/local blend, three residual corrections and an
ensemble; plus random forests on ECFP at radius 1–3, count fingerprints, functional-class
fingerprints, atom pairs, MACCS keys and descriptors. Graph networks (GIN, GINE, MPNN) were run
on the development partition and are documented, but have no held-out read-out.

**Difficulty measures and matched-size comparison.** Sixteen measures are computed from a
query's *k* nearest fitting molecules (*k* ∈ {5, 16, 50}) and from the model itself: weighted
neighbour mean, standard deviation and range, weighted mean absolute out-of-fold residual,
share of distant neighbour pairs, nearest-neighbour and mean similarity, ensemble variance and
a learned error model. None reads the query's own activity; one oracle quantity that does is
reported separately as an upper reference. Each measure is given exactly as many molecules as
the cliff subset holds and scores the identical predictions, so the comparison isolates the
stratification rule from subset size.

**Inference.** Per-target values are averaged over three seeds before any across-target
statistic. Intervals come from a 20,000-draw cluster bootstrap over the 12 components,
size-weighted so the interval brackets the mean over targets. Multiplicity across the sixteen
measures is controlled by Holm, with Benjamini–Hochberg reported alongside. Full detail is in
[`docs/PROTOCOLS.md`](docs/PROTOCOLS.md); derivations are in
[`docs/DERIVATIONS.md`](docs/DERIVATIONS.md).

## Experimental Results

Held-out partition, official protocol, 30 targets. Intervals are cluster bootstraps.

| Analysis | Result | Source |
|---|---|---|
| Spread across 22 predictor configurations | cliff RMSE range 31.0%, ratio range 14.8% | [`table_ratio_predictor_spread.csv`](results/frozen_test/table_ratio_predictor_spread.csv) |
| Protocol transfer of the ranking | cliff RMSE ρ = +0.95; ratio ρ = +0.45 | same |
| Closed form vs observation | 1.2733 predicted vs 1.2411 observed, r = +0.761 | [`dev_degree_null.csv`](results/descriptive/dev_degree_null.csv) |
| Label-free measures beating the cliff subset | **10 of 16** after Holm, 13 of 16 under BH | [`ndse_signal_comparison.csv`](results/frozen_test/ndse_signal_comparison.csv) |
| Best label-free measure | ensemble variance, ratio 1.509 vs cliff subset 1.214 | same |
| Sensitivity to subset sizing | all 7 rules agree, +0.257 to +0.286 | [`ndse_sizing_sensitivity.csv`](results/frozen_test/ndse_sizing_sensitivity.csv) |
| Sensitivity to the predictor | 11 predictors × 2 protocols: 22 of 22 readouts positive | [`ndse_predictor_robustness.csv`](results/frozen_test/ndse_predictor_robustness.csv) |
| External replication | 4 ADMET datasets, +0.3583 [+0.1351, +0.5255], 4 of 4 | [`table_ndse_external_admet_v2.csv`](results/external/table_ndse_external_admet_v2.csv) |
| Oracle affine recombination | 3.94% of cliff RMSE vs 3.39% of non-cliff RMSE | [`table_affine_oracle_bound.csv`](results/frozen_test/table_affine_oracle_bound.csv) |

![Label-free difficulty measures against the cliff subset](figures/fig_signal_comparison.png)

*Sixteen label-free measures against the cliff subset at matched subset size, both protocols in
a shared row order. Filled markers are significant after Holm correction; the oracle measure,
which reads the evaluated label, is an upper reference.*

![Predicted against observed ratio](figures/fig_theory_fit.png)

*Predicted against observed cliff/non-cliff ratio for each of the 30 targets, using a measured
degree distribution and a noise level calibrated on each target's cliff fraction and overall
error.*

Tables are grouped by the partition they were measured on in [`results/`](results/README.md).
Negative and refuted results appear in full in
[`docs/CONTRIBUTIONS.md`](docs/CONTRIBUTIONS.md), including a local residual correction that
improved cliff-subset error in development and reversed sign on held-out data.

## Installation

Python 3.11 or newer. RDKit is the only awkward dependency, so conda is the simplest route.

```bash
git clone https://github.com/aruzhanimm/activity-cliff-evaluation.git
cd activity-cliff-evaluation
conda env create -f environment.yml && conda activate activity-cliff-evaluation
```

With pip instead: `python -m venv .venv && source .venv/bin/activate && pip install -e ".[dev]"`.
Graph models need `".[graph,dev]"`; nothing in the reported results requires it, or a GPU.

Verify the installation in a few seconds, on synthetic molecules and without benchmark data:

```bash
python scripts/smoke_test.py && python -m pytest tests/ -q
```

## Reproducing the Experiments

```bash
scripts/fetch_benchmark.sh                              # pinned revision, hash-verified
scripts/run_development.sh                              # data audit and development runs
scripts/run_frozen_evaluation.sh                        # 540 held-out cells
scripts/make_results.sh results_frozen_20261213         # tables, audit checks and figures
```

Every table under `results/` and every figure under `figures/` is produced by the last step.
The individual commands behind each stage are listed in
[`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md).

Every bootstrap uses seed 42, every model seed is explicit, and ties break by stable sort
order, so repeated runs agree exactly. The 540 result cells are about 460 MB and are
regenerated rather than committed.

## Repository Structure

```
src/activity_cliff/      importable package
  common.py              featurisation, partitioning, metrics, conformal quantiles
  cluster_statistics.py  cluster bootstrap over shared-molecule target components
  data/                  benchmark acquisition and the whole-dataset audit
  experiments/           model families and the held-out evaluation driver
  analysis/              read-outs, statistical inference, selection theory
  audit/                 independent verification of the stored artefacts
  figures/               figure generation from stored tables
scripts/                 pipeline stages and the smoke test
tests/                   34 regression tests
data/                    manifest and provenance; CSVs are fetched
results/                 tables, grouped by evaluation partition
figures/                 figures, each keyed to its source table
docs/                    protocols, derivations, reports, bibliography
```

Module names match those used throughout the protocols and reports, so any script named in the
documentation can be found by name.

## Research Documentation

| Document | Contents |
|---|---|
| [`docs/CONTRIBUTIONS.md`](docs/CONTRIBUTIONS.md) | Findings separated into original work, replications, negative results and limitations |
| [`docs/DERIVATIONS.md`](docs/DERIVATIONS.md) | Every mathematical step, with each assumption stated where it is used |
| [`docs/PROTOCOLS.md`](docs/PROTOCOLS.md) | The experimental protocol as executed |
| [`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md) | Environments, data hashes, commands, integrity evidence |
| [`docs/KNOWN_DISCREPANCIES.md`](docs/KNOWN_DISCREPANCIES.md) | Differences between tables reporting the same quantity, each traced to its cause |
| [`docs/protocols/`](docs/protocols) | The three pre-registrations, written before the held-out evaluation |
| [`docs/reports/`](docs/reports) | Research reports, the independent audit, and the record of corrections |

**Scope and limitations.** The selection account is a sufficient explanation the metric cannot
distinguish from alternatives rather than a demonstrated cause, and it is sensitive to the
noise distribution. The affine bound covers two predictors with oracle coefficients and does
not extend to non-linear or training-time corrections. The cluster bootstrap has 12 resampling
units and the external arm rests on four datasets. Descriptive statistics of the test partition
were inspected before two design decisions were taken, and the sizing, signal and predictor
robustness analyses were specified after the test partition had been read; they were run once
with parameters fixed in advance and every outcome is reported.
[`docs/CONTRIBUTIONS.md`](docs/CONTRIBUTIONS.md) §4 gives the full list with evidence.

## Citation and License

A manuscript based on this work is in preparation. Please cite the repository using
[`CITATION.cff`](CITATION.cff), together with the benchmark and the prior work it builds on:

- D. van Tilborg, A. Alenicheva, F. Grisoni. Exposing the limitations of molecular machine
  learning with activity cliffs. *J. Chem. Inf. Model.* **62**(23), 5938–5951, 2022.
  [doi:10.1021/acs.jcim.2c01073](https://doi.org/10.1021/acs.jcim.2c01073)
- K. Harish. Local structure–activity landscape roughness detects the activity-cliff failure
  mode that standard QSAR reliability methods miss. Research Square, 2026 — preprint.
  [doi:10.21203/rs.3.rs-10071162/v1](https://doi.org/10.21203/rs.3.rs-10071162/v1)

The full bibliography is in [`docs/references.bib`](docs/references.bib), with preprints marked
as such. Code and documentation are released under the [MIT License](LICENSE). The MoleculeACE
benchmark is MIT licensed and fetched from its own repository; the bioactivity measurements it
curates derive from ChEMBL (CC BY-SA 3.0). Published per-target baselines under
`results/external/` come from the GraphCliff and ACANet authors' releases.
