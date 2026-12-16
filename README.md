# Uncertainty-Aware Molecular Screening

**Prediction Reliability, Activity Cliffs, and Chemical Novelty**

A study of what activity-cliff evaluation measures, how well label-free reliability signals
substitute for it, and whether those signals help choose which compounds to assay. The work
combines a closed-form analysis of subset selection with experiments on two potency benchmarks,
classical and graph predictors, and a budget-constrained screening simulation.

[![License: MIT](https://img.shields.io/badge/license-MIT-orange)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.11%2B-blue)](pyproject.toml)
[![Tests](https://img.shields.io/badge/tests-78%20passing%2C%202%20skipped-brightgreen)](tests)
[![Benchmarks](https://img.shields.io/badge/benchmarks-MoleculeACE%20%7C%20MTAC-lightgrey)](#datasets)

| Activity records | Biological targets | Experimental cells | Predictors compared |
|:---:|:---:|:---:|:---:|
| **75,687** | **49** | **1,369** | **25** |

## Overview

Potency models are routinely scored twice: once over all test molecules, and once over the subset
labelled **activity cliffs** — compounds that closely resemble another molecule in the dataset yet
differ in measured potency by more than an order of magnitude. The excess error on that subset is
widely used to compare architectures.

Membership in that subset is decided by the activity being predicted, so subset membership and
prediction error share a common cause before any model is involved. This project asks what the
excess measures, whether reliability signals that never read the evaluated label do the job
better, and — the part that matters for practice — whether any of it helps a screening campaign
pick compounds under a fixed assay budget.

![An activity-cliff pair](figures/extension/fig_cliff_pair.png)

*A cliff pair from the benchmark. The two compounds differ by 2.82 log units in measured potency,
roughly 667-fold in Kᵢ. Their fingerprint similarity is 0.61; they qualify as a cliff through the
generic-framework channel at 0.97 — a channel the model itself never sees.*

## Research Questions

1. **How much does the cliff/non-cliff error ratio distinguish one predictor from another?**
2. **What does conditioning an evaluation subset on the predicted quantity imply analytically**,
   and does the implied effect account for the size of the observed gap?
3. **Given the same molecules, predictions and subset size, do label-free difficulty signals
   separate error better than the cliff subset** — and does that hold on targets curated by other
   people, and on graph architectures including one built for activity cliffs?
4. **Does accounting for prediction uncertainty improve compound selection under a fixed assay
   budget**, and what does it cost in chemical novelty?
5. **Can repeated public measurements identify how much of the cliff error gap comes from
   selection** rather than from genuine structure–activity discontinuity?

## Datasets

| | MoleculeACE | MTAC |
|---|---|---|
| Source | [molML/MoleculeACE](https://github.com/molML/MoleculeACE) ([van Tilborg et al., 2022](https://doi.org/10.1021/acs.jcim.2c01073)), MIT | [Mohammed0700/MTAC-Activity-Cliffs](https://github.com/Mohammed0700/MTAC-Activity-Cliffs) ([Alamri et al., 2026](https://doi.org/10.3390/ijms272210230)) |
| Revision | `7e6de0bd2968c56589c580f2a397f01c531ede26` | `d7e6ddcbe71ce5ef01b3c00a50056eff91454636` |
| Deposited targets | 30 | 33 |
| Targets used | 30 | 19 new to this project |
| Activity records | 48,714 (23 Kᵢ, 7 EC₅₀) | 26,973 Kᵢ |
| Upstream | ChEMBL | ChEMBL 37 (30 targets), BindingDB (3) |
| Redistribution | fetched and hash-verified, not committed | **not redistributed — the deposit declares no licence** |

Potency is `y = 9 − log₁₀(c [nM])`, so larger means more potent. A pair forms a cliff when
similarity reaches 0.9 in at least one of three channels and potency differs by more than tenfold.

Three properties are handled explicitly rather than assumed away. MoleculeACE's official split is
**cliff-stratified by construction**, and cliff membership is computed over the whole dataset
before the split, so a training molecule can owe its label to a test partner — measured here at
**2.97%** of non-test molecules, and at 2.80% on the independent panel. Six MTAC targets reproduce
MoleculeACE measurements almost exactly (**99.71%** of 12,252 shared records are bit-identical),
so they are treated as a reproduction stratum and never pooled with the new targets. Targets are
not independent: at a 10% shared-molecule threshold the panels form **12** and **10** connected
components, and every across-target interval resamples whole components.

![Potency distributions](figures/extension/fig_potency.png)

*Both panels with the pKᵢ ≥ 8 screening threshold. It selects 30% of MoleculeACE records against
19% of the panel's, which is why absolute hit rates are never compared across panels.*

## Methodology

**Partitions.** The benchmark's training split is divided into three disjoint roles: 70% fitting
and cross-fitted out-of-fold residuals, 15% validation carrying every hyperparameter, and 15%
conformal calibration. No cliff label takes part in forming them. Reporting uses the benchmark's
own test split, run once after the protocol was written. A secondary **scaffold** protocol
repartitions everything by Bemis–Murcko scaffold as a structural stress test and is never pooled
with the official one. Seeds 42, 43, 44 throughout.

**Predictors.** Tree ensembles, a Tanimoto-kernel SVR, nearest-neighbour and similarity-weighted
local models, global/local blends, residual corrections, alternative fingerprints — and three
graph networks on a pre-declared 12-target subset: GINE, an MPNN, and
[GraphCliff](https://doi.org/10.1145/3770855.3818898), whose released architecture is vendored
unmodified and driven on this project's partitions at equal fitting data.

**Difficulty signals and the equal-size comparison.** Sixteen signals computed from a query's
nearest fitting molecules and from the model itself; none reads the query's own activity. Each is
given a subset the size of the cliff subset and scores identical predictions, so the comparison
isolates the stratification rule from subset size. Two sizing conditions are kept apart: a
**prospective** one taking the size from non-test labels alone, and a **strictly matched** one
taking the observed test cliff count, which reads a test label and is reported as such.

**Screening.** A retrospective simulation over the test pool under a budget of 5% of candidates.
Six strategies — random, ranking by predicted potency, an uncertainty penalty, a reliability
filter, optimistic ranking, and a conformal lower bound — plus two decision-aligned rules that
rank by an estimate of P(Y ≥ t | x). Every raw uncertainty score is mapped into potency units by
isotonic regression on validation before it enters any score; the mapping produces an **error
scale**, and the diagnostics that qualify it are reported rather than assumed.

**Inference.** Per-target values are averaged over seeds, then a 20,000-draw cluster bootstrap
over shared-molecule components gives intervals. Holm correction runs within declared families.
An interval spanning zero is reported as a failure to resolve, never as equivalence. Full detail:
[`docs/PROTOCOLS.md`](docs/PROTOCOLS.md), [`docs/protocols/`](docs/protocols),
[`docs/DERIVATIONS.md`](docs/DERIVATIONS.md).

## Key Findings

**The error ratio is a compressed, protocol-dependent summary.** Across 22 predictor
configurations cliff RMSE spans a relative range of 31.0%, the ratio built from it only 14.8%.
Ranking predictors by cliff RMSE transfers between protocols almost perfectly (ρ = +0.95); by the
ratio it transfers weakly (ρ = +0.45). The same compression appears on the independent panel:
10.5% against 30.5%.

**Conditioning alone reproduces the level of the gap.** A closed-form treatment of subset
selection, calibrated per target on that target's cliff fraction and overall error and never on
the ratio, predicts 1.2733 against 1.2411 observed. On 19 targets new to this project it predicts
1.2668 against 1.2583. A landscape with no structure–activity discontinuity reproduces the
quantity read as evidence of discontinuity. The account does **not** predict which targets have
high ratios: the per-target correlation falls from +0.761 to +0.114 on the new targets.

**Label-free difficulty signals stratify error better, and this replicates externally.** At a
subset size fixed from non-test labels alone, neighbourhood dispersion separates error better
than the cliff subset by **+0.169 [+0.037, +0.289]** under the official protocol and
**+0.232 [+0.130, +0.472]** under scaffold, on 19 targets curated by other people from a later
ChEMBL release. The strictly matched
condition agrees (+0.174, +0.226). The dispersion statistic itself was introduced by
[Harish (2026)](https://doi.org/10.21203/rs.3.rs-10071162/v1); the comparison against the
label-conditioned subset builds on it.

![The primary endpoint under every sizing rule](figures/extension/fig_independent.png)

*The contrast on the independent panel under seven sizing rules, each tagged by whether it reads a
test label, with the quartile curve beside it.*

**It survives a change of model family, including a cliff-aware architecture.** Across GINE, MPNN
and GraphCliff the ratio spans a band 0.063 wide against the fingerprint family's 0.116 on the
same targets, and the comparison is positive in **24 of 24** graph read-outs. At equal fitting
data none of the three beats a tuned Tanimoto SVR on cliff RMSE.

**Uncertainty-aware screening does not improve hit rate, and pessimism costs chemical novelty.**
The pre-registered endpoint does not resolve on either panel. A conformal lower bound is
significantly worse in every block, by up to 0.139 of hit rate. Every pessimistic rule reduces the
share of selected molecules whose scaffold is absent from training — 15 of 15 strategy–signal
combinations on the benchmark, by up to 5.2 points on a 28.4% base. The result holds with a
**native pair**, where point predictions and uncertainty come from the same random forest; there
pessimism is slightly more costly, not less.

![Strategies in both arms](figures/extension/fig_native_arms.png)

*Every strategy against ranking by predicted potency, in the mismatched arm (SVR predictions, forest
variance) and the native arm (both from the same forest), on hit rate and unseen-scaffold share.*

**Ranking by P(Y ≥ t | x) is well calibrated and still does not beat ranking by potency.** Brier
skill 0.26–0.44 over a constant at the training base rate, expected calibration error 0.041–0.066,
and the reliability curve close to the diagonal — yet 0 significant wins and 0 significant losses
against the baseline. It beats every conformal lower bound decisively, which is the comparison the
theory predicts; it does not beat the prediction itself.

![Probability calibration](figures/extension/fig_probability_calibration.png)

*Reliability of both P(Y ≥ 8) estimators on the test partition, native arm, both panels.*

**Public repeated measurements cannot settle the mechanism.** Comparing cliff membership from one
measurement against error from an independent repeat attenuates the ratio by 10.8%
[−1.9%, +22.0%], against the 35–39% that pure selection produces at the observed tie structure.
Published ChEMBL repeats leave 97.2% of cliff labels unchanged and disagree by 0.19 log units
against an implied noise of 0.41–0.49. This is a limit of the available data, measured rather
than asserted.

Every number above is indexed with its source table, its role and whether its construction read a
test label in [`docs/PAPER_RESULTS_PACKAGE.md`](docs/PAPER_RESULTS_PACKAGE.md). Negative and
unresolved results are reported in full in [`docs/CONTRIBUTIONS.md`](docs/CONTRIBUTIONS.md) and
[`docs/EXTENSION_CONTRIBUTIONS.md`](docs/EXTENSION_CONTRIBUTIONS.md).

## Repository Structure

```
src/activity_cliff/        importable package
  common.py                featurisation, partitioning, metrics, conformal quantiles
  cluster_statistics.py    cluster bootstrap over shared-molecule components
  data/                    benchmark acquisition and the whole-dataset audit
  experiments/             model families and the frozen evaluation driver
  analysis/                read-outs, statistical inference, selection theory
  audit/                   independent verification of the stored artefacts
  figures/                 figure generation from stored tables
  extension/               independent panel, selection mechanism, graph arm, screening
vendor/graphcliff/         the authors' released implementation, MIT, unmodified
scripts/                   pipeline stages and the smoke test
tests/                     80 regression tests
data/                      manifest and provenance; CSVs are fetched
results/                   tables grouped by evaluation partition; results/extension/
figures/                   figures keyed to their source tables; figures/extension/
docs/                      protocols, derivations, reports, bibliography
```

Module names match those used throughout the protocols and reports, so any script named in the
documentation can be found by name.

## Installation

Python 3.11 or newer. RDKit is the only awkward dependency, so conda is the simplest route.

```bash
git clone https://github.com/aruzhanimm/activity-cliff-evaluation.git
cd activity-cliff-evaluation
conda env create -f environment.yml && conda activate activity-cliff-evaluation
```

With pip instead:

```bash
python -m venv .venv && source .venv/bin/activate && pip install -e ".[dev]"
```

The graph arm needs `".[graph,dev]"`; nothing else in the reported results requires it, or a GPU.

Verify the installation in a few seconds, on synthetic molecules and without benchmark data:

```bash
python scripts/smoke_test.py && python -m pytest tests/ -q
```

Tests that need stored tables skip when those tables are absent, so this works in a fresh clone.

## Reproduction

**The closed-phase pipeline**, from the benchmark to every table and figure:

```bash
scripts/fetch_benchmark.sh
```

```bash
scripts/run_development.sh
```

```bash
scripts/run_frozen_evaluation.sh
```

```bash
scripts/make_results.sh results_frozen_20261213
```

**The extension**, once the independent panel has been staged locally. Each module documents its
own arguments; `--help` on any of them prints the invocation used here:

```bash
python -m activity_cliff.extension.stage1_readout --help
```

```bash
python -m activity_cliff.extension.screening_simulation --help
```

```bash
python -m activity_cliff.extension.native_uncertainty_screening --help
```

```bash
python -m activity_cliff.extension.extension_figures --help
```

The MTAC panel is fetched from its own deposit at the pinned revision and is not redistributed
here. Every bootstrap uses seed 42, every model seed is explicit, and ties break by stable sort
order, so repeated runs agree exactly. Per-molecule result cells are large and are regenerated
rather than committed; the aggregate tables they produce are in `results/`.

Command-by-command detail is in [`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md).

## Documentation

| Document | Contents |
|---|---|
| [`docs/CONTRIBUTIONS.md`](docs/CONTRIBUTIONS.md) | Closed-phase findings: original work, replications, negative results, limitations |
| [`docs/EXTENSION_CONTRIBUTIONS.md`](docs/EXTENSION_CONTRIBUTIONS.md) | The same four lists for the extension, with the claims that must not be made |
| [`docs/EXTENSION_RESULTS.md`](docs/EXTENSION_RESULTS.md) | Every extension endpoint, including the post-hoc and reviewer-motivated arms |
| [`docs/PAPER_RESULTS_PACKAGE.md`](docs/PAPER_RESULTS_PACKAGE.md) | Index of every quotable number with its source, role and label use |
| [`docs/DERIVATIONS.md`](docs/DERIVATIONS.md) | Every mathematical step, with assumptions stated where used |
| [`docs/PROTOCOLS.md`](docs/PROTOCOLS.md), [`docs/protocols/`](docs/protocols) | The protocol as executed, and the pre-registrations |
| [`docs/DATA_AUDIT_EXTENSION.md`](docs/DATA_AUDIT_EXTENSION.md) | Provenance, licensing and eligibility of the independent panel |
| [`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md) | Environments, data hashes, commands, integrity evidence |
| [`docs/KNOWN_DISCREPANCIES.md`](docs/KNOWN_DISCREPANCIES.md) | Differences between tables reporting the same quantity, each traced to its cause |

**Scope and limitations.** The selection account is a sufficient explanation the metric cannot
distinguish from alternatives, not a demonstrated cause, and the replicate experiment does not
identify its share. The independent panel is external by target identity, not fully disjoint by
chemistry. The cluster bootstrap has 10–12 resampling units. Descriptive statistics of the
MoleculeACE test partition were inspected before two design decisions, and three robustness
analyses were specified after it had been read. The GraphCliff arm's target standardisation was
adopted after a smoke-test result, so that arm is a controlled comparison rather than untouched
confirmation. The screening simulation is retrospective and single-shot, and potency does not
capture selectivity, toxicity or synthesizability. Full lists with evidence:
[`docs/CONTRIBUTIONS.md`](docs/CONTRIBUTIONS.md) §4 and
[`docs/EXTENSION_CONTRIBUTIONS.md`](docs/EXTENSION_CONTRIBUTIONS.md) §4.

## Citation

A manuscript based on this work is in preparation. Please cite the repository using
[`CITATION.cff`](CITATION.cff), together with the benchmarks and the prior work it builds on:

- D. van Tilborg, A. Alenicheva, F. Grisoni. Exposing the limitations of molecular machine
  learning with activity cliffs. *J. Chem. Inf. Model.* **62**(23), 5938–5951, 2022.
  [doi:10.1021/acs.jcim.2c01073](https://doi.org/10.1021/acs.jcim.2c01073)
- M. M. M. Alamri, S. Bhowmick, R. P. Bhole, R. Chikhale, P. R. Kute, M. A. Islam.
  Target-specific benchmarking of potency prediction on activity-cliff compounds across 33 human
  protein targets using inhibition constants. *Int. J. Mol. Sci.* **27**(22), 10230, 2026.
  [doi:10.3390/ijms272210230](https://doi.org/10.3390/ijms272210230)
- K. Harish. Local structure–activity landscape roughness detects the activity-cliff failure mode
  that standard QSAR reliability methods miss. Research Square, 2026 — preprint.
  [doi:10.21203/rs.3.rs-10071162/v1](https://doi.org/10.21203/rs.3.rs-10071162/v1)
- H. Kim, J. Park, J. Choe, S. Baek, H. Hwang, J. Kang. GraphCliff: short-long range gating for
  modeling critical activity changes caused by subtle molecular differences. *KDD '26*,
  11260–11271. [doi:10.1145/3770855.3818898](https://doi.org/10.1145/3770855.3818898)

The full bibliography is in [`docs/references.bib`](docs/references.bib) and
[`docs/references_extension.bib`](docs/references_extension.bib), with preprints marked as such.

## License

Code and documentation are released under the [MIT License](LICENSE).

The MoleculeACE benchmark is MIT licensed and fetched from its own repository; the bioactivity
measurements it curates derive from ChEMBL (CC BY-SA 3.0). **The MTAC deposit declares no licence,
so none of its data files are redistributed here** — the fetch instructions and the pinned commit
are published instead. The vendored GraphCliff implementation under `vendor/graphcliff/` is MIT
licensed by its authors and its `LICENSE` is included unmodified. Published per-target baselines
under `results/external/` come from the GraphCliff and ACANet authors' releases.
