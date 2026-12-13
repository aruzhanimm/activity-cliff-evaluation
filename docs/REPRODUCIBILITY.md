# Reproducibility

Everything a reader, a reviewer or a future maintainer needs to regenerate the numbers in this
package, plus the evidence that the artefacts behind them are complete, uniform and correctly
joined.

---

## 1. Software environments

Two environments were used. The frozen evaluation and every number in this package's tables come
from the **pinned** one; the **audit** environment is the one the local analysis and figure code
ran in, and the audit reproduced the pinned environment's outputs byte for byte where they
overlap.

| | pinned (frozen evaluation, Linux x86-64) | audit / figures (macOS arm64) |
|---|---|---|
| Python | 3.13.14 | 3.12 |
| RDKit | 2026.09.3 | 2026.09.3 |
| scikit-learn | **1.9.0** | 1.10.0 |
| NumPy | 2.5.5 | 2.5.5 |
| pandas | 3.0.5 | 2.3.3 |
| SciPy | 1.17.1 | 1.18.1 |
| rapidfuzz | 3.14.5 | 3.14.7 |
| matplotlib | — | 3.11.2 |

**All 540 frozen cells declare exactly one environment** — `rdkit 2026.09.3`,
`scikit-learn 1.9.0`, `python 3.13.14` — verified across every stored audit file, not asserted
(§4). The scikit-learn difference between the two environments is not cosmetic and was the cause
of one recorded defect: eight cells computed under 1.10.0 were recomputed under 1.9.0, moving the
cliff/non-cliff ratio by at most **0.0197** in any single cell with a mean signed shift of
**−0.0002**, against a seed-to-seed spread of 0.085 (`docs/reports/RESEARCH_HISTORY.md` H21).

The complete audit of the data reproduces **bit-identically** on macOS/arm64 (Python 3.12,
NumPy 1.26, pandas 2.2, scikit-learn 1.10) and Linux/x86-64 (Python 3.13, NumPy 2.5, pandas 3.0,
scikit-learn 1.9). The test suite — **34 tests** — passes on both.

**Hardware.** The frozen evaluation ran on a 10-core, 62 GB Linux host with 2× NVIDIA RTX A6000
(GPUs used only by the withdrawn graph family). CPU families were run as `flock`-protected shards
with `OMP_NUM_THREADS=1`. Nothing in the reportable results needs a GPU.

---

## 2. Data provenance

| item | value |
|---|---|
| repository | `github.com/molML/MoleculeACE`, MIT |
| revision | `7e6de0bd2968c56589c580f2a397f01c531ede26`, 2025-02-15 |
| archive SHA-256 | `3112ecd7dd6278a6b1bcdc5d46552f10c84cf65fd55d10bf8d99bb886e582443` |
| subpath | `MoleculeACE/Data/benchmark_data` |
| files | 30 target CSVs + metadata, each hashed in `data/manifest.json` |
| scale | 30 targets, 48 714 molecules, 23 `Kᵢ` + 7 `EC₅₀` |

Per-file SHA-256 hashes are in `data/manifest.json` and in `audit/audit_environment.json`. They
are re-verified at the start of every run and at the start of every frozen cell; **540 of 540
cells carry a data hash equal to the hash of the file on disk now**.

External data: ten ADMET sets in `external/admet/` (four usable), and an ENPP2 set in
`external/casp16/` from Zenodo 16762332, deduplicated against every benchmark molecule by
standardised fragment-parent connectivity.

---

## 3. Commands

Run from the repository root with `src` on `PYTHONPATH` (or the package installed).
`<FROZEN>` is the frozen results directory, `results_frozen_20261213` by default, and
`python` is the pinned interpreter. `scripts/` wraps these stages; the individual
commands are listed here so that any one of them can be run on its own.

```bash
# 0. data and tests                                     [scripts/fetch_benchmark.sh]
python -m activity_cliff.data.fetch_data --data data    # verifies the archive and file hashes
python -m pytest tests/ -q                              # 34 tests
python scripts/smoke_test.py                            # synthetic end-to-end check

# 1. data audit, collision taxonomy, representation floors (whole dataset, descriptive)
python -m activity_cliff.data.audit_data --data data --out audit
python -m activity_cliff.analysis.representation_analysis
#                                                       [scripts/run_development.sh runs 1 and 2]

# 2. development runs (never featurise the test partition)
python -m activity_cliff.experiments.experiment          --development --out results_dev
python -m activity_cliff.experiments.baselines           --development --out results_baselines_dev
python -m activity_cliff.experiments.difficulty_analysis --development --out results_difficulty_dev_v2

# 3. frozen test evaluation: restartable, validated on write, one cell per lock
#                                                       [scripts/run_frozen_evaluation.sh]
R="python -m activity_cliff.experiments.run_frozen"
$R fingerprint 0 2 &  $R fingerprint 1 2 &
$R difficulty  0 2 &  $R difficulty  1 2 &
for s in 0 1 2 3; do $R baselines $s 4 & done; wait
python scripts/sweep_missing_cells.py --frozen <FROZEN>  # closes any interrupted shard

# 4. read-outs (these produce every table under results/)
#                                                       [scripts/make_results.sh runs 4 to 6]
python -m activity_cliff.analysis.frozen_summary --frozen <FROZEN> --out report
python -m activity_cliff.analysis.ndse_analysis  --frozen <FROZEN> --data data --out report
for p in official scaffold; do
  python -m activity_cliff.analysis.frontier_analysis \
      --predictions "<FROZEN>/fingerprint/*/*/*/predictions.csv" --protocol $p --out report
done
python -m activity_cliff.analysis.external_ndse_readout \
    --results results_external_admet --data external/admet

# 5. the final independent audit
python -m activity_cliff.audit.audit_cliff_label_leakage --frozen <FROZEN> --data data
python -m activity_cliff.audit.audit_join_integrity      --frozen <FROZEN> --data data
python -m activity_cliff.audit.audit_artifact_uniformity --frozen <FROZEN> --data data
python -m activity_cliff.audit.audit_ndse_signals        --frozen <FROZEN>
python -m activity_cliff.audit.audit_ndse_predictors     --frozen <FROZEN>
python -m activity_cliff.audit.audit_ndse_monotonicity   --frozen <FROZEN> \
    --out audit/final_independent
python -m activity_cliff.audit.audit_h21_recheck \
    --quarantine quarantine_pilot_sklearn1100 --frozen <FROZEN>

# 6. figures
python -m activity_cliff.figures.frozen_figures --tables report --out report
python -m activity_cliff.figures.paper_figures  --audit audit/final_independent --out report
```

`src/activity_cliff/analysis/ndse_analysis.py` and `src/activity_cliff/audit/audit_ndse_predictors.py` read
`results/audit/nontest_cliff_fraction.csv`, so `src/activity_cliff/audit/audit_cliff_label_leakage.py` must run
before them. Everything else is order-free.

**Determinism.** Every bootstrap uses seed 42 with `numpy.random.default_rng`. Every model seed is
explicit. `neighbors()` sorts with `kind="stable"` so exact similarity ties resolve reproducibly.
Subset selection breaks ties by stable sort order. No step reads a clock or an unseeded RNG.

---

## 4. Integrity of the artefacts behind this package

Re-derived from the stored artefacts during the final audit, not taken from any document.

| check | script | result |
|---|---|---|
| completeness, one environment, no reused cell, cross-family partition sizes | `src/activity_cliff/audit/audit_artifact_uniformity.py` | **540/540 cells**; 1 distinct environment; 540/540 data hashes match; 540/540 production non-fast cells of the expected shape; **0** reused pilot artefacts; **0** size disagreements |
| every molecule correspondence, by chemical identity | `src/activity_cliff/audit/audit_join_integrity.py` | **180/180 cells** pass all seven checks; **0** positional mismatches |
| the published cliff rule, rebuilt from structures | `src/activity_cliff/audit/audit_cliff_label_leakage.py` | **0.99991** agreement, 5 mismatching molecules in 48 714 |
| the measured effect of the scikit-learn version change | `audit_h21_recheck.py` | reproduces: max 0.01970, mean signed −0.00024, splits identical |
| the external ADMET read-out against its published table | `src/activity_cliff/analysis/external_ndse_readout.py` | reproduces at `rtol = 1e-9` on all four datasets |

**On the joins.** An earlier pass had aligned the benchmark CSV to a cell's `split.csv` by row
position, justified only by equal table length and an equal `split` column. That is not a proof.
The audit re-canonicalised every SMILES with the identical RDKit call used by `common.load_target`
— `MolToSmiles(m, isomericSmiles=True)`, so **stereochemistry is retained** and `load_target`
already refuses a target whose canonical structures are not unique — and compared element by
element. The positional alignment is correct, and the discrepancy the earlier pass saw is real
but harmless: **1 804 of 48 714** raw SMILES strings differ from their canonical form, in 162 of
180 cells, while row order is identical. Cross-family joins now use the canonical structure as
the key and additionally assert that the two families' cliff flags agree per molecule.

---

## 5. Where every artefact lives

| what | where |
|---|---|
| frozen test cells, 540 | `results_frozen_20261213/<family>/<target>/<protocol>/<seed>/` — about 460 MB, regenerated by `scripts/run_frozen_evaluation.sh`, not committed |
| development runs | `results_dev/`, `results_baselines_dev/`, `results_graph_dev/`, `results_difficulty_dev_v2/` |
| data audit, floors, collision taxonomy | `audit/` |
| final independent audit outputs | `audit/final_independent/` |
| published tables and figures | `report/` |
| superseded artefacts, kept | `report/superseded_2026-12-13/` |
| this package | `paper_package/` |

Within a frozen cell: `audit.json` (full provenance: data hash, seed, protocol, partition sizes,
library versions, selected hyperparameters, timings), `split.csv` (canonical structure, scaffold,
official split, assigned role — **one row per dataset molecule, in dataset order**),
`metrics.csv`, `predictions.csv` (per molecule, per method, per interval). Difficulty cells add
`per_molecule.csv` with 21 signals.

---

## 6. Known limits on reproducibility

1. **The ENPP2 external arm's artefacts are local only** and were not re-derived during the audit.
2. **The graph family has no frozen test read-out** (8 of 180 cells, deliberately withdrawn).
3. **One read-out had no saved code and was rewritten.** `report/table_ndse_external_admet.csv`
   was produced by a script that was never committed; `src/activity_cliff/analysis/external_ndse_readout.py` regenerates it
   from the stored per-molecule artefacts and asserts agreement at `rtol = 1e-9`. The original
   table is retained under `report/superseded_2026-12-13/`.
4. **A stale-code hazard was found and removed.** On the compute host, the project root held
   older copies of `src/activity_cliff/cluster_statistics.py` and
   `src/activity_cliff/experiments/experiment.py` than the working directory the frozen run
   actually imported from. No result was affected — the copies the run used match this
   repository byte for byte — but the two locations were synchronised and the superseded
   tables moved aside.
5. **The pinned environment is not containerised.** `requirements-lock.txt` records versions; there
   is no Dockerfile or `conda-lock`. Rebuilding from the version table above is the reproduction
   path.
6. **Prior test exposure cannot be undone.** Two pivotal research decisions were made after
   looking at test-partition descriptive statistics (`docs/reports/LEAKAGE_AUDIT.md` §C), and the audit's
   own robustness analyses were specified after the test partition had been read many times. Both
   are declared wherever the affected numbers appear.
