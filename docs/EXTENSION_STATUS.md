# Extension status

Running state, kept current so the work can be resumed after a context loss. Last updated
**2026-12-15**.

## Where things are

| what | where |
|---|---|
| protocol, frozen before any model ran | `docs/protocols/EXTENSION_PROTOCOL.md` |
| data suitability audit | `docs/DATA_AUDIT_EXTENSION.md` |
| manuscript and paper package as they stood before this work | `../backup_pre_extension_20261215/` + `../backup_pre_extension_20261215.sha256` (143 files) |
| remote access helper, durable copy | `~/.activity_cliff_remote/jx2.py` + `server.env`; run with `/opt/anaconda3/bin/python3` |
| extension tree on the server | `/home/jovyan/work/activity_cliff_extension/` — a sibling of the main project so nothing there is disturbed |

The server tree carries its own copies of `common.py`, `experiment.py`, `difficulty_analysis.py`,
`baselines.py`, `cluster_statistics.py`, `graph_models.py`, verified byte-identical to this
repository. The main project's root on the server still holds **stale** copies of `baselines.py`
and `graph_models.py`; the extension does not use them.

## Compute

Remote: 2 × RTX A6000 (49 GB each), 10 cores, 62 GB, 2.1 TB free.

| stage | what runs | where | state |
|---|---|---|---|
| 1 | fingerprint development → fingerprint report → difficulty report, 198 cells each, MTAC panel | 8 CPU shards, `launch_stage1.sh` | **running** |
| 3 | GINE + MPNN, 180 cells, MoleculeACE frozen partitions | 2 GPU shards, `launch_stage3.sh` | **running** |
| 2 | replicate-measurement selection test | local, CPU | code being written |
| 4 | screening simulation | local, reads Stage 1 and the existing frozen cells | code being written |

Resume any run by re-invoking its launch script: every cell is flock-protected, staged, validated
and skipped if already present.

```bash
cd ~/.activity_cliff_remote
/opt/anaconda3/bin/python3 jx2.py sh 'cd /home/jovyan/work/activity_cliff_extension && nohup setsid ./launch_stage1.sh > logs/stage1_master.log 2>&1 < /dev/null &'
```

Progress check:

```bash
/opt/anaconda3/bin/python3 jx2.py sh 'cd /home/jovyan/work/activity_cliff_extension &&
  for d in results_mtac_dev results_mtac results_graph_frozen; do
    echo -n "$d: "; find $d -mindepth 3 -maxdepth 3 -type d 2>/dev/null | wc -l; done'
```

## Decisions and deviations

| date | item |
|---|---|
| 2026-12-15 | `jx.py` appeared dead; the cause was a blackholed Cloudflare address on the websocket path, not the server. `jx2.py` pins a reachable address. The helper and credentials now have a durable copy outside the scratchpad. |
| 2026-12-15 | MTAC strata were first computed with a 5 % molecule-overlap rule, which put 18 eligible targets in a "secondary" bucket for sharing kinase chemistry. Corrected **before any model ran**: the primary stratum is defined by target identity (19 targets), with the structurally disjoint subset (7) kept as a declared robustness check. The first stratification produced no result and was not read. |
| 2026-12-15 | The first Stage 1 launch picked up macOS AppleDouble files (`._X.csv`) as targets and failed on them. All partial cells were deleted, the files removed, and the runner now ignores hidden files. No result from that attempt was read or kept. |
| 2026-12-15 | **The GraphCliff arm standardises the target on the fitting partition.** Their driver trains on MoleculeACE's `y` column (-log10(Ki/nM), near -1.5); this project's convention is pKi (near 7.5), and the regression head starts near zero, so the authors' own learning rate and epoch budget spent most of their steps walking the bias up. **The problem was diagnosed from the smoke cell's test RMSE — 1.49 against GINE's 0.69 — so the decision to standardise is not test-independent, and the arm is not described as such.** Validation RMSE would have been equally diagnostic and was not consulted. Centred and scaled on the **fitting partition only**, the smoke cell gives 0.67. Nothing in the architecture, the loss, the optimiser or the schedule is touched, and the statistics never see validation, calibration or test. Recorded because it is a change to how the authors' code is driven. |
| 2026-12-15 | **Stage 3 restricted to the pre-declared 12-target fallback subset** (`docs/protocols/EXTENSION_PROTOCOL.md` 4.3). At the observed rate -- 13 of 180 cells in 100 minutes with the CPU shared with Stage 1 -- the full grid needed about a day of wall clock that Stage 1 also needed. The subset was fixed from compound count and cliff fraction alone and written to `tables/graph_subset.csv` before any graph cell was read, and the restriction was applied before any graph result was inspected. The 13 cells already computed are kept; those outside the subset are reported as supplementary. |
| 2026-12-15 | Stage 1 re-sequenced so the difficulty family (the primary endpoint) ran on all eight CPU shards before the fingerprint family, instead of sharing cores with it. No cell was recomputed. |
| 2026-12-15 | Six Stage 1 cells could not be computed: `CHEMBL331_Ki` (74 compounds) and `CHEMBL1827_Ki` (94) under splits `common.split_indices` refuses as too small. Both targets are already excluded by the quality criteria. Reported as failures, not worked around; the complete run is 192 cells, not 198. |
| 2026-12-15 | GIN dropped from Stage 3. GINE supersedes it, the development read-out already covers all three architectures on all thirty targets, and the saving pays for the activity-cliff-aware arm. Declared before any Stage 3 cell was inspected. |

## Completed

* Context restored: all core documents, the paper package, the manuscript, the public repository
  layout and the audit constraints.
* Backup of the manuscript and paper package, with checksums.
* Remote access restored and made durable.
* MTAC panel fetched at a pinned commit, audited, staged (33 targets, 43 800 compounds).
* Replicate feasibility sized: 7 676 molecules at the primary independence level.
* Protocol frozen.
* Stage 3 fallback target subset selected from data properties and written
  (`tables/graph_subset.csv`), before any graph cell was read.

## Done since

* **Stage 1** difficulty family complete (192 of 192 possible cells) and read out: E1, E3, E4, E5
  in `docs/EXTENSION_RESULTS.md`. E2 waits on the fingerprint family.
* **Stage 2** complete: the replicate test (28 targets, 4 340 molecules) and the semi-synthetic
  control (30 targets, 3 noise distributions, 2 tie conditions).
* **Stage 4** complete on both panels: 180 cells on MoleculeACE, 114 on the independent panel,
  read out into `tables/screening_endpoints_*.csv`.
* `LITERATURE_UPDATE.md`, `references_extension.bib` (14 entries, every DOI resolved against
  Crossref), `docs/EXTENSION_RESULTS.md`, `docs/EXTENSION_CONTRIBUTIONS.md`, `EXPERIMENT_MANIFEST.csv`,
  seven figures in `figures/`, and a 16-test suite in `tests/` that passes alongside the
  project's own 34.

## All compute finished

Every run completed overnight and the cells were copied back. `EXPERIMENT_MANIFEST.csv` is built
from the artefacts on disk, not from a list kept by hand.

| stage | cells | state |
|---|---|---|
| 1, difficulty family | 192 / 192 possible | complete, read out |
| 1, fingerprint family (E2) | 192 development + 192 reporting | complete, read out |
| 2, replicate test + semi-synthetic control | 28 targets + 30 targets | complete, read out |
| 3, graph models (GINE, MPNN) | 79, of which 72 inside the declared subset | complete, read out |
| 3, GraphCliff on this project's partitions | 72 | complete, read out |
| 4, screening, both panels | 180 + 114 | complete, read out |

Six Stage 1 cells are impossible and are reported as failures (`CHEMBL331_Ki`, `CHEMBL1827_Ki`,
splits too small); both targets are excluded on quality anyway.

## Review pass, 2026-12-15

A read of the saved tables against the documents found seven reporting errors. All are corrected in
place and the corrections are named where they occur; **no experiment was re-run and no model was
refitted**, because every correction came out of artefacts already on disk.

| # | what was wrong | what it is now |
|---|---|---|
| 1 | Stage 4's headline counted the **secondary** active definition (train quantile 90) and reported its 1-better / 38-worse tally as if it covered everything | the pre-registered definition is **pKi ≥ 8**, which gives **2 better / 34 worse**; both definitions are tabulated and labelled |
| 2 | the 80-comparison grid was presented as one corrected family, and the primary endpoint was not distinguished from it | the primary cell is named (official, pKi ≥ 8, ensemble variance, strategy 3 − 2) and **does not resolve**; the grid is labelled exploratory, 20 Holm families of four per panel |
| 3 | E3 pooled 32 targets; the −0.0031 residual was called an aggregate agreement | reported per stratum: the pooled figure is a **cancellation** (+0.115 shared, −0.111 disjoint); the primary stratum gives +0.0086 with a 0.213 mean absolute residual. New table `mtac_theory_by_stratum.csv` |
| 4 | E3's correlation was compared Spearman-to-Pearson with MoleculeACE's 0.761 | both forms on both datasets: Pearson **0.761 → 0.114**, Spearman 0.396 → 0.274. The closed phase's own 0.761 is carried by one outlier |
| 5 | "matched-size" was used for the leakage-free prospective sizing | the two conditions are separated everywhere: `nontest_restricted` (prospective, the declared endpoint, +0.1693 / +0.2316) and `cliff_observed` (strictly matched, uses a test label, +0.1744 / +0.2256). They disagree on resolution for the 7-target robustness subset, and that is reported |
| 6 | the novel-scaffold harm counts mixed in scaffold-protocol cells | the metric is **degenerate on the scaffold protocol** (baseline exactly 1.0, every delta exactly 0) and those cells are excluded; the claim is official-protocol only |
| 7 | Stage 4 said no candidate pool was degenerate, so the pre-registered exclusion never fired | it fired on the independent panel: **2 of 19 targets** under each active definition. The surviving count differs by block: pKi ≥ 8 gives 17 on both protocols, the train quantile 17 on official and **18** on scaffold (`screening_degenerate_pools_mtac.csv`) |

## Second review pass, 2026-12-15

Five further corrections, all from saved artefacts. No model was trained, no architecture or
dataset added.

| # | what was wrong | what it is now |
|---|---|---|
| 8 | the conformal lower bound was said to **over-cover**, read as a calibration defect | it is the lower edge of a **two-sided** 90 % interval (q̂ taken on absolute normalised residuals), so a ~95 % one-sided bound under symmetry is exactly what the construction gives. Not a defect — a **specification error in the strategy**, now corrected post hoc |
| 9 | "the optimistic rule is nowhere significantly worse / has a non-negative mean" | **it is not uniformly safe**: significantly worse in 3 exploratory Precision@K cells against 2 better, and its mean over five signals is negative in two of four panel×definition blocks. Only the primary-signal statement holds uniformly on the panel |
| 10 | Stage 3 G2 was called a **matched-size** comparison | it uses `frac_restricted` — **prospective, leakage-free sizing**, the same rule as E1. The strictly matched `cliff_observed` count was never computed for the graph families |
| 11 | MTAC Stage 4 counts were quoted as 17 targets throughout | **18** under train_quantile90 on scaffold; the count is now given per block |
| 12 | the Stage 1 Holm family was called "of five" on both protocols | **four** on scaffold — E3 solves the closed form on the official partitions only, so the correction there is weaker |

**New in this pass** (`docs/protocols/EXTENSION_PROTOCOL.md` §5.8 declares both post-hoc analyses):

* `scripts/signed_conformal_sensitivity.py` → `tables/signed_conformal_{per_cell,endpoints}_*.csv`
  — the correctly specified one-sided 90 % bound from **signed** nonconformity scores. The
  calibration partition's scores are not saved, so they were recomputed from the same data, the
  same partitions and the **stored** `svr_C`, behind three reproduction gates. **180 of 180 and
  114 of 114 cells reproduced their frozen predictions, σ̂ and `conformal_q` to 1e-8.**
  Result: the hit-rate loss shrinks by 26–39 % and stays significant in 16 of 20 cells; the
  novel-scaffold loss is **not** recovered at all.
* `figures/fig_conformal_sensitivity.{pdf,png}` — the comparison, captioned post hoc.

Two further things were checked and tightened rather than corrected: the protocol's calibration
paragraph described the isotonic fit on the wrong partition (the **code was right** — isotonic on
validation, conformal quantile on calibration — and the text now matches it), and σ̂ is now
described as an error scale in pKi units rather than a standard deviation, with the evidence in a
new table.

**New in this pass, from saved predictions only:**

* `scripts/uncertainty_calibration.py` → `tables/screening_sigma_calibration_{moleculeace,mtac}.csv`
  — empirical coverage of the conformal bound (0.94–0.96 against nominal 0.90), ±1 σ̂ and ±2 σ̂
  shares, the half-normal scale ratio, and Spearman(σ̂, |e|) = 0.14–0.28.
* `tables/mtac_theory_by_stratum.csv` — E3 per stratum, both correlation forms.
* `tables/mtac_stage1_families.csv` — the declared Stage 1 family (five endpoints on official,
  four on scaffold, where E3 does not exist), Holm-corrected within
  protocol. **E1 survives at p_Holm = 0.0402 on official and < 0.0001 on scaffold.**

## Reviewer-motivated extension, 2026-12-15

Two scientific objections to the finished manuscript, answered. **Pre-registered in
`docs/protocols/REVIEWER_EXTENSION_PROTOCOL.md` before any of the new numbers was computed**, and labelled
`reviewer` everywhere, never as a planned endpoint. No model was trained with new settings, no
dataset or architecture was added; 294 cells were recomputed from the same data, the same
partitions and the **stored** hyperparameters, and **180/180 and 114/114 reproduced their frozen
SVR predictions, RF predictions and σ̂ to 1e-8**.

| objection | answer |
|---|---|
| the Stage 4 pair is not native — SVR predictions with RF uncertainty | **The conclusion survives.** With point predictions and uncertainty from the same forest, the penalty gives +0.0001 and −0.0016 at the primary cell, neither resolving, and both conformal bounds stay significantly negative. Pessimism is **more** costly natively, not less (−0.089 against −0.076 for the two-sided edge). One qualification is new: the optimistic rule's two significant wins **do not survive** the change, so it is pairing-dependent as well as signal-dependent |
| nothing ranks by P(Y ≥ t), which §IV argues for | **Tested, and the argument is half right.** The probabilities are good — Brier skill 0.26–0.44 over a training-rate constant, ECE 0.041–0.066, reliability an order of magnitude below resolution — and ranking by them beats both conformal bounds decisively. It does **not** beat ranking by ŷ: 0 significant wins and 0 significant losses natively. It also costs −0.029 of unseen-scaffold share |

**Also found and fixed in this pass:**

| # | what was wrong | what it is now |
|---|---|---|
| 13 | the manuscript's graph table prints 0.8008 as "Tanimoto SVR" | that is `Global-selected`, a **selection rule** over SVR / RF / ET. The Tanimoto SVR is **0.7961**. `model_comparison_12_targets.csv` gives one row per predictor with a `kind` column; G3 is unaffected and slightly strengthened |
| 14 | two preprint citations printed without identifiers | IEEEtran renders `eprint` for `@misc` but not `@article`; Hu et al. is now `@misc` (arXiv:2605.17265) and Harish carries `rs-10071162/v1` visibly |
| 15 | the manuscript asserted empirical coverage near 90 % for the signed bound with no artefact behind it | measured: **0.895–0.909**. True, and now in `screening_sigma_calibration_*.csv` |

**Checked and found sound:** the point estimate and the cluster bootstrap share an estimand. For
all 36 Stage 1 and Stage 4 endpoints the bootstrap median lies within **1.8 % of the interval
width** of the point estimate (`estimand_check.csv`). The asymmetry of some intervals is skewness
at ten clusters, not a second estimand, and **no interval was recomputed**.

**New artefacts:** `native_screening_{per_cell,absolute,endpoints}_*.csv`,
`native_probability_{quality,curve}_*.csv`, `model_comparison_12_targets.csv`,
`estimand_check.csv`; figures `fig_potency`, `fig_budget`, `fig_native_arms`,
`fig_probability_calibration`; and `the release staging area `, a staging area built by a
script that enforces the distribution rules rather than trusting them.

## Research stage: closed

**Closed 2026-12-15.** All four stages are read out, both review passes are applied, both
post-hoc analyses are declared and run, and `docs/PAPER_RESULTS_PACKAGE.md` indexes every number the
manuscript may quote with its source table, its role and its label use. 66 tests pass. The
manifest lists 20 entries with none incomplete. Nothing further is planned on the experimental
side; the next work is the manuscript, which the user has deferred to a separate pass.

## Not done

**ACANet was not retrained** on this project's partitions; it still enters only through its
released per-target results under its own protocol, as in the closed phase. The user has
confirmed (2026-12-15) that it need not be trained, so this arm is closed as a declared
limitation rather than pending work. Only GraphCliff was brought across, in
`scripts/graphcliff_bridge.py`, with its source vendored unmodified under MIT in
`vendor/graphcliff/`.

## Next

1. Writing the manuscript, which the user has deferred to a separate pass;
   `docs/EXTENSION_CONTRIBUTIONS.md` §6 carries the recommended concept, and its central distinction is
   the difference between predicting error and choosing molecules.
2. Before any public release: the MTAC files under `data/mtac_raw/` and `data/mtac_panel/` must
   stay out of the repository — that deposit carries no licence. The vendored GraphCliff source
   **may** be released: it is MIT and its `LICENSE` travels with it.
