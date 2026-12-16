# Data audit for the extension study

Written 2026-12-15, **before any model was fitted on these data and before any error was
computed**. It settles provenance, licensing, overlap with the original benchmark, unit and
transform consistency, and which targets are eligible. The inclusion criteria were written into
`src/activity_cliff/extension/audit_independent_data.py` and executed once; they are properties
of the data, never of an effect.

Reproduce with the commands below, where `$MTAC_RAW` is the MTAC deposit as fetched at its
pinned commit and `$MTAC_PANEL` the panel staged from it; neither is redistributed here (§1.5).

```bash
python -m activity_cliff.extension.audit_independent_data \
    --mtac "$MTAC_RAW/Data" --bench data --out results/extension
python -m activity_cliff.extension.audit_replicate_feasibility \
    --cache analysis/chembl_cache --bench data --out results/extension
python -m activity_cliff.extension.stage_mtac_panel \
    --mtac "$MTAC_RAW/Data" --out "$MTAC_PANEL" \
    --tables results/extension
```

---

## 1. Source A — the MTAC independent potency panel

### 1.1 Provenance

| field | value |
|---|---|
| paper | Alamri, Bhowmick, Bhole, Chikhale, Kute, Islam, *Target-Specific Benchmarking of Potency Prediction on Activity-Cliff Compounds Across 33 Human Protein Targets Using Inhibition Constants*, **Int. J. Mol. Sci. 2026, 27(22), 10230** |
| DOI | `10.3390/ijms272210230` (resolves; redirects to `mdpi.com/1422-0067/27/22/10230`) |
| paper licence | CC BY, © 2026 by the authors (version number not printed on the page read) |
| data deposit | `github.com/Mohammed0700/MTAC-Activity-Cliffs`, named verbatim in the Data Availability Statement |
| commit pinned here | `d7e6ddcbe71ce5ef01b3c00a50056eff91454636`, 2026-11-08T18:27:51Z, branch `main` |
| upstream sources | ChEMBL release **37** for 30 targets; **BindingDB** for 3 (5-HT7 receptor, acetylcholinesterase, Bcl-2); both accessed 2026-10-15 per the deposit |
| endpoint | inhibition constant **Ki only**; no IC50 or EC50 enters |
| curation | MoleculeACE **v3.0.0**; relation `=` only, units nM only, *Homo sapiens* only, censored values dropped, multi-component SMILES dropped, ChEMBL validity warnings dropped, replicates pooled per compound with Dixon's Q-test (α = 0.05) and removal above a 10 nM replicate SD |

### 1.2 Licensing — the one blocking constraint

> **The deposit carries no licence.** The GitHub API returns `"license": null` and the tree
> contains no `LICENSE` file at the pinned commit.

Consequences, and they are not negotiable:

1. The files are used here **for analysis only**. They are kept outside the repository, in the
   fetched deposit (`$MTAC_RAW`) and the panel staged from it (`$MTAC_PANEL`), and are
   **excluded from any public release** of this project.
2. The public repository may carry the **fetch script and the pinned commit hash**, never the
   files. This matches how the project already handles the MoleculeACE CSVs.
3. Derived aggregates — per-target RMSE, counts, intervals — are our own measurements and are
   publishable; per-molecule tables containing the deposit's structures and activities are not
   redistributed.
4. The underlying primary data are ChEMBL (CC BY-SA 3.0) and BindingDB (CC BY 3.0). A reader can
   rebuild the panel from the deposit's own notebooks. Nothing here depends on redistribution.

The paper itself is CC BY, so its text, tables and numbers may be quoted with attribution; that
is separate from the deposit's silence on licensing.

### 1.3 Integrity, 33 of 33 targets (`tables/mtac_data_audit.csv`)

| check | result |
|---|---|
| total curated records | **43 800** — matches the paper's stated 43 800 exactly |
| unparsable SMILES | 0 |
| multi-component SMILES | 0 |
| non-positive or missing activity | 0 |
| duplicate canonical (isomeric) structures within a target | 0 |
| train/test molecule overlap within a target | 0 |
| split labels | exactly `{train, test}` in all 33 files |
| test share | 20.0 % to 22.3 %, as stated |
| stated transform `y = -log10(Ki/nM)` | holds to **8.9 × 10⁻¹⁶** |
| manuscript convention `pKi = y + 9` | holds to **1.8 × 10⁻¹⁵** |

**Unit and transform consistency is therefore exact**, and the panel's `y` column differs from
this project's `y_p` by precisely the constant 9. `common.load_target` recomputes `y_p` from
`exp_mean [nM]` itself, so no conversion is applied anywhere in the analysis.

### 1.4 The deposited cliff labels reproduce from the structures

The published `cliff_mol` column was recomputed from the SMILES and concentrations alone, under
the benchmark's own three-channel rule — ECFP4 Tanimoto ≥ 0.90 on 1024 unchiral bits, the same on
`MakeScaffoldGeneric` frameworks, and length-normalised Levenshtein similarity ≥ 0.90 on the
canonical SMILES, combined by logical OR, intersected with a potency fold change > 10.

> **Agreement is 1.0000 on every one of the 33 targets; 0 mismatching molecules in 43 800.**

This is a stronger reproduction than the project obtained on MoleculeACE itself (0.9999, five
mismatches in 48 714) and it confirms, independently of the authors, that the panel's labels are
exactly what the stated rule produces. It is reported as a service measurement, not as a finding
about cliffs.

### 1.5 Overlap with MoleculeACE — the decisive audit

Three kinds of overlap were measured, each answering a different objection.

**Target identity.** Six MTAC targets carry a ChEMBL identifier that is also among the thirty
MoleculeACE targets: `CHEMBL204` (thrombin), `CHEMBL214` (5-HT1A), `CHEMBL233` (µ-opioid),
`CHEMBL262` (GSK-3β), `CHEMBL1862` (ABL1), `CHEMBL4792` (orexin R2). The paper reports the same
six.

**Measurement identity on those six targets** (`tables/mtac_shared_molecule_pairs.csv`). Of
12 252 molecule–target measurements present in both panels, **99.71 % are bit-identical** (mean
absolute difference 2.9 × 10⁻⁴ log units; the standard deviation of the signed difference is
0.011). ChEMBL 37 and the 2022 MoleculeACE release are, for these compounds, the same numbers.

> Therefore the six shared targets are **not** an external validation. A result obtained on them
> is a re-export of measurements this project has already analysed. They are reported as a
> separate stratum and never pooled with the primary one.
>
> This also closes a tempting shortcut: the two curations cannot serve as independent replicate
> measurements for the selection test in Stage 2, because they are copies.

**Structural overlap on the other 27 targets.** Matching by fragment-parent connectivity —
largest covalent fragment, stereochemistry dropped, canonical SMILES — the share of a target's
molecules that also appear *somewhere* in MoleculeACE ranges from **0.0 % to 94.6 %**
(`tables/mtac_overlap_molecules.csv`). Kinase inhibitors are promiscuous and are assayed against
many kinases, so a target new to this project can still be built from chemistry the project has
seen. Nine targets are at or below 1.6 %; seven of those pass the quality criteria.

A shared *structure* against a *different* target is a different measurement with a different
label, and every model here is trained from scratch on the panel's own training partition, so it
is not label leakage. What it limits is the claim of chemical-space independence, and it is
reported as a graded covariate rather than hidden.

**ChEMBL document identity** (`tables/mtac_overlap_documents.csv`). For the six shared targets,
100 % of the panel's documents are already in this project's ChEMBL cache. Elsewhere the share
runs from 0 % (the three BindingDB targets, and aromatase and MDM2, which have no document in the
cache) to 83.6 % (`CHEMBL217`). Carbonic anhydrase 1 draws on 562 documents of which **one**
appears in the cache.

### 1.6 Eligibility and strata (`tables/mtac_eligibility.csv`)

Quality criteria, fixed in code before any error was computed: ≥ 150 compounds, ≥ 40 test
compounds, ≥ 10 test cliff compounds, ≥ 10 test non-cliff compounds, cliff share ≤ 0.80, no
parsing or activity defects, no train/test molecule overlap, cliff-label reproduction ≥ 0.98.

| stratum | n targets | compounds | test | test cliff | what it is |
|---|---|---|---|---|---|
| **`primary_new_target`** | **19** | 26 973 | 5 433 | 1 959 | ChEMBL target identifier new to this project, quality criteria met. The primary endpoint. |
| `secondary_shared_target` | 6 | 15 415 | 3 094 | 1 286 | one of the six shared targets. Reported separately as a reproduction. |
| `excluded` | 8 | 1 412 | 298 | 41 | quality criteria failed, all for small samples: `CHEMBL1827` PDE5, `CHEMBL299` PKCα, `CHEMBL331` CDK4, `CHEMBL2276` JNK1, `CHEMBL2695` FAK1, `CHEMBL3587` MEK1, `CHEMBL4040` ERK2, `CHEMBL4816` AKT3 |

Within the primary stratum, the seven targets whose **test** structures are essentially absent
from MoleculeACE (≤ 2 %) form a pre-declared strict robustness subset: acetylcholinesterase,
Bcl-2, `CHEMBL1907601` CDK4/cyclin D1, `CHEMBL1978` aromatase, `CHEMBL261` carbonic anhydrase 1,
`CHEMBL4072` cathepsin B, `CHEMBL5023` MDM2.

Every excluded target fails for sample size alone. **No target is excluded for anything measured
after a model was run, and none can be: no model has been run on these data.** The exclusions
remove 1 412 compounds (3.2 % of the panel) and 298 test compounds, 41 of them cliff compounds.

### 1.7 Target dependence inside the panel (`tables/mtac_cross_target_overlap.csv`)

154 of 528 target pairs share at least one molecule; the largest is 5-HT1A / D2 dopamine at 1 346
molecules, 32.8 % of the smaller set. At the project's 0.10 threshold the 33 targets form **15
clusters**, one of which holds 16 kinase targets. Across-target intervals therefore use the same
size-weighted cluster bootstrap as the main study, over clusters recomputed for this panel. The
kinase cluster means the effective sample size of the primary stratum is far below 19 and the
intervals must show it.

---

## 2. Source B — ChEMBL repeated measurements, for the selection test

`analysis/chembl_cache/` holds 30 per-target activity exports (molecule, document, assay,
pChEMBL, relation, units, value) retrieved 2026-12-12/13 from the ChEMBL web service for the
thirty MoleculeACE targets. The feasibility question is how much *genuinely independent* repeated
measurement survives (`tables/replicate_feasibility_per_target.csv`).

| independence level | molecules |
|---|---|
| L0 — two or more measurements | 12 991 |
| L1 — from two or more distinct documents | 7 676 |
| L2 — and from two or more distinct assays | 7 676 |
| L3 — and at least one non-identical pair | 2 598 |
| L4 — within-document medians first, then ties removed | **2 492** (47 464 pairs) |

25 of 30 targets reach 30 or more L4 molecules; 8 reach 100 or more. The earlier finding stands:
roughly two thirds of cross-document pairs are bit-identical, which is one measurement deposited
repeatedly rather than a replicate.

**This settles the design of Stage 2 and it does so before the test is run.** Conditioning on
non-identity (L3/L4) selects on the very difference the test measures, so L4 cannot be the
primary sample. The primary sample is **L2, unconditioned**, with each molecule's documents split
at random into two halves and each half reduced to its median — a split on provenance, never on
values. Ties then attenuate the contrast toward zero, which makes the primary estimate
conservative, and the tie share is reported with it. L4 is a sensitivity analysis whose selection
bias is stated wherever it appears.

Mapping these ChEMBL molecule identifiers onto benchmark structures needs canonical SMILES, which
the cache does not carry; they will be fetched for the L2 identifiers only and the mapping audited
by fragment-parent connectivity before any contrast is computed.

---

## 3. What this audit does not establish

1. It does not show that the MTAC panel is free of the curation choices that shape MoleculeACE —
   both use MoleculeACE v3.0.0 and the same cliff rule, so the *formalism* is shared even where
   the measurements are not. A finding that survives here is robust to the data, not to the
   definition.
2. It does not verify the panel's upstream extraction. The deposit's notebooks were read, not
   re-executed; ChEMBL 37 was not re-queried.
3. It does not audit the three BindingDB targets' provenance beyond the deposit's own statement,
   because their files carry no document identifiers.
4. The deposit contains internal inconsistencies that do not touch the data used here but are
   recorded for honesty: a commit titled `Delete Results/Analyses` whose tree still carries
   `Results/analyses/`; `CHEMBL1827_predictions.csv` byte-identical to `CHEMBL203_predictions.csv`;
   prediction files for `CHEMBL3122` and `CHEMBL5145`, which are not among the 33 panel targets;
   and the tenfold rule written as "tenfold or greater" in one section and "more than tenfold" in
   another. Only `Data/*_prepared.csv` is consumed here, and its labels reproduce exactly from the
   stated rule.
