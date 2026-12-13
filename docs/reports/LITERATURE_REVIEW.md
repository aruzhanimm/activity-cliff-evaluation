# Literature review

Each entry records methodology, results, the stated contribution, the overlap with
our work, and what remains distinct. Full texts were read where accessible; where
only part of a text could be retrieved, that is stated, and nothing is reported
from memory. Numbers in quotation marks are the sources' own.

Access notes: two items could not be read. *Nat. Commun.* 17 (2026) is behind an
authentication redirect, and *Bioorg. Chem.* 181:110406 returns only a redirect
placeholder; both are described from Crossref metadata alone and are marked
accordingly. For several open-access items the retrieval tool returned the first
~40 000 characters verbatim and the remainder only as a generated summary; where a
number comes from the summary rather than the verbatim text it is flagged as
unverified.

---

## 1. The benchmark itself

### van Tilborg, Alenicheva & Grisoni (2022) — MoleculeACE
*J. Chem. Inf. Model.* 62(23):5938–5951. doi:10.1021/acs.jcim.2c01073. PMC9749029.
Open access. Full text read (verbatim through the deep-learning section).

**Methodology.** 30 ChEMBL v29 targets, 48 707 molecules (35 632 unique), Ki or
EC50. A pair is "highly similar" when any one of three measures exceeds 0.90:
Tanimoto on ECFP, Tanimoto on ECFP of atomic scaffolds, or Levenshtein similarity
of SMILES — a deliberately "soft" consensus. A pair is a cliff when potencies
differ at least tenfold. **"Compounds that formed at least one activity cliff pair
were labeled as 'activity cliff compounds'"**, so the label is per molecule and is
assigned before splitting, pooling train and test. Splits: spectral clustering on
ECFP, then 80/20 per cluster, stratified on the cliff label. Matched molecular
pairs were tested and rejected because they "almost doubled the number of cliff
compounds". 16 traditional combinations (KNN, RF, GBM, SVR × ECFP, MACCS, WHIM,
physicochemical) plus MPNN, GCN, GAT, AFP, CNN, LSTM, ChemBERTa.

**Results.** Traditional ML: RMSE_cliff "ranging from 0.62 to 1.60 log units",
RMSE "0.41 to 1.35". ECFP gave the lowest average error; binary fingerprints beat
non-binary descriptors. SVM+ECFP best on average, with "no statistical difference
between SVM, GBM, or RF coupled with ECFPs". Overall RMSE and RMSE_cliff correlate
at r = 0.81; for SVM+ECFP the mean gap is only **0.094 log units**, up to 0.39 on
JAK1, and across methods up to 0.54. Descriptor methods generally beat deep
learning.

**Contribution.** The benchmark, the cliff-specific metric, and the finding that
classical descriptors outperform deep models on cliffs.

**Overlap with us.** This is our data and our primary metric. We reproduce its
cliff labels at 0.9999 agreement and confirm its error levels.

**What is distinct.** The paper does not examine that the cliff label is derived
from the label being predicted, and does not discuss lower bounds on achievable
error; experimental noise is raised only as a possibility. Notably the authors
observe that the ECFP advantage is "somewhat surprising" because ECFP also defines
cliffs, which "was expected to introduce an unfavorable bias" — they notice the
definition/representation interaction but do not pursue it. Our selection analysis
and our attainable-floor derivation occupy that gap.

---

## 2. Current state of the art on this benchmark

### Kim, Park, Choe, Baek, Hwang & Kang (2026) — GraphCliff
arXiv:2511.03170; KDD '26, doi:10.1145/3770855.3818898. Full text read (≈80 k of
98 k characters verbatim).

**Methodology.** Three "GraphCliff filters", each combining a short-range GINE path
with a long-range Chebyshev spectral path (K = 3), merged by a node-wise sigmoid
gate plus an unconditioned local bypass, then SAGPool readout. d = 256, L = 3,
hyperparameters **fixed across all 30 targets**. Official MoleculeACE splits, with
validation carved from train (10%, stratified on `cliff_mol`). No cliff-aware loss:
the authors "do not claim novelty in the individual operators" and cliff labels are
used only for evaluation.

**Results (means over 30 targets).**

| method | RMSE | RMSE_cliff | RMSE_noncliff | cliff/non-cliff |
|---|---|---|---|---|
| GraphCliff | 0.665 | 0.757 | 0.619 | 1.223 |
| **SVM (ECFP)** | 0.671 | **0.751** | 0.629 | 1.194 |
| GINE+PairNorm | 0.706 | 0.799 | 0.662 | 1.207 |
| Chemprop | 0.730 | 0.816 | 0.694 | 1.176 |
| MLP (ECFP) | 0.763 | 0.833 | 0.728 | 1.144 |
| GCN | 0.914 | 0.974 | 0.892 | 1.092 |
| MPNN | 1.094 | 1.120 | 1.087 | 1.030 |
| KPGT | 1.972 | 1.941 | 1.992 | 0.975 |

**Contribution.** A gated short/long-range architecture that is the best graph model
on this benchmark; the authors concede that "on a subset of the 30 targets, SVM-ECFP
outperforms GraphCliff on cliff pairs" and that GraphCliff "remains competitive with
the strongest fingerprint method on cliff compounds".

**Overlap with us.** This is the strongest available baseline and the right external
calibration for our pipeline. Their SVM-ECFP cliff RMSE of 0.751 sits beside our
validation-partition 0.759 for the equivalent model, and the cliff/non-cliff ratios
computed from their table (1.19–1.22 for the best methods) match our measured
1.21 almost exactly, from an independent implementation.

**What is distinct.** Their explanation is embedding collapse under over-smoothing,
supported by embedding-distance correlations (ρ 0.04 for GCN, 0.10 for MPNN, 0.21 for
GraphCliff on CHEMBL244_Ki). They offer no analysis of label noise, cliff-threshold
sensitivity, or selection effects. Their own table contains, unremarked, the pattern
we quantify: **the cliff/non-cliff ratio falls monotonically as models get worse**
(1.22 for the best, 1.03 for MPNN, 0.98 for KPGT) — exactly the dilution by
cliff-independent model error that our three-parameter model predicts.

### "Activity-cliff awareness enables robust graph learning"
*Nat. Commun.* 17 (2026), doi:10.1038/s41467-026-75713-2. Authors per Crossref: Cui,
Su, Zhang, Velez-Arce, Wang, Shi. **Not read**: the publisher redirects to an
authentication endpoint. No claim about its content is made here, and it must be
read before any comparison is drawn.

---

## 3. Representation geometry and the cliff definition

### Dabrowski-Tumanski, Topolski, Plewczynski & Jetka (2026) — The Geometry of Activity Cliffs
arXiv:2605.30831, 29 May 2026, CC BY 4.0. Full text read through Section 4.

**Methodology.** Argues cliffs are partly an artefact of the chosen (embedding,
metric) pair. Six-step diagnostic: pairwise distance geometry, cliff enrichment via
a fitted power law with coefficient G = (s−1)/(s+1), gradient tails by a
Kohlrausch–Williams–Watts fit, persistent H0 homology, learned probes, and
stereoisomer/MMP benchmarks. Fifteen configurations (Morgan, RDKit, MACCS × Tanimoto,
Dice; MolFormer, ChemBERTa, Chemeleon × cosine, L1, L2) on three targets:
SARS-CoV-2 Mpro (1 924), Factor Xa (3 574), Dopamine D2 (6 280).

**Results.** Cliff counts at 90% similarity on SARS-CoV-2 span **142 (Morgan
Tanimoto) to 7 903 (RDKit Dice)**, a 55-fold range. Enrichment G for Morgan Tanimoto
is 0.077/0.030/0.014 across targets; ChemBERTa's G ≈ 0. **All fingerprints place
stereoisomers at zero distance (p₀ = 100%)**. ChemBERTa probe AUC ≈ 0.5.

**Contribution.** The conceptual claim that cliffs are a convolution of
representation geometry and biology, a diagnostic pipeline, and data-driven
replacements for the 0.85/0.90 similarity convention.

**Overlap with us.** This is the closest prior work to one of our findings. Their
central claim — that which pairs count as cliffs depends strongly on the
representation — is the same phenomenon we measure when we show that only 2.4% of
MoleculeACE's cliff pairs reach Tanimoto 0.9 in the fingerprint space models
consume. **Priority for the concept belongs to them and must be cited as such.**

**What is distinct.** They do not study MoleculeACE, do not decompose the official
three-measure rule into per-measure attribution, do not address label-conditioned
selection, assay noise, uncertainty, or error bounds, and work on three targets
rather than thirty. Our per-measure attribution (Levenshtein flags 77.5% of cliff
pairs, the generic framework 40.9%, the ECFP measure 2.6%) and our finding that the
*measured error gap* is nevertheless insensitive to the cliff definition are new.

---

## 4. Fingerprint collisions and information loss

### Li, Qu, Zhang & Zhong (2026) — Collision-free Morgan fingerprints
*J. Cheminform.* 18:46, doi:10.1186/s13321-026-01170-0. PMC13097559. Full text read
(≈80 k of 118 k characters verbatim).

**Methodology.** CF-MF is standard count-mode ECFP with the folding length grown
from 100 upward in steps of 10 until "no bit receives multiple distinct substructure
hashes" over the whole dataset, then unoccupied bits dropped. Dataset- and
radius-specific; "conceptually equivalent to an unfold count-ECFP representation".
Scope is explicit and narrow: "bit collision refers to post-hash folding
collisions… due to the modulo operation", and **pre-hash collisions are excluded**.
25 datasets, 52 847 molecules, random 80:20 splits only.

**Results.** Bit-level collision rates at radius 3: "for a length of 512 bits,
collision rates across all datasets ranged from 11 to 75%"; 3–51% at 1024 bits;
"approximately 1%–23%" at 2048. Collision-free lengths run to 240 000 bits at
radius 3. Mean RMSE reduction 16.81% (Ridge, radius 3, 512 bits), 10.43% (SVR),
8.55% (CatBoost); overall range 0.21%–16.81%. An empirical power law links entropy
loss to error increase (exponent 1.813, R² = 0.854).

**Contribution.** Systematic quantification of folding-collision impact, an
information-theoretic account, and restored SHAP attributions.

**Overlap with us.** Both works concern fingerprint collisions, and this paper is the
reference point for our claim that folding is not the problem.

**What is distinct, and a measurement distinction that must not be blurred.** Their
collision rate is a **bit-level** quantity: the fraction of bits receiving more than
one substructure identifier. Ours is a **molecule-level** quantity: two distinct
molecules receiving an identical whole vector. These are different measurements, and
both can be true at once — bits collide often while complete vectors rarely coincide.
Reporting them as comparable would be an error. Beyond that: they work in count mode
throughout, so **binarisation is outside their framework**, whereas we find it the
dominant cause of molecule-level collisions (229 of 308 groups); they do not treat
molecules with identical substructure multisets at a given radius as a category at
all; they offer **no lower bound** on achievable error, only a regression fit; and
they never touch activity cliffs or MoleculeACE. Their claim of gains up to 16.81%
is on different datasets at 512 bits, where bit collisions are frequent; whether a
collision-free representation helps on MoleculeACE cliffs at 2048 bits is an open
question that we test directly.

A methodological caveat worth noting: their length search scans all molecules in the
dataset, test molecules included, and this transductive step is not discussed.

### Huber & Pollmann (2026) — Count your bits
*J. Cheminform.* 18:83, doi:10.1186/s13321-026-01245-y. PMC13317254. Partially read
(verbatim to ≈40 k of 147 k characters; Results available only as a summary and
therefore not reported here).

**Methodology.** Multi-criteria benchmark of dictionary-based, circular, path-based,
atom-pair, MAP4, torsion, LINGO and Avalon fingerprints, default folded length 4096,
binary and count variants, plus unfolded variants hashing to 32-bit integers "which
will avoid virtually all bit collisions", and a frequency-folded variant. Similarity
by Tanimoto, and Ruzicka for counts. Datasets: 37 811 (ms2structures), 718 067
(biostructures), 75 000/120 000 subclass sets, 5 413 677 rascalMCES pairs, 2 680
bioactivity compounds.

**Results (abstract only, verbatim).** "Folding-induced bit collisions can strongly
distort similarities for high-occupancy fingerprints"; "count and often log-count
variants generally improve specificity and structural alignment".

**Overlap with us.** Supports, independently, that counts carry information binary
vectors lose — the mechanism behind our binarisation category.

**What is distinct.** No activity cliffs, no error bounds, no uncertainty or
applicability domain, and no potency regression. Their question is representation
quality in general; ours is the consequence for a specific metric.

---

## 5. Cliff prediction, selection and leakage

### Alamri, Bhowmick, Bhole, Chikhale, Kute & Islam (2026)
*Int. J. Mol. Sci.* 27(22):10230, doi:10.3390/ijms272210230. Open access; read
verbatim to ≈40 k of its length, remainder summarised.

**Methodology.** 33 human targets, **Ki only**, ChEMBL 37 plus BindingDB, 43 800
records, Dixon's Q-test on replicates. Same three-measure 0.90 / tenfold cliff rule.
16 descriptor × algorithm combinations, 80:20 stratified on cliff labels, five-fold
CV inside training only, with a deliberate test-set-selection arm for contrast.
Percentile bootstrap, 2 000 resamples.

**Results.** Cliff frequency 3.95% (MEK1) to 61.34% (Bcl-2), median 28.7%. **Cliff
RMSE exceeded global RMSE for 26 of 33 targets, mean increase 12.8%** (Wilcoxon
p = 3.4 × 10⁻⁵), range −8.0% to +122.0%. **Test-set model selection inflated apparent
cliff accuracy by 0.119 pKi on average**, halving the count of targets where cliff
error appeared below global error (14 → 7). ECFP optimal for 23/33 targets, SVM for
15/33. From the summarised portion, unverified: cliff compounds were *closer* to
training data (mean similarity **0.807 vs 0.694**), and the more potent cliff partner
is under-predicted in **78.9%** of pairs.

**Contribution.** A single-endpoint, per-target cliff benchmark; the demonstration
that test-set model selection inflates cliff metrics; the observation that cliff
penalties are not predictable from global accuracy.

**Overlap with us.** The closest prior work on the *statistics* of the cliff metric,
and the strongest independent corroboration of two of our measurements. Their
similarity figures (0.807 vs 0.694) reproduce our finding that cliff molecules sit in
*denser*, better-sampled neighbourhoods (we measure 0.778 vs 0.697), which is the
opposite of the usual assumption. Their 78.9% under-prediction of the more potent
partner is the empirical signature of the local-averaging mechanism we quantify
(correlation 0.778 between absolute error and deviation from the neighbourhood mean).

**What is distinct.** Their "selection bias" is model selection on the test set — a
protocol error that a correct protocol avoids. Ours is a property of the metric that
no protocol can avoid: the cliff *subset* is defined by the label being predicted, so
conditioning on cliff status conditions on the outcome. They provide no analytic
treatment, no null model, no estimate of the noise level implied by the metric, and no
error bound. They also do not evaluate graph models and use one split per target.

### Abe, Miyao & Bajorath (2026)
*J. Cheminform.* 18:72, doi:10.1186/s13321-026-01210-9. PMC13231687. Full text read.

**Methodology.** Binary active/inactive classification of compounds belonging to
activity cliffs, where a cliff is a matching molecular series with one active and one
inactive member in the same assay (potency is not used). Features are bioactivity
profiles over 121 assays, compared with ECFP4 (2048 bits). RF, XGBoost, SVM and a
1-NN control. Intra-series and series-unit splits. 171 assays, 105 059 compounds from
the Vogt profiling matrix; median active fraction 0.86%.

**Results.** Intra-series split: median balanced accuracy and ROC-AUC ≈ 0.55 for
profile representations; ECFP4 fell *below* random, attributed to opposite-label
analogues across the split. Series-unit split: median ≈ 0.6 or above. One assay
(SUMO1/SENP7) reached BA = 0.82, "driven mainly by aid_2599". Reduced profiles of the
ten most similar assays matched the full profile; ten random assays gave random
performance. 1-NN was "only marginally lower" than the ML models.

**Contribution.** "Accurate activity predictions of AC compounds do not depend on the
global information content of assay profiles, but are largely determined by nearest
neighbor relationships." Where no similar assay exists, prediction fails.

**Overlap with us.** Same conclusion in a different setting: cliff-related
performance is governed by local neighbourhood structure rather than by model
capacity.

**What is distinct.** Classification from assay profiles, not potency regression from
structure. The paper does not raise circularity, even though its cliff definition and
its intra-series split are both built from the labels being predicted; assay noise is
mentioned once in Methods and not analysed.

### "Activity cliffs resist prediction within and across protein kinases: a leakage-controlled machine-learning analysis"
*Bioorg. Chem.* 181:110406 (2026). Authors per Crossref: Agboola, Agboola, Olasehinde,
Aribigbola, Shaleye, Alebiosu. **Not read**: the publisher returns only a redirect
placeholder. The title indicates leakage-controlled cliff evaluation on kinases,
which is directly relevant, so it must be obtained before claims about leakage
control are finalised.

---

## 6. Experimental noise in public bioactivity data

### Kramer, Kalliokoski, Gedeck & Vulpetti (2012)
*J. Med. Chem.* 55:5165, doi:10.1021/jm300131x. Read via search summary and abstract,
not full text.

**Results.** From pairs of independent Ki measurements in ChEMBL: mean error of a
single published Ki ≈ **0.44 pKi**, standard deviation **0.54**, median **0.34**,
i.e. roughly a factor of 2.8 in Ki. Unit-transcription errors, undifferentiated
stereoisomers and repeated citation of single measurements all required filtering.

**Follow-ups.** Kalliokoski et al. (*PLoS ONE* 2013) report pKi values averaging 0.35
log units above pIC50. A 2024 *JCIM* analysis of combining sources found 48% of
points differing by more than 0.3 log units and 13% by more than one log unit even
after metadata matching.

**Why this matters for us.** Our selection model infers a label-noise level from the
*structure of the cliff metric* alone — the cliff fraction, the cliff/non-cliff ratio
and the overall error — with the neighbourhood size measured rather than fitted. It
returns a median of **0.458** log units per target (range 0.285–0.524), sitting
between the published mean of 0.44 and standard deviation of 0.54. This is an
independent, quantitative consistency check that we did not design the model to pass.

**What is distinct.** These papers measure noise directly from replicate
measurements. We infer it indirectly from a benchmark metric's geometry. The two
agreeing is evidence; neither replaces the other.

---

## 7. Local correction, conformal prediction and applicability domain

### Feher & Ewing (2009) — Global or local QSAR: is there a way out?
*QSAR Comb. Sci.* 28:850–855, doi:10.1002/qsar.200860186. Verified via Crossref;
full text not retrieved.
Local correction of global QSAR predictions is an established idea; our residual
correction is a variant of it and **no novelty is claimed for the mechanism**.

### Jeliazkova, Kochev, Iliev & Jeliazkov (2026) — Beyond Heuristics
*Chem. Res. Toxicol.* 39:1357–1376, doi:10.1021/acs.chemrestox.6c00065. Verified;
abstract read.
Model-agnostic conformal uncertainty for existing QSAR models across 100+ endpoints,
positioned as a statistical layer beside applicability-domain workflows. Our
normalised split-conformal intervals are an instance of this family; again, no
novelty is claimed for the machinery.

**What is distinct in our use of it.** We evaluate coverage *conditional on the cliff
subsets*, which is where the practical failure lies: a constant width reaches nominal
marginal coverage (0.898 against 0.90) while covering only 0.852 of official cliff
molecules and 0.809 of representation-consistent ones. More pointedly, a
**similarity-based scale — the standard applicability-domain heuristic — is the worst
of all options for cliff compounds** (0.800 coverage), because cliff molecules are
*more* similar to the training set than average, so the heuristic narrows intervals
exactly where they should widen. A cross-fitted local-residual scale is the best
(0.864). We have not found this failure mode reported.

---

## 8. Summary of originality

Occupied by prior work, and cited as such:
* local correction of global QSAR predictions (Feher & Ewing 2009);
* adaptive/normalised conformal prediction for QSAR (Jeliazkova et al. 2026);
* the dependence of cliff identity on the representation and metric
  (Dabrowski-Tumanski et al. 2026);
* bit-level folding collisions and collision-free fingerprints (Li et al. 2026;
  Huber & Pollmann 2026);
* the inflation of cliff metrics by test-set model selection, and the observation
  that cliff compounds are closer to training data (Alamri et al. 2026);
* local neighbourhood structure governing cliff-related performance
  (Abe, Miyao & Bajorath 2026);
* direct measurement of ChEMBL Ki reproducibility (Kramer et al. 2012).

Not found in prior work, and therefore our candidate contributions:
1. **An attainable lower bound on achievable error induced by representation
   equivalence classes**, derived rather than fitted, evaluated across 28
   representations and 30 targets, and shown to be negligible (0.0046 log units on
   the cliff subset) for the ECFP configuration in use — so molecule-level collisions
   do not explain cliff error. Li et al. give an empirical power law, not a bound,
   and do not reach molecule-level indistinguishability.
2. **A three-way decomposition of molecule-level collisions** into hashing,
   binarisation and identical substructure multisets, which isolates binarisation
   (229 of 308 groups) rather than folding (5 groups, none harmful) as the cause.
3. **A closed-form treatment of the cliff metric as conditioning on the outcome**,
   reconciled with the cliff/non-cliff ratio that is actually reported, validated
   against Monte Carlo, and extended with cliff-independent model error.
4. **An over-identified, falsifiable per-target test** of that account in which the
   neighbourhood size is measured and only the noise level is fitted. It predicts the
   per-target ratio at correlation 0.739 under Gaussian noise while over-predicting
   its level by 0.115, and the over-prediction disappears when the model error is
   allowed to be 20% lower on cliff molecules, a correction whose direction was
   measured beforehand. The test is **not robust to the noise distribution**: heavy
   tails drop the correlation to 0.05. The implied noise level (median 0.459) agrees
   in aggregate with an independent measurement from ChEMBL replicates on the same
   targets (median 0.514) and with Kramer et al., but shows **no per-target
   correlation** with it (r = 0.147, p = 0.57), so it is a consistency result about
   the magnitude and not a noise-estimation method. Claimed accordingly.
5. **The failure of similarity-based applicability domains on cliff compounds**, with
   conditional-coverage numbers, and a cross-fitted local-residual scale that repairs
   part of it.

Claims 1–2 require the distinction between bit-level and molecule-level collisions to
be stated explicitly. Claim 3's novelty rests on the metric-conditioning argument
being absent from Alamri et al. (who treat model selection) and from the Bajorath
group's work (which does not raise it); this should be re-checked against the two
unread papers before publication.

---

## 10. Prior art read from the primary sources, 2026-12-13 (final independent audit)

Sections above, and `FINDINGS.md` section 10.3 as it previously stood, positioned the
constructive half of this project against a list of works that had been named but not read in
the original. This section records what the primary sources actually say. One work is much
closer than anything previously cited, and one earlier accusation is withdrawn.

### 10.1 Harish 2026 — the closest prior work, and it is very close

**K. Harish, "Local structure-activity landscape roughness detects the activity-cliff failure
mode that standard QSAR reliability methods miss", Research Square `rs-10071162/v1`, posted
9 July 2026** (CC BY 4.0; code MIT at `github.com/krishnatheaverage/qsar-landscape-roughness`,
Zenodo concept DOI 10.5281/zenodo.20603136). Single author, 15 pages, preprint, not
peer-reviewed as of this reading.

What it does, on **the same 30 MoleculeACE targets** with the benchmark's own cliff
annotations and splits:

* Defines a family of local landscape functionals over a test compound's k nearest **training**
  compounds. Two use the query's own activity and are presented as an upper bound rather than a
  usable signal: a similarity-weighted local Dirichlet energy and a local Lipschitz constant.
  Three do not: the **neighbourhood activity dispersion** `D(i) = std{y_j : j in N_k(i)}`, a
  pairwise-SALI density, and a local Hölder exponent (reported as a negative result).
* Benchmarks these head to head against four established per-compound reliability estimators —
  random-forest ensemble variance (Sheridan's TREE SD), the distance-based applicability
  domain, Sheridan's three-measure error model, and a regression adaptation of the
  reliability-density neighbourhood — plus dataset-level ROGI.
* Reports median per-target ROC-AUC for two tasks. On ranking top-quartile error: variance
  0.72, Sheridan 0.64, applicability domain 0.62, RDN 0.62, roughness 0.60. On flagging
  labelled cliffs: variance 0.51, Sheridan 0.51, AD **0.35**, RDN 0.46, roughness **0.69**.
* Dispersion correlates with per-compound error at median Spearman 0.28 on all 30 targets,
  0.23 after partialling out the applicability domain, and holds across k in {5,10,15,20,30},
  three distance metrics and three model classes.
* Conditions a Mondrian conformal predictor on roughness: cliff coverage 89.5% against 86.0%
  for variance, 82.0% for the applicability domain and 87.2% unconditional.
* External validation on ESOL and Lipophilicity under scaffold splits.
* Finds a graph isomorphism network worse than a random forest on all 30 targets, with the
  deficit **largest in the smoothest quartile**, not on cliffs.

**Overlap with this project.** Our h(x) is the similarity-weighted version of his `D(i)`, so
the statistic is his, by five months. Our rho = 0.284 replicates his 0.28; our finding that
similarity filters *retain* cliff compounds (-8.7 to -11.9 pp) replicates his AUC of 0.35; our
finding that ensemble spread does not concentrate cliffs replicates his 0.51; our conformal
interval table reproduces his ordering of scales; and our graph-model result agrees with his.
These are now reported as replications.

**Difference in question, which is the whole of what is left.** Harish treats the cliff label as
the thing to be *detected* and asks which signal detects it. This project argues the cliff label
is a selection-biased stratification of error and asks which axis *separates error* better, at
matched subset size. On that question the answers differ in an informative way: variance, at
chance for cliff detection, is at least as good as dispersion for error separation (our
`results/frozen_test/ndse_signal_comparison.csv`). Both results support the same conclusion
from opposite sides — cliff membership and prediction error are not the same target. Neither the
matched-size comparison nor the selection theory nor the ratio-invariance result appears in his
preprint.

### 10.2 Hu et al. 2026 — read, and one earlier claim withdrawn

**arXiv:2605.17265v1, 17 May 2026, "When Molecular Similarity Works: Property Cliffs Reveal
Hidden Errors"** (Hu, Li, Rao, Hu, Chen, Hu, Zheng, Yu, Cao). Contributes **CliffSplit**, an
evaluation protocol binning test molecules into four severity groups and reporting the ratio of
mean absolute error in the top to the bottom group, and **CliffLoss**, a model-agnostic
train-time reweighting by an offline severity score. Evaluated on three QM9 targets (HOMO, LUMO,
GAP) and three MoleculeNet tasks (ESOL, FreeSolv, Lipophilicity) across five backbones. Reported
effects: at least 15% higher error in cliff-heavy QM9 regions; the Lipophilicity cliff-to-smooth
gap reduced by up to 30%; overall MAE improved by 9.7%.

Their severity **is** conditioned on the evaluated molecule's own property. Their pair score
(Eq. 4) is built from the global rank of `|y_i - y_j|`; molecule-level severity (Eq. 9) is a
maximum over edges to training neighbours; and their section 5.1 writes the quantity being
binned as `D(i) = max over training neighbours of s_ij |y_i - y_j|`, where `y_i` is the test
molecule's own label. Their sentence that "no information derived from the test set itself
enters the assignment" is, in context, a statement that the *reference pool* is training-side
only — which their construction honours — and they state plainly that construction "uses
ground-truth labels offline". **The earlier charge in this project that their definitions
contradict their own claim is therefore withdrawn.** The substantive and correct observation is
narrower: their severity conditions on the quantity being predicted, so part of the
severity-error association they report follows from the conditioning; they do not discuss this,
and nothing in the paper claims otherwise. Two factual corrections to earlier notes: they report
a ratio of **MAE**, not RMSE, and their physicochemical sets are MoleculeNet's, of which only
FreeSolv overlaps the DeepDelta/ACANet ADMET sets used in our external arm, so the earlier
phrase "the comparison to it is direct" overstated the data overlap.

CliffLoss is relevant in another way: a train-time reweighting that reduces the cliff-to-smooth
gap by up to 30% sits **outside** the family bounded in `FINDINGS.md` section 10.1, which covers
affine recombinations of a global and a local predictor with oracle coefficients. It is a
concrete published demonstration that the narrow scope of that result is the right scope.

### 10.3 The reliability and modelability lineage, as defined by its sources

| work | what the quantity is | conditions on the evaluated label? | level |
|---|---|---|---|
| Sheridan et al. 2004, *JCICS* 44, 1912 | nearest-training similarity, neighbour count | no | molecule |
| Guha & Van Drie 2008, SALI | `abs(y_i - y_j) / (1 - s_ij)` | yes, both members | pair |
| Peltason & Bajorath 2007, SARI | continuity/discontinuity scores from potencies | yes | dataset |
| Golbraikh et al. 2014, MODI | nearest-neighbour class agreement | yes | dataset |
| Luque Ruiz & Gómez-Nieto 2018, RMODI | fraction with negative rivality index on discretised activity | yes | dataset |
| Aldeghi et al. 2022, ROGI; Graff et al. 2023 | landscape roughness of a dataset | yes | dataset |
| Bosnić & Kononenko; Toplak et al. 2014 | bagged variance, local cross-validation, local modelling, density | no | molecule |
| Aniceto et al. 2016, reliability-density neighbourhood | bagged-prediction SD combined with kNN density | no | molecule |
| Sahlin 2014 | kNN-based prediction-error estimates | no | molecule |
| Harish 2026 | neighbourhood activity dispersion over training neighbours | no | molecule |
| **this project** | similarity-weighted neighbourhood dispersion, **and the matched-size contrast against the cliff label** | no | molecule |

The reading this table forces: a label-free, prospective, molecule-level difficulty axis has
existed since 2004 and the specific neighbourhood-dispersion form since July 2026. What has not
been done is to put such an axis and a label-conditioned benchmark subset on the same footing —
same predictions, same group sizes, same targets — and ask which separates error better.

### 10.4 Alamri et al. 2026 — independent confirmation of two of our own observations

*Int. J. Mol. Sci.* 2026, **27**, 10230 (doi:10.3390/ijms272210230), 33 human targets from
ChEMBL 37 and BindingDB, 43 800 Ki records, MoleculeACE's curation and cliff rule reused.
Relevant to us in three ways:

1. **Cliff compounds lie closer to the training set**: mean nearest-neighbour similarity 0.807
   against 0.694 for non-cliff compounds, and they conclude an applicability-domain filter
   "should not be relied on to flag the hard compounds". This independently confirms section 8.
2. **The cliff-label leak we quantify in H24 is theirs too**: they note that MoleculeACE assigns
   cliff membership over the complete dataset before the split is drawn, recompute cliff labels
   inside the training partition for their own model selection, and withdraw 1 267 of 13 064
   training cliff labels, that is 9.7%, against our 8.3%. **This finding is therefore not ours.**
3. **Selection optimism on cliff RMSE**: choosing the model on the test set rather than by
   cross-validation inflates apparent cliff accuracy by a mean of 0.119 pKi (0.690 against
   0.809), reversing the qualitative conclusion for many targets, and the optimism is largest
   where the cliff subset is smallest. This is adjacent to, but distinct from, our selection
   argument: theirs is maximisation over sixteen noisy estimates, ours is conditioning the
   subset on the label. They make no regression-to-the-mean or extreme-value argument, and
   they propose no replacement metric. Their cliff comparison is against **global** RMSE, not
   against a reconstructed non-cliff RMSE, so they report no cliff/non-cliff ratio, and the
   invariance claim of section 4 is untouched by their work.

They also report that on MoleculeACE-style data with more than about a thousand training
molecules, RMSE and cliff RMSE correlate at rho > 0.80 — consistent with our claim that cliff
RMSE adds little beyond overall error.
