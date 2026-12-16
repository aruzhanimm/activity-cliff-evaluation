# Literature update for the extension study

Written 2026-12-15. Covers only what the extension adds to `../LITERATURE_REVIEW.md`, which
remains authoritative for the activity-cliff literature and whose section 10 carries the
primary-source reading from the final independent audit. **Nothing here revises the blocking
condition**: the label-free neighbourhood-dispersion statistic is prior art
(Harish, Research Square `rs-10071162/v1`, 9 July 2026) and must be cited in the introduction.

Every DOI below was resolved against Crossref on 2026-12-15 and the bibliographic fields are
taken from the Crossref record, not from a citation found elsewhere. Two errors were caught that
way and are recorded in §6.

---

## 1. The closest prior work for Stage 4, and how close it actually is

### Liang 2026 — budget-constrained library prioritisation with risk awareness

*arXiv:2606.26624, 25 June 2026, q-bio.QM, single author, arXiv DOI `10.48550/arXiv.2606.26624`,
code at `github.com/ShengyaoLiang/risk-aware-compound-library-compression`, Zenodo
`10.5281/zenodo.20833014`. Preprint, not peer reviewed.*

**What it proposes.** A target-free pre-screening layer that ranks a library by a single utility
`q = clip[0,1](w_a a + w_c c + w_d d − Σ_j λ_j p_j)` combining a normalised activity score, a
confidence score, an applicability-domain score and risk penalties, then exports a top-k subset
under a budget `B ≪ N`. Evaluated on ChEMBL 36 (1.37 M molecules, pChEMBL ≥ 7.0 as the active
label), a post-2020 temporal holdout, MoleculeNet BACE and a balanced EGFR replay. Split-conformal
intervals calibrated on an internal validation fold supply the confidence term; coverage falls
from 0.900 to 0.780 under temporal shift. Headline enrichment EF@1% 2.73 internal, 2.44 temporal.

**What it is not, and why Stage 4 is not a duplicate.**

| | Liang 2026 | this extension, Stage 4 |
|---|---|---|
| ranking rules compared | one utility, with the weights `w_a, w_c, w_d, λ_j` **not stated anywhere in the paper**; plus random and scaffold-diversity controls | six rules with explicit formulas, including an uncertainty penalty, a conformal lower bound, a reliability filter and an optimistic upper bound |
| uncertainty on the scale of the predicted property | not done; the paper states no calibration step and the interval width is a single constant (2.7686) for every molecule | mandatory: each raw signal is mapped to a predicted standard deviation in pKi units by isotonic regression on a held-out partition before it may enter a score |
| uncertainty signals | one, split-conformal | five, compared head to head |
| activity cliffs | **the term does not appear in the paper** | the harm endpoint |
| exploration against exploitation | not discussed | pre-registered as a separate reported objective |
| statistical treatment | bootstrap over frozen rows only, one training fold, "intervals do not include retraining variability" | three seeds, two protocols, paired per-target differences, size-weighted cluster bootstrap over shared-molecule clusters, Holm correction |
| harm from the penalty | acknowledged in prose and shown once on a 100-molecule batch (Hit@10 1.00 → 0.90) | measured on 30 targets as the loss of novel scaffolds and of cliff compounds, with intervals |

It must be cited as the nearest prior statement of the problem. It does not establish the result
Stage 4 tests, and its own limitations section says so: *public retrospective data cannot establish
project-specific hit-rate improvement or cost reduction*.

### Graff, Shakhnovich & Coley 2021 — the real methodological ancestor

*Chem. Sci. 12(22), 7866–7881, DOI `10.1039/d0sc06805e`.* Molecular pool-based active learning for
structure-based virtual screening, framed as Bayesian optimisation: an acquisition function picks
the next batch to dock from a pool of millions, and the measure of success is how much of the
top-k is recovered for a fraction of the compute.

**This is where the optimistic rule in Stage 4 comes from, and it is why that rule is in the
comparison at all.** The screening literature that actually uses uncertainty to choose what to
test uses it *optimistically* — upper confidence bound, expected improvement, Thompson sampling —
because the object is to find actives, not to avoid errors. A pessimistic penalty is the natural
move only when a wasted assay is the dominant cost. Stage 4 therefore tests both directions, and
the pre-registration says so. The difference from Graff et al. is that their acquisition is
iterative over a docking oracle with no measurement noise, while Stage 4 is a single-shot
retrospective selection against experimental potencies with a declared harm endpoint.

---

## 2. Uncertainty quantification for molecular property prediction

| work | DOI | what it establishes, and what the extension takes from it |
|---|---|---|
| Scalia, Grambow, Pernici, Li & Green 2020, *Evaluating Scalable Uncertainty Estimation Methods for Deep Learning-Based Molecular Property Prediction*, JCIM 60(6) 2697–2717 | `10.1021/acs.jcim.9b00975` | ensembles are a strong, hard-to-beat baseline for molecular UQ. Consistent with this project's N11: random-forest ensemble variance matched the dispersion statistic and, in Stage 4, has the best risk–coverage of the five signals. |
| Hirschfeld, Swanson, Yang, Barzilay & Coley 2020, *Uncertainty Quantification Using Neural Networks for Molecular Property Prediction*, JCIM 60(8) 3770–3780 | `10.1021/acs.jcim.0c00502` | no single UQ method dominates across datasets; ranking quality and calibration are different properties. Stage 4 reports both (Spearman against absolute error, and coverage after calibration). |
| Tran, Neiswanger, Yoon, Zhang, Xing & Ulissi 2020, *Methods for comparing uncertainty quantifications for material property predictions*, Mach. Learn.: Sci. Technol. 1(2) 025006 | `10.1088/2632-2153/ab7e1a` | the accuracy / calibration / sharpness decomposition, and the argument that a UQ method must be judged on the decision it serves. The source of Stage 4's insistence that the signal be put in the units of the property before it enters a score. |
| Soleimany, Amini, Goldman, Rus, Bhatia & Coley 2021, *Evidential Deep Learning for Guided Molecular Property Prediction and Discovery*, ACS Cent. Sci. 7(8) 1356–1367 | `10.1021/acscentsci.1c00546` | evidential regression as a single-pass alternative to ensembling, used to guide discovery. Not reimplemented here; named as an uncovered family. |
| Mervin, Johansson, Semenova, Giblin & Engkvist 2021, *Uncertainty quantification in drug design*, Drug Discovery Today 26(2) 474–489 | `10.1016/j.drudis.2020.11.027` | the review that frames UQ as a decision aid in drug design rather than a diagnostic. |
| Janet, Duan, Yang, Nandy & Kulik 2019, *A quantitative uncertainty metric controls error in neural network-driven chemical discovery*, Chem. Sci. 10, 7913–7922 | `10.1039/c9sc02298h` | a latent-space distance metric used as a hard gate on which predictions are acted upon — the closest ancestor of Stage 4's reliability filter. |
| Svensson, Friesacher, Winiwarter & Mervin 2025, *Enhancing uncertainty quantification in drug discovery with censored regression labels*, Artif. Intell. Life Sci. 7, 100128 | `10.1016/j.ailsci.2025.100128` | censored measurements change what a calibrated interval means. Relevant because both panels used here discard censored records, which this project reports as a downward bias in its noise estimate. |

**Nothing in this family puts a calibrated uncertainty into a budgeted selection and then asks
what the penalty costs in chemical novelty.** That is the gap Stage 4 occupies.

## 3. Applicability domain and the reliability lineage

| work | DOI | note |
|---|---|---|
| Sheridan, Feuston, Maiorov & Kearsley 2004, *Similarity to Molecules in the Training Set Is a Good Discriminator for Prediction Accuracy in QSAR*, J. Chem. Inf. Comput. Sci. 44(6) 1912–1928 | `10.1021/ci049782w` | establishes the label-free, prospective, molecule-level reliability axis. Already cited in the main review; repeated here because Stage 4's nearest-neighbour signal **is** this quantity. |
| Sheridan 2012, *Three Useful Dimensions for Domain Applicability in QSAR Models Using Random Forest*, JCIM 52(3) 814–823 | `10.1021/ci300004n` | similarity, ensemble disagreement and prediction magnitude as three distinct axes — the three Stage 4 compares. **The DOI usually quoted for this paper in secondary sources, `10.1021/ci300399w`, is a different paper** (see §6). |
| Sheridan 2015, *The Relative Importance of Domain Applicability Metrics for Estimating Prediction Errors in QSAR Varies with Training Set Diversity*, JCIM 55(6) 1098–1107 | `10.1021/acs.jcim.5b00110` | which reliability axis wins depends on the training set. Directly relevant: Stage 4 finds the ranking of the five signals stable across protocols but the *size* of the penalty's harm signal-dependent. |
| Norinder, Carlsson, Boyer & Eklund 2014, *Introducing Conformal Prediction in Predictive Modeling*, JCIM 54(6) 1596–1603 | `10.1021/ci5001168` | conformal prediction as a replacement for applicability-domain heuristics. The source of the lower-bound strategy's interval construction. |
| Ahmed, Georgiev, Capuccini, Toor, Schaal, Laure & Spjuth 2018, *Efficient iterative virtual screening with Apache Spark and conformal prediction*, J. Cheminform. 10(1) 8 | `10.1186/s13321-018-0265-z` | conformal prediction used to cut how many molecules are docked. Prior art for using conformal validity to reduce screening cost — but the decision is which to *evaluate further*, not which to buy, and no harm endpoint is reported. |

## 4. Repeated bioactivity measurements

`../LITERATURE_REVIEW.md` §6 covers Kramer, Kalliokoski, Gedeck & Vulpetti 2012 and the project's
own measurement from ChEMBL replicate pairs. The extension adds one finding of its own rather than
a reference: **the MTAC panel and MoleculeACE share 12 252 molecule–target measurements and 99.71 %
of them are bit-identical** (`docs/DATA_AUDIT_EXTENSION.md` §1.5), five years and six ChEMBL releases apart. Two
independent curations of the same public database are not two measurements. A reader who wants an
independent potency replicate must go to the primary assay record, which is what Stage 2 does.

No prior work was found that uses independent repeated measurements to test whether an
activity-cliff error excess survives being scored against a second measurement. Searches covered
activity cliffs with selection bias, regression to the mean and the winner's curse; the
winner's-curse literature is extensive in genetics, A/B testing and leaderboard evaluation but was
not found applied to cliff benchmarks. **This is not a claim of absolute novelty** — it is a
statement about what a deliberate search found, and the general mechanism is textbook.

## 5. Uncertainty under data shift

The screening simulation runs under two partitionings, one of which (scaffold) is a deliberate
shift. Coverage degradation under shift is the known failure mode — Liang 2026 measures it
directly (0.900 → 0.780 temporal), and the arXiv preprint `2607.06605` reports marginal conformal
prediction under-covering the minority class on imbalanced MoleculeNet tasks, with class-conditional
Mondrian prediction as the repair. The latter is relevant to Stage 4 because actives are the
minority in every pool, and it is cited as a known limitation of the conformal arm rather than
reimplemented. Its DOI was not resolved; it is quoted as an arXiv identifier only.

## 6. Two citation errors caught by resolving DOIs

1. **`10.1021/ci300399w` is not Sheridan's "Three Useful Dimensions" paper.** Crossref resolves it
   to Houston & Walkinshaw, *Consensus Docking: Improving the Reliability of Docking in a Virtual
   Screening Context*, JCIM 2013. The correct DOI is `10.1021/ci300004n`.
2. **The two 2020 JCIM uncertainty papers are routinely swapped.** `10.1021/acs.jcim.9b00975` is
   **Scalia et al.**, *Evaluating Scalable Uncertainty Estimation Methods…*, 60(6) 2697–2717;
   `10.1021/acs.jcim.0c00502` is **Hirschfeld et al.**, *Uncertainty Quantification Using Neural
   Networks…*, 60(8) 3770–3780. A secondary source consulted during this review had them the other
   way round.

Both were caught only because every DOI was resolved rather than copied. Neither affects any
result; both would have been visible to a reviewer.

## 7. What the extension may and may not claim about novelty

**May claim**, having searched the primary sources:

* A head-to-head comparison of six budgeted selection rules on an activity-potency benchmark,
  with the uncertainty put in the units of the predicted property before it enters any score, and
  with the loss of novel chemotypes reported as an endpoint rather than a caveat.
* A direct test of whether the activity-cliff error excess survives being measured against an
  independent repeat of the assay, with a semi-synthetic control that fixes the scale.
* An independent-panel replication of the matched-size comparison between a label-free difficulty
  axis and a label-conditioned cliff subset.

**May not claim**: that uncertainty-aware screening is new; that conformal prediction for
compound prioritisation is new; that ensemble variance as a reliability signal is new; that
neighbourhood dispersion is this project's statistic; or absolute novelty for the replicate test
on the strength of a search that found no matching title.
