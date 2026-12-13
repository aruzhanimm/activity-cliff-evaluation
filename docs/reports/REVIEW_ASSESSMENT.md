# Self-assessment as a strict independent reviewer

> **Read section 9 first.** Sections 1 to 8 were written before the final independent audit and
> are kept as a record. Where they describe the selection account as "the mechanism", read
> "a sufficient mechanism the metric cannot distinguish from the alternatives"; where they credit
> the label-free statistic to this project, read section 9.2. Section 9 is the current appraisal.

Written 2026-12-13 against the state of the project at that date, deliberately
unsympathetic. The question is not whether the work was effortful. It is whether a
reviewer at a serious venue, who has read the 2026 literature, would accept it, and for
what claim.

---

## 1. Verdict in one paragraph

This is a **benchmark-critique and diagnostic paper, not a methods paper**, and it should
be submitted as one. Its central claim — that the activity-cliff error metric of a widely
used benchmark does not measure the capability it is read as measuring — is supported by
an unusual breadth of evidence: an invariance across ten independent predictors, a closed
form for the mechanism, a falsifiable prediction confirmed on three sets of external
per-target numbers, and an impossibility result that closes off the obvious fix. Two
pre-registered attempts at a method both failed and are reported as failures. For IEEE
Digital Generation the work is comfortably above the bar. For *J. Cheminform.*, *JCIM* or
a NeurIPS Datasets & Benchmarks track it is plausible but would be fought over on three
specific weaknesses listed in section 5, and I would currently rate it **borderline
accept** at such a venue, not a clear accept.

---

## 2. What is genuinely original

Ranked by how hard it would be for a reviewer to find prior art.

### 2.1 The invariance of the cliff/non-cliff ratio — **strongest result**

The ratio sits in 1.21–1.26 across our Tanimoto SVR, a plain 16-neighbour local average,
our GIN/GINE/MPNN ensembles, GraphCliff from released checkpoints, GraphCliff retrained,
and ACANet's released per-target results. It is statistically indistinguishable between a
tuned kernel model and the local average (paired difference −0.0037, [−0.0444, +0.0237]).
Its three-fold cross-target variation (0.794 to 2.491 for one fixed method) is
significantly predicted by the cliff fraction on data we did not produce (r = −0.468,
p = 0.009; −0.516, p = 0.0035; −0.365, p = 0.047).

I could find no prior work making this claim. It matters because the field routinely
compares methods on cliff RMSE, and this says such comparisons are substantially
comparisons of operating points and dataset composition. **Accept this as a
contribution.**

### 2.2 The selection-conditioning theory — **strongest theoretical content**

The closed form for the inflation of a label-conditioned subset's error, reconciled with
the cliff-versus-non-cliff ratio that is actually reported, validated against Monte Carlo
and then against quadrature over a *measured* degree distribution, predicting the
per-target ratio at r = 0.761 with a +0.032 residual, and implying a noise level (0.519)
that matches an independent ChEMBL replicate measurement (0.514) to 0.011.

Novel, and the derivation is clean. But see section 5.1: a reviewer will attack the
robustness, and they will be right to.

### 2.3 The impossibility result for post-hoc recombination — **underrated**

An oracle fitting the best affine combination of a global model and a local average
*directly on the evaluated subset* gains 4.01% of cliff RMSE (official) and 6.56%
(scaffold), and gains essentially the same on the non-cliff subset. The attainable gain is
therefore not cliff-specific. Combined with the refuted amplification experiment
(C_cliff ≈ 0: inside the cliff subset the model's deviation from its neighbourhood is
uncorrelated with the label's deviation), this closes a whole family of corrections and
explains why local-correction schemes, including our own, do nothing.

New as far as I can find, and it is the result that most deserves to be stated as a
proposition rather than buried in a results table.

### 2.4 The collision taxonomy and its floor

The three-way decomposition into hashing (5 groups, none harmful), binarisation (229) and
genuine representation limits (74), with an attainable floor of 0.0046 on the cliff subset
and 26 of 30 targets at exactly zero, independently re-derived from raw structures at
1e-12. The bound itself is an elementary variance decomposition; the measurement is new.
Li et al. (2026) work at bit level in count mode and give an empirical power law, not a
bound, and never touch cliffs.

Moderate novelty, high service value, and it must be stated carefully: molecule-level
collisions are not bit-level collisions, and conflating them would be a real error.

### 2.5 Service findings of real community value, low novelty

The upstream metadata table disagrees with the corrected data on 28 of 30 cliff counts
and still describes the pre-correction release; the published cliff labels reproduce at
0.9999 once two implementation details are matched; GraphCliff's released checkpoints
reproduce its paper almost exactly (0.6645/0.7569 against 0.665/0.757) while retraining
with the authors' own script and defaults gives 0.7136/0.8073, about 7% worse. These are
worth a paragraph each and no more.

---

## 3. What is merely confirmatory

A reviewer will recognise all of the following as already known, and the paper must cite
rather than claim them:

| our observation | prior work |
|---|---|
| fingerprints match or beat graph networks on this benchmark | van Tilborg 2022; GraphCliff 2026 states it explicitly |
| count fingerprints carry information binary ones lose | Huber & Pollmann 2026; Li et al. 2026 |
| cliff compounds lie *closer* to the training set than average | Alamri et al. 2026, independently |
| local neighbourhood structure governs cliff-related performance | Abe, Miyao & Bajorath 2026 |
| public Ki reproducibility is roughly 0.3–0.5 log units | Kramer et al. 2012 |
| cliff identity depends on the representation and metric | Dabrowski-Tumanski et al. 2026 — conceptual priority |

Our contribution on the last line is only that the *measured gap* is unchanged by a
representation-consistent redefinition, which is a negative refinement of their point.

---

## 4. Is there enough for a strong standalone publication?

**As a benchmarking and diagnostic paper: yes.** The combination of 2.1, 2.2 and 2.3 is a
coherent argument with theory, invariance evidence, external verification and an
impossibility result. The reproducibility findings and the collision taxonomy support it.
That is a complete paper.

**As a methods paper: no, and it should not pretend otherwise.** Two pre-registered method
attempts failed. The residual correction is statistically significant on the official
protocol and practically negligible (0.45% of baseline, an order of magnitude below the
seed spread, absent under the scaffold protocol). The deviation-amplified predictor was
refuted by its own pre-registered test. The honest reading is that we looked for a method
twice, with the mechanism in hand, and the mechanism itself explains why we failed.

**The strongest publishable framing** is therefore: *the metric is the finding*. A paper
that says "here is why cliff RMSE moves, here is proof that it cannot be moved
post hoc, here is what to report instead" is more useful to the field than a
fourth marginal architecture.

---

## 5. Where the work is insufficiently supported

These are the three places I would attack as a reviewer, and they are genuine.

### 5.1 The selection theory's quantitative claims are not robust

Across ten assumption sets the implied noise level is stable (0.456–0.559), but the
*ratio prediction* is not: under heavy-tailed noise, which the bioactivity literature
indicates is realistic, the cross-target correlation collapses from 0.761 to 0.053 and
the predicted ratio inflates to 1.83. The fit also improves markedly when model error is
allowed to be lower on cliff compounds — a correction whose direction was measured
beforehand, but which is still a second free choice. And the implied per-target noise does
not correlate with the externally measured per-target noise at all (r = 0.169, p = 0.52),
so the aggregate agreement at 0.519 against 0.514 is a one-number coincidence, not a
validated per-target inference.

**Required fix in the write-up:** the theory must be presented as *a sufficient account
that the metric cannot distinguish from the alternatives*, never as the established
cause, and no causal share may be quoted. The current `FINDINGS.md` already does this;
the paper must not slide.

### 5.2 The external validation is underpowered and must be labelled so

The ENPP2 transfer check has 43 test compounds and 5 cliff compounds. The pre-registered
primary contrast returns +0.2474 with a 95% interval of [−0.1752, +0.7462] — spanning
zero, against an effect to be detected of about 0.21. The check cannot resolve the
benchmark finding. The only externally significant results are negative: the learned
difficulty model transfers badly (+2.601, [+1.798, +3.444], width ballooning 2.45 → 5.64)
and `residual_only` is also worse (+0.941, [+0.409, +1.556]).

**So the constructive findings are not externally confirmed.** A reviewer who notices this
will be unimpressed by a claim of practical value, and rightly.

### 5.3 "Invariance" must not become "nothing helps"

ACANet dominates its own fingerprint baseline on **both** subsets within its own matched
protocol (overall −0.025, cliff −0.031). Architecture therefore does improve absolute
error even though it leaves the ratio alone. The paper must state the invariance as a
property of *the ratio*, not as a claim that cliff-aware learning is futile, or it will be
refuted by a table in a paper we cite.

Two further caveats a careful reviewer will raise: our scaffold protocol repartitions the
whole dataset and so is not held out relative to analyses that read official test labels;
and our absolute errors are not comparable to published ones because we fit on 70% of the
training partition against their 90–100%.

---

## 6. What is missing for practical significance

This is the weakest dimension of the work and should be acknowledged rather than dressed
up.

1. **No prospective or decision-level validation.** Nothing here shows that any
   recommendation changes an actual selection outcome. The closest is selective
   prediction: discarding the hardest half by local dispersion lowers mean absolute error
   by 16.3% and raises the cliff share of the discarded set by 5.1 points on a 35.5% base.
   Both are modest, and the second is only about one cliff compound in twenty.
2. **The actionable recommendations are small.** Use count fingerprints rather than binary
   (no significant cliff-RMSE gain, so the argument is informational, not performance).
   Prefer a dispersion-based applicability domain to a similarity-based one (6.6% interval
   score on the benchmark, unconfirmed externally). Report the pair of subset errors, not
   cliff RMSE alone (free, and the most useful of the three).
3. **No uncertainty method that survives transfer.** The learned difficulty model is the
   only trained component we built, and it is the one component the external check
   significantly rejects.
4. **The benchmark critique does not come with a replacement.** We say the ratio is
   uninformative about discontinuity, but we do not supply a metric that *is*. That is the
   single most valuable thing the work could still add, and it is section 7.

---

## 6b. Update after the matched-size objection and the external arm

Three things changed the appraisal since section 7 was written.

**The NDSE claim was challenged on fairness and survived.** The original comparison pitted
a quartile contrast (1.76x) against a 36/64 cliff split (1.21x), which is not
commensurable. Redone at matched subset size, the label-free axis still wins, significantly
and on both protocols. On the complete evaluation these are +0.2582 [+0.1207, +0.3669]
official and +0.1524 [+0.0919, +0.2073] scaffold, with the headline figure corrected to
1.47x; the values first written here came from an incomplete run and are superseded. The comparison could have gone the
other way, since the cliff label uses the outcome, so this is real evidence rather than a
reframing.

**It now has independent support.** On four of ten ADMET regression sets — different
endpoints, no shared target or assay — the same pre-declared endpoint gives +0.3256
[+0.1404, +0.4387] with 4 of 4 in the same direction. A bootstrap over four units is weak,
and six of the ten sets were degenerate because a tenfold-gap rule does not port across
property scales, which is itself a limitation of the cliff formalism worth a sentence.

**But the reporting structure is prior art, which I had not checked.** Hu et al.
(arXiv:2605.17265, May 2026) already bin a molecule-level cliff severity into quartiles and
report Q4/Q1; SALI scores pairs, SARI and MODI/RMODI summarise datasets, and Sheridan
showed in 2004 that training-set similarity discriminates accuracy. What survives as ours
is narrow and precise: their severity uses the evaluated molecule's own label while
asserting it does not, so their error/severity correlation is partly built in, whereas ours
is label-free by construction; and nobody compares a label-free against a
label-conditioned axis at matched subset size. The contribution is the comparison, not the
quartile idea, and the paper must say so plainly.

**Revised scorecard entry.** The constructive contribution moves from "narrow" to
"narrow but independently supported and correctly positioned against prior art". The
impossibility result has been narrowed in scope to affine recombinations of two specific
predictors with oracle coefficients, which is what the experiment actually tested. I would
now call the package a **clear accept for IEEE Digital Generation and a defensible
submission to a strong cheminformatics venue**, with the three objections in section 5
still standing.

## 7. The addition identified here was executed, with a mixed outcome

**Written after acting on section 7 below.** The replacement metric was pre-registered
(`docs/protocols/PROTOCOL_NDSE.md`) and computed on the frozen results. Two of its three testable
claims hold and one fails, and the failure also costs us an earlier headline.

*Holds.* A label-free neighbourhood-dispersion stratification separates difficulty
monotonically on both protocols, with a top-to-bottom spread of **1.76x** on the official
split against the **1.21x** cliff/non-cliff gap. A prospectively computable statistic
therefore discriminates better than the label-conditioned subset the benchmark reports,
which is the single most useful constructive statement in the project.

*Holds.* It ranks methods differently: Spearman 0.864 (official) and 0.709 (scaffold)
against the cliff-RMSE ranking, with the two metrics disagreeing on the best method under
the scaffold protocol.

*Fails.* It does **not** escape dependence on the cliff fraction (r = -0.470,
p = 0.0087, slightly stronger than the cliff ratio's -0.364). So the dependence reflects
target composition, not label conditioning.

*And it costs us something.* That control means the cliff-fraction correlation, which we
had presented as independent external confirmation of the selection account, is **not
specific evidence**: a label-free stratification reproduces it. The account now rests on
the closed form and its quantitative fit alone. Recorded as H18.

**Revised verdict.** The constructive contribution is now real but narrow: a prospective
metric that discriminates better than cliff RMSE and is honest about what it does not
fix, plus an impossibility result that explains why post-hoc correction fails. The
theoretical claim is weaker than it looked this morning. I would still rate the package
**borderline accept** at a strong venue, with the balance shifted from "theory plus
critique" toward "critique plus a usable replacement".

## 7b. The original section 7 proposal, retained for the record

A **replacement readout** that is not label-conditioned on the outcome being predicted.
The natural candidate follows directly from our own theory: condition on a label-free
neighbourhood statistic instead of on the label gap. Report error stratified by local
label dispersion of the *training* neighbourhood, which is computable prospectively and,
by section 2.3, is the quantity that actually tracks difficulty. We already have the
ingredients — dispersion-stratified error tables on 30 targets, both protocols, three
seeds — and we already know the stratified gap behaves differently from the cliff gap
(largest in the least dispersed quartile, 1.30, smallest in the most, 1.03).

Turning that into a defined, pre-registered metric with a rationale, and showing on the
existing frozen results that it ranks methods differently from cliff RMSE, would convert
the paper from "this metric is broken" into "this metric is broken, use this one". That is
the difference between a critique and a contribution, and it costs no new training.

---

## 8. Summary scorecard

| dimension | assessment |
|---|---|
| originality of the central claim | high |
| theoretical contribution | moderate to high, fragile under stress |
| experimental breadth and rigour | high; 180-cell frozen protocol, pre-registration, cluster-robust inference, 17 recorded self-corrections |
| reproducibility | high; bit-identical across two platforms, external implementations reproduced, every claim traced to a CSV |
| method contribution | **none for point prediction; the pre-registered correction is refuted on held-out test data (H22)**; one metric contribution, validated at matched and prospective sizing and externally supported |
| external validation | ENPP2 underpowered; ADMET arm supports C4 on four of ten sets |
| practical significance | weak |
| fit for IEEE Digital Generation | strong |
| fit for *J. Cheminform.* / *JCIM* / NeurIPS D&B | borderline to defensible accept after the matched-size and external work |

---

## 8. Final appraisal after the evaluation closed (2026-12-13)

The frozen evaluation finished at 540/540 cells and changed one thing materially: **the
residual correction fails on held-out data**, reversing from -0.0034 on development to
+0.0044 on test, both intervals excluding zero. A reviewer will ask what the paper's
constructive contribution is, and the answer is now only the metric, not the correction.

I do not think this weakens the submission, and I would say so in the response to reviewers.
The paper's thesis is that post-hoc recombination of a global and a local predictor cannot
gain cliff-specific accuracy. A pre-registered attempt to do exactly that, which looked
promising on development data and reversed on test, is the strongest evidence for that thesis
that this project produced — stronger than the oracle bound, because it is an honest failure
rather than an argument. Reporting both numbers is what makes it credible.

Two further findings sharpen the critique rather than blunting it. The per-target validation
selection **overfits**, so a fixed kernel model beats the selected one on test; this is a
concrete, citable instance of the development/test gap the paper is about. And the ratio band
is **wider than we had claimed** (1.13 to 1.30 over 22 predictors, not 1.21 to 1.26), which
forces the invariance claim into its defensible form: largely, not wholly, insensitive to the
predictor, which is still enough to defeat the metric's intended use.

The NDSE result survived the fairest test available to it. Its prospective arm, which chooses
group sizes without touching the test labels, reproduces the matched arm almost exactly. That
closes the obvious reviewer objection that the matched comparison smuggled in label
information through the subset size.

**Revised verdict.** Clear accept for IEEE Digital Generation. Defensible submission to
*J. Cheminform.*, *JCIM* or NeurIPS Datasets and Benchmarks, with the honest-failure framing
made explicit in the abstract rather than buried. The standing objections are unchanged:
the noise-distribution sensitivity of C2, the underpowered ENPP2 arm, and the fact that no
recommendation here has been shown to change a real selection outcome.

---

## 9. Appraisal after the final independent audit (2026-12-13)

Written after an audit that re-derived the provenance from the artefacts, measured the one
leakage route the project had declared closed, and read the closest prior work in the original
instead of in summary. Three things changed, one of them materially.

### 9.1 The methodology is sound, including where it was challenged

* Every molecule correspondence the frozen tables rely on was verified **by identity**, not by
  table length and a split column: 180/180 cells, 0 positional mismatches, even though 1 804 of
  the 48 714 raw SMILES strings differ from their canonical form. The positional join an earlier
  pass adopted was correct, and now it is also *shown* to be correct and asserted in code.
* The 540 frozen cells are complete, produced in **one** software environment, contain **no**
  reused pilot artefact, and agree on partition sizes across all three families. The six frozen
  artefacts in `report/` are byte-identical to the run that produced them.
* The provenance hole behind H21 is closed in code with regression tests
  (`tests/test_frozen_provenance.py`, 18 tests), and H21's own measured effect reproduces.
* The pre-registered claim N1 holds on held-out data on both protocols.
* The central NDSE comparison holds under **seven** sizing rules, including four that depend on
  no label whatever, and for **all eleven** predictors (22/22 readouts positive, 22/22 intervals
  excluding zero).

A reviewer who attacks the plumbing will not find anything. That is worth something, and it is
not where the remaining weakness lies.

### 9.2 The one material change: the constructive contribution is smaller than claimed

**The label-free statistic is prior art.** Harish (Research Square `rs-10071162/v1`, 9 July 2026)
published the neighbourhood activity dispersion over training neighbours, on these same 30
MoleculeACE targets, five months before this work, with code and data. Five of this project's
results are replications of his, including the dispersion-error correlation (0.28 against our
0.284), the inversion of the similarity-based applicability domain on cliffs, the failure of
ensemble variance to concentrate cliffs, the ordering of conformal interval scales, and the
graph-model comparison. Replication has value and will be reported as replication; priority is
his.

**And dispersion is not even the best member of its family for the purpose this project uses it
for.** At matched group size, with identical predictions and leakage-free sizing, random-forest
**ensemble variance** separates error nominally better than dispersion on both protocols, with
the difference unresolvable after multiplicity control, and nearest-neighbour similarity is
indistinguishable from it. Ten of sixteen label-free signals beat the cliff label.

Taken together, section 2's scorecard entry for the metric contribution has to come down.
**What survives is the comparison, not the metric**: nobody has put a label-free axis and the
benchmark's label-conditioned cliff subset on the same footing and asked which separates error
better. That question is answered here, robustly, and the answer explains itself through the
selection theory the project already has. A reviewer will accept that as a contribution. A
reviewer will not accept "we propose NDSE", and the paper must not say it.

Paradoxically the critique is *stronger* for this. The cliff subset now loses, significantly and
after multiplicity correction, to ten of the sixteen label-free signals tested, including two
textbook reliability estimators, rather than to one bespoke statistic of the authors' own
devising. That is a much harder finding to dismiss as an artefact of a tailored metric.

### 9.3 Smaller corrections that a careful reviewer would have found

* The accusation that Hu et al. contradict their own claim about test information is
  **withdrawn**: their sentence is about the reference pool, and they say plainly that
  construction uses ground-truth labels offline. Their severity *is* conditioned on the
  evaluated label — that part was right, and it is the part worth keeping. Their Q4/Q1 is of
  MAE, not RMSE, and only FreeSolv overlaps our external sets, so "the comparison is direct"
  was too strong.
* The cliff-label leak this audit quantified (`RESEARCH_HISTORY.md` H24) is also reported by
  Alamri et al. 2026, who withdraw 9.7% of training cliff labels on the same grounds. It is a
  verification, not a discovery.
* The external ADMET read-out had **no saved code**, contradicting the reproducibility claim.
  It is now regenerated from stored artefacts and reproduces to `rtol = 1e-9`.
* A pre-registered **secondary** endpoint had gone unreported and **fails**: error is not
  monotone across h quartiles on any of the four external datasets.
* H23's phrase "the ratio band is 1.13 to 1.30" is the official protocol only; including the
  scaffold protocol the band is 1.08 to 1.30. `FINDINGS.md` section 4 states it correctly per
  protocol; H23's one-line summary does not.

### 9.4 Revised verdict

The standing objections of section 5 are unchanged and are joined by one more: **the
constructive statistic is not new, and the project's own comparison shows a standard
uncertainty estimator doing the same job**.

* **IEEE Digital Generation: clear accept**, on the critique plus the comparison, provided the
  prior art is cited properly in the introduction rather than in a late related-work paragraph.
* ***J. Cheminform.* / *JCIM* / NeurIPS D&B: defensible, borderline.** The deciding factor is
  whether the paper is framed as *the metric is the finding* — invariance, selection theory,
  affine bound, and a matched-size demonstration that the benchmark's own subset is a worse
  stratification of error than ten of sixteen label-free alternatives — or as a method paper
  proposing NDSE. The first is publishable. The second will be rejected on Harish alone, and
  the reviewer who finds him will not be gentle about it.

The honest-failure material (the residual correction reversing sign on held-out data, the
amplification prediction refuted by its own test, the two pre-registered endpoints that failed)
remains the project's strongest credibility asset and belongs in the abstract.
