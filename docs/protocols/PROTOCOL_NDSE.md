# Pre-registered protocol: a prospective replacement for cliff RMSE

Written 2026-12-13, before the metric below was computed for any method. The definition
is fixed by the theory in `docs/reports/FINDINGS.md` sections 4 and 5 and is not tuned.

## 1. Why a replacement is needed

Cliff RMSE conditions on the label being predicted: a molecule enters the subset because
some structurally similar molecule has a potency differing by more than one log unit.
Two consequences follow from our completed work. The subset error inflates for reasons
unrelated to model quality, and the inflation's size depends on the cliff fraction rather
than on the model (r = -0.37 to -0.52 across three external implementations). And the
subset cannot be identified prospectively, so a chemist holding only structures cannot
act on it.

## 2. Definition

For a test molecule x, let N_k(x) be its k nearest **fitting** molecules under Tanimoto
similarity on the reference 2048-bit ECFP, with weights w_j proportional to
max(T(x, x_j), 1e-8)^4 normalised to sum to one. Define the neighbourhood label
dispersion

&nbsp;&nbsp;&nbsp;&nbsp;**h(x) = sqrt( sum_j w_j ( y_j - mu(x) )^2 )**,&nbsp;&nbsp; mu(x) = sum_j w_j y_j,

over k = 16. h uses the test molecule's **structure** and the **fitting labels** only. It
never uses the test molecule's own label, so it is computable before any measurement.

**Neighbourhood-Dispersion-Stratified Error (NDSE).** Partition the test set of each
target into quartiles of h and report RMSE within each. The headline summary is the
**top-quartile RMSE**, the error on the quarter of molecules whose neighbourhoods are
most heterogeneous. Counts per stratum are always reported.

## 3. Pre-registered claims and decision rules

| # | claim | confirmed if |
|---|---|---|
| N1 | NDSE separates difficulty | macro RMSE increases monotonically across h quartiles, for the base model, on both protocols |
| N2 | NDSE is not a relabelled cliff metric | the method ranking under top-quartile NDSE differs from the ranking under cliff RMSE by at least one adjacent swap among the top five methods, or Spearman rank correlation between the two rankings is below 0.9 |
| N3 | NDSE is prospective by construction | h is computed without the evaluated label; verified by construction, not by experiment |
| N4 | NDSE inherits less selection inflation | the ratio of top-quartile to bottom-quartile RMSE is **not** predicted by the cliff fraction across targets, unlike the cliff/non-cliff ratio which is |

N2 has no preferred outcome. If the rankings coincide, NDSE is still preferable on
prospectivity grounds but adds no discriminative content, and that will be stated.
N4 is the substantive test: it asks whether the replacement is free of the defect that
motivated it.

## 4. Data discipline

h is read from the already-stored `per_molecule.csv` of the frozen difficulty family,
which recorded `local_dispersion_16` on the test partition. It is joined by canonical
SMILES to the frozen fingerprint `predictions.csv`, whose cells use the identical split.
No model is refitted. Aggregation, intervals and clusters follow `PROTOCOL.md` section 4.

The comparison of rankings in N2 is **exploratory**, because the cliff-RMSE ranking of the
fingerprint methods has already been inspected in this project. It is labelled as such.
N1 and N4 involve quantities not previously computed.

---

## 5. Declared external arm, fixed 2026-12-13 before any external number was computed

The within-benchmark result is well powered (30 targets, two protocols, three seeds) but
is not independent: it uses the same 30 targets the diagnostic work is built on. An
independent arm is therefore declared here.

**Data.** The ten ADMET regression sets of the DeepDelta benchmark as redistributed with
ACANet (Zenodo 10.5281/zenodo.20608055): Caco2, FUBrain, FreeSolv, HalfLife, HemoTox,
HepClear, MicroClear, RenClear, Sol, VDss; 253 to 1321 molecules each, 8 460 in total.
These are physicochemical and pharmacokinetic endpoints, not target potency, so they
share no target, no assay and no measurement campaign with MoleculeACE. This is also the
property domain used by the closest prior work (Hu et al., arXiv:2605.17265), which makes
the comparison to it direct.

**Pipeline.** Unchanged. Each set is mapped into the benchmark's column convention, cliff
labels are computed with the published three-channel similarity rule and a strict tenfold
gap on the property scale, one 80/20 split with seed 42, then the existing official
fit/validation/calibration scheme and the existing SVR. No hyperparameter is retuned for
these data.

**Primary endpoint, fixed now.** The paired difference, per dataset, between the
label-free matched-size ratio (RMSE of the hardest fraction by h divided by RMSE of the
rest, where the fraction equals that dataset's own cliff fraction) and the
label-conditioned ratio (cliff RMSE divided by non-cliff RMSE), aggregated over the ten
sets with a percentile bootstrap. **Predicted positive**, by transfer from the benchmark
result of +0.247 (official) and +0.118 (scaffold).

**Secondary.** Monotonicity of error across h quartiles per dataset, and the share of
cliff compounds falling inside the h-hard subset.

**Interpretation limits fixed now.** Ten datasets give a bootstrap over ten units, so only
a sizeable effect is resolvable. ADMET endpoints have different noise characteristics from
Ki, and "cliff" on a solubility scale is a formal construction rather than a
pharmacological one. A confirmation here supports the generality of the stratification, not
of any claim about activity cliffs specifically. A failure to resolve is to be reported as
a failure to resolve, not as a refutation.

---

## 7. What is label-free, and what is not (added 2026-12-13, before the arm below was run)

This distinction was blurred in the first write-up of the matched-size result and is fixed
here explicitly, because conflating the two would overstate what the experiment shows.

**The difficulty statistic uses no test label.** h(x) is the similarity-weighted standard
deviation of the k = 16 nearest *fitting* labels. For a test molecule it consumes that
molecule's structure and the training labels only. Its value is computable before the
molecule is ever assayed, and nothing about its construction changes if the test labels are
withheld. This is the property that distinguishes it from the cliff label and from the
severity score of Hu et al. (arXiv:2605.17265), and it holds in every arm below.

**The matched-size experiment nevertheless uses the test labels to fix the group size.**
For each cell the hard subset by h is given exactly as many molecules as that cell's cliff
subset holds, and the cliff subset's size is a function of the test labels, since the cliff
label is defined by potency ratios among similar pairs including the test compounds. So
although no test label enters the *ranking*, one enters the *cut point*.

That is deliberate and necessary for its purpose. The arm exists to answer a comparison
question — does a label-free ranking separate error better than a label-conditioned one when
the contrast shape is held fixed — and the only way to answer it fairly is to hold subset
size equal, which requires knowing the size. **It is a measurement device, not a deployable
workflow, and it must not be described as a prospective selection procedure.**

### 7.1 A genuinely prospective arm, declared here before computation

To separate the two notions, a second arm fixes the hard fraction for each target as the
cliff fraction among that target's **non-test** molecules, which is known before any test
assay. No test label enters at any point, sizing included. Subset sizes then do not match
the cliff subset exactly, which is the honest cost of prospectivity.

* **Primary quantity.** Mean over targets of (ratio_h_prospective - ratio_cliff), seeds
  averaged within a target first, cluster bootstrap over the 12 shared-molecule clusters,
  20 000 draws, seed 42, size-weighted to match the mean-over-targets estimand.
* **Declared before running.** A positive interval excluding zero means the label-free axis
  separates error better even when its cut point is chosen prospectively. An interval
  spanning zero means the matched result depends on knowing the size, and the deployable
  claim is then weaker than the comparison claim. Both outcomes will be reported, and the
  matched arm will not be substituted for the prospective one if the latter is weaker.
* **Reported together, never merged.** Every table carries a flag saying whether a quantity
  used the test labels for sizing (`uses_test_labels_for_sizing`), so the two can never be
  quoted interchangeably.

Implementation: `src/activity_cliff/analysis/ndse_analysis.py`, arms `matched_observed` and `prospective`.

---

## 8. Correction to section 7.1, written 2026-12-13 after the final independent audit

Section 7.1 declares a "genuinely prospective arm" that fixes the hard fraction from the
cliff fraction among a target's **non-test** molecules, and asserts that "no test label
enters at any point, sizing included". **That assertion is false as implemented**, and the
protocol is corrected here rather than quietly amended.

The published `cliff_mol` column is computed by the benchmark over the whole dataset: a
molecule is labelled a cliff compound when *any* molecule in the file forms a qualifying pair
with it, and that partner may lie in the test partition. The mean of that column over non-test
molecules is therefore a function of test potencies. Measured over all 180 frozen cells
(`src/activity_cliff/audit/audit_cliff_label_leakage.py`): 2.97% of non-test molecules carry a label that only a test
partner supports, the published non-test fraction is inflated by +0.0296 on average, and the
largest per-cell bias is +0.0769. `docs/reports/LEAKAGE_AUDIT.md` section F had already recorded the general
property of the benchmark; section 7.1 was written as though it did not apply to the sizing.

**Corrected definitions, used from now on.**

* `prospective_published` — the quantity section 7.1 actually computed. Flagged `indirect`.
  Retained for comparability with the earlier tables. **Not to be described as prospective.**
* `prospective_restricted` — the same quantity with the cliff labels recomputed from the
  three-channel pair rule applied **only within the non-test subset**, so no test activity
  reaches the group size by any route. Flagged `none`. **This is the deployable arm.**
* `fixed_f` for f in {0.20, 0.25, 1/3, 0.50} — sizes fixed a priori, independent of every
  label, as section 2's quartile convention already implies. Flagged `none`.

**Outcome, decided by the rule section 7.1 laid down.** The primary quantity under the
corrected arm is +0.2617 [+0.1305, +0.3695] on the official protocol and +0.1603
[+0.1003, +0.2125] on the scaffold protocol, both excluding zero, and every fixed fraction
agrees. The declared reading therefore applies: *the label-free axis separates error better
even when its cut point is chosen prospectively*, and the matched arm is not substituted for
the prospective one.

## 9. Two further protocol facts recorded here, 2026-12-13

**N1 was verified on the frozen test partition** and holds: macro RMSE rises monotonically
across h quartiles on both protocols (official 0.4994 / 0.6097 / 0.7096 / 0.8840, Q4/Q1 1.770;
scaffold 0.6122 / 0.7381 / 0.8362 / 0.9620, Q4/Q1 1.571), with 23 of 30 and 22 of 30 targets
individually monotone.

**The section-5 secondary endpoint fails externally.** Monotonicity of error across h quartiles
holds on 0 of the 4 usable ADMET datasets. This was computed in the original run and not
reported; it is reported now. The section-5 primary endpoint holds under both matched
(+0.3256 [+0.1404, +0.4387]) and leakage-free prospective (+0.3583 [+0.1351, +0.5255]) sizing.

## 10. Prior art acknowledged, 2026-12-13

The statistic in section 2 is **not new**. K. Harish, Research Square `rs-10071162/v1`
(9 July 2026), defines the unweighted neighbourhood activity dispersion over a test compound's
nearest training compounds, describes it as computable before any assay, and evaluates it on
these same 30 targets. Random-forest ensemble variance, a standard reliability estimator,
separates error at least as well as h on both protocols in our own matched-size comparison.
What this protocol tests that is not in the prior literature is the **matched-size contrast
between a label-free axis and the benchmark's label-conditioned cliff subset**; the statistic
itself must be cited, not claimed. See `docs/reports/FINDINGS.md` section 10.3 and `docs/reports/RESEARCH_HISTORY.md` H25.
