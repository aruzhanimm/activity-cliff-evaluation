# Mathematical derivations

Every step written out, with the assumptions stated where they are used rather than collected
in a footnote. The two main derivations (§1–§3 and §4) were re-derived independently during the
final audit and are correct as published; §5 is the elementary bound behind the collision floor.

Notation: `φ` and `Φ` are the standard normal density and distribution function. All potencies
are on the `pKᵢ` scale, `y = 9 − log₁₀(c / nM)`, so the benchmark's "more than tenfold
difference in concentration" is exactly a difference of more than one unit in `y`.

---

## 1. Why conditioning a subset on the predicted label inflates that subset's error

### 1.1 Setup

Take a pair of molecules `i, j` that the benchmark's similarity rule calls similar. Write

&nbsp;&nbsp;&nbsp;&nbsp;`y_i = μ + e_i`,&nbsp;&nbsp;`y_j = μ + e_j`,&nbsp;&nbsp;`e_i, e_j ~ N(0, σ²)` independent,

and let the predictor return `μ` for both, so its error on molecule `i` is exactly `e_i`.

**A1 (local constancy).** The regression function is constant over a similar pair, so the two
molecules share one `μ`. Any true structure–activity discontinuity is excluded *by assumption*;
that is the point of the construction, which asks what a landscape with no discontinuity would
produce.

**A2 (Gaussian, independent noise).** `e_i ⟂ e_j`, both `N(0, σ²)`. `σ` absorbs measurement error
and any residual local variation. §6 reports what happens when this is relaxed.

**A3 (unbiased predictor).** The predictor recovers `μ` exactly. §3 relaxes this by adding a
cliff-independent model error.

The benchmark declares the pair a cliff pair when `|y_i − y_j| > τ`, with `τ = 1`.

### 1.2 The key change of variables

Let

&nbsp;&nbsp;&nbsp;&nbsp;`u = e_i − e_j`,&nbsp;&nbsp;`v = e_i + e_j`,&nbsp;&nbsp;so&nbsp;&nbsp;`e_i = (u + v)/2`.

Then `u, v` are jointly Gaussian with `Var(u) = Var(v) = 2σ²` and

&nbsp;&nbsp;&nbsp;&nbsp;`Cov(u, v) = Var(e_i) − Var(e_j) = σ² − σ² = 0`,

so **`u` and `v` are independent** (uncorrelated jointly Gaussian variables are independent —
this step needs A2, and fails for non-Gaussian noise). The cliff event is `|y_i − y_j| = |u| > τ`,
which constrains `u` alone and leaves the distribution of `v` untouched. This is the whole
mechanism: selection acts on the *difference*, and the error being measured is *half the
difference plus half an unconstrained sum*.

### 1.3 The conditional second moment

Because `v | {|u| > τ}` has the same law as `v`,

&nbsp;&nbsp;&nbsp;&nbsp;`E[e_i² | cliff] = ¼ E[(u + v)² | |u| > τ] = ¼ ( E[u² | |u| > τ] + 2 E[u|…] E[v] + E[v²] )`
&nbsp;&nbsp;&nbsp;&nbsp;`= ¼ ( E[u² | |u| > τ] + 2σ² )`,

using `E[v] = 0` and `E[v²] = 2σ²`.

For `u ~ N(0, s²)` with `s = σ√2`, put `a = τ / s = τ / (σ√2)`. The second moment of a symmetric
two-sided truncation is

&nbsp;&nbsp;&nbsp;&nbsp;`E[u² | |u| > τ] = s² ( 1 + a φ(a) / (1 − Φ(a)) ) = 2σ² (1 + Q)`,&nbsp;&nbsp;`Q := a φ(a) / (1 − Φ(a))`.

*Proof of the truncated moment.* By symmetry `E[u² | |u| > τ] = E[u² | u > τ]`. With
`z = u/s ~ N(0,1)` and `p⁺ = 1 − Φ(a)`,
`E[z² | z > a] = (1/p⁺) ∫_a^∞ z² φ(z) dz`. Integrating by parts with `z φ(z) = −φ'(z)` gives
`∫_a^∞ z² φ(z) dz = [−z φ(z)]_a^∞ + ∫_a^∞ φ(z) dz = a φ(a) + p⁺`, hence
`E[z² | z > a] = 1 + a φ(a)/p⁺ = 1 + Q`. Multiply by `s²`. ∎

Substituting,

> **(F2)**&nbsp;&nbsp;`E[e_i² | cliff] = ¼ ( 2σ²(1 + Q) + 2σ² ) = σ² (1 + Q/2)`.

`Q > 0` for every finite `τ`, so conditioning always inflates, and `Q → 0` as `τ → 0`.

### 1.4 The cliff fraction

&nbsp;&nbsp;&nbsp;&nbsp;`p := P(|u| > τ) = 2(1 − Φ(a))`.

### 1.5 From absolute to relative: the ratio the field actually reports

Benchmarks report cliff error against **non-cliff** error, not against overall error. The
unconditional second moment is `E[e_i²] = σ²`, and the law of total expectation gives

&nbsp;&nbsp;&nbsp;&nbsp;`σ² = p · σ²(1 + Q/2) + (1 − p) · E[e_i² | non-cliff]`,

so

&nbsp;&nbsp;&nbsp;&nbsp;`E[e_i² | non-cliff] = σ² ( 1 − p(1 + Q/2) ) / (1 − p)`.

Dividing and taking the square root:

> **(F3)**&nbsp;&nbsp;`RMSE_cliff / RMSE_noncliff = sqrt[ (1 + Q/2)(1 − p) / (1 − p(1 + Q/2)) ]`.

Note the complement is handled **by subtraction from the unconditional moment**, which is exact:
"non-cliff" is itself a selection event (every pair of a molecule fails the test), and subtraction
accounts for it without needing its own truncated moment. `σ` cancels, so the ratio depends on
`σ` only through `a = τ/(σ√2)`: the ratio is a function of the signal-to-threshold ratio alone.

**Sanity checks.** As `τ → 0`: `p → 1`, `Q → 0`, and both sides → 1. As `τ → ∞`: `p → 0` and the
ratio → `sqrt(1 + Q/2) → ∞`. Monte Carlo reproduces F3 to three decimals.

**Magnitude.** A pure-noise null matching the observed cliff fraction of 0.381 gives ratios of
**1.62 to 2.35**, *above* the observed 1.21. Selection on noise alone **over-predicts** the gap,
because an idealised predictor carries no error of its own. That is what §3 repairs.

---

## 2. What F2 and F3 assume, and where each assumption is used

| assumption | used in | relaxed in |
|---|---|---|
| **A1** local constancy over a similar pair | §1.1, to give the pair one `μ` | not relaxed; it is the null being tested |
| **A2** Gaussian independent noise | §1.2, for `Cov(u,v) = 0 ⟹ independence`; §1.3, for the truncated moment | §6: ten assumption sets, including Student-*t*, a Gaussian mixture, lognormal heteroscedasticity and neighbour correlation |
| **A3** unbiased predictor | §1.1, so the error *is* `e_i` | §3, by adding `f ~ N(0, σ_f²)` |
| **A4** degree one — a molecule has exactly one similar partner | implicitly in §1.4, where `p` is a single-pair probability | §3.2, by integrating over the measured degree distribution |
| **A5** errors at distinct pairs are independent | §3.2, in the quadrature | not relaxed; molecules are shared between pairs, so this is an approximation |

A2 is the load-bearing one. Under heavy-tailed noise the cross-target correlation collapses from
0.761 to 0.053 (§6), which is why the account is presented as *sufficient* rather than
*established*.

---

## 3. Predicting the ratio without fitting it to the ratio

### 3.1 Adding model error

A real predictor carries its own error. Let the total error be `e_i + f_i` with
`f_i ~ N(0, σ_f²)` independent of the cliff event, so `RMSE² = σ² + σ_f²`. The cliff event still
constrains only `u`, so

&nbsp;&nbsp;&nbsp;&nbsp;`E[(e_i + f_i)² | cliff] = σ²(1 + Q/2) + σ_f²`,

and F3 becomes

> **(F3′)**&nbsp;&nbsp;`ratio = sqrt[ ( σ²(1+Q/2) + σ_f² ) (1 − p) / ( σ² + σ_f² − p(σ²(1+Q/2) + σ_f²) ) ]`.

Model error dilutes the inflation, which is why the pure-noise null over-predicts. Fitting
`σ`, `σ_f` and a neighbourhood size reproduces all three observables at `σ = 0.325–0.350`,
`σ_f ≈ 0.60` and a neighbourhood of 20–34 — but that is three free parameters, so §3.2 removes
two of them.

### 3.2 Measuring the degree distribution instead of fitting it

A molecule is a cliff compound if **any** of its `d` similar partners differs by more than `τ`.
Conditioned on a molecule's own error component `e_i`, the partners' errors are independent, so
writing `g(e) = P(|e − e'| ≤ τ)` for a single partner, the molecule is non-cliff with probability
`g(e)^d`. Hence, with `D` the measured degree distribution,

> **(F4)**&nbsp;&nbsp;`p = 1 − E_D E_e [ g(e)^D ]`,&nbsp;&nbsp;
> `E[e² | cliff] = E_D E_e [ e² (1 − g(e)^D) ] / p`,

and the non-cliff moment follows by subtraction as in §1.5. Both outer expectations are evaluated
by **Gauss–Legendre quadrature** over `e` and by summation over the empirical degree
distribution. The degree distribution is **measured**, not fitted. Two scalars are calibrated
per target: `σ` is solved so that the predicted `p` equals that target's observed cliff
fraction **exactly**, and the model-error variance then follows as `σ_f² = MSE − σ²` from that
target's observed mean squared error. The ratio is therefore **predicted without being fitted
to the ratio** — which is the claim — rather than free of all calibration.

The degrees are measured, not assumed: the consensus graph is rebuilt from the structures under
the benchmark's own three-channel rule, giving **mean 5.27 neighbours, median 3, and 22% of
molecules with no neighbour at all** (per-target mean degree 0.85 to 12.23). Zero-degree molecules
matter: they can never be cliff compounds, and an earlier Monte-Carlo version that ignored them
over-predicted the ratio by +0.115.

**Result** (`results/descriptive/dev_degree_null.csv`, 30 of 30 targets solved): predicted ratio **1.2733**
against observed **1.2411**, signed residual **+0.0322** (2.6% of the observed value), mean
absolute residual 0.1226, correlation with the per-target observed ratio **+0.761** (p < 0.0001),
implied noise median **0.525** log units (IQR 0.504–0.550) against **0.514** measured from ChEMBL
replicate pairs.

**On data the account was never fitted to** (`results/extension/mtac_theory_by_stratum.csv`,
19 targets new to this project): predicted **1.26684** against observed **1.25828**, signed
residual **+0.00857**, mean absolute residual **0.2131**. The per-target correlation does **not**
transfer — Pearson **+0.114** (p = 0.64) against +0.761 here, Spearman +0.274 against +0.396 —
and the pooled figure across all 32 staged targets, a residual of −0.0031, is a cancellation
between strata that over-predict by +0.115 and under-predict by −0.111. The implied noise does
transfer: 0.511 against 0.514 measured.

So the account reproduces the *level* of the ratio on independent targets and does not predict
which targets have high ones. §3.3 is written in terms of the level and is unaffected; a reading
that treats the 0.761 as a validated per-target noise model is not supported.

### 3.3 What this licenses

A landscape containing **no** structure–activity discontinuity anywhere reproduces the observed
cliff fraction, the observed ratio and the observed overall error simultaneously. Therefore the
ratio **cannot by itself be read as evidence of discontinuity**. It does *not* follow that real
cliffs are noise, that selection is the cause, or that any share of the gap is attributable to it.
See `CONTRIBUTIONS.md` §4 for the full list of reasons.

---

## 4. The affine-recombination bound

### 4.1 The one-parameter family

Let `f` be a fitted model and `μ` the similarity-weighted mean of the `k = 16` nearest fitting
labels. Consider amplifying the model's departure from its neighbourhood:

&nbsp;&nbsp;&nbsp;&nbsp;`y_λ = f + λ (f − μ)`.

On an evaluated set `S`, write `r = y − f` (the residual) and `d = f − μ` (the deviation). The
new residual is `y − y_λ = r − λ d`, so

> **(F5)**&nbsp;&nbsp;`MSE_S(λ) = mean_S[(r − λd)²] = MSE_S(0) − 2λ C_S + λ² V_S`,
> &nbsp;&nbsp;`C_S = mean_S[r d]`,&nbsp;&nbsp;`V_S = mean_S[d²]`.

This is a parabola in `λ`, minimised at

&nbsp;&nbsp;&nbsp;&nbsp;`λ*_S = C_S / V_S`,&nbsp;&nbsp;`MSE_S(λ*) = MSE_S(0) − C_S²/V_S`.

Two consequences used in the paper. First, at `λ = 0` the derivative is `−2C_S`, so if
`C_S ≈ 0` the base model is already at the optimum of this family on `S` and **no amplification
helps, in either direction**. Second, the attainable gain is `C_S²/V_S`, a single number that can
be read off the data without fitting anything.

**Measured on the frozen test partition** (90/90 cells per protocol):

| subset | `λ*`, official | `λ*`, scaffold |
|---|---|---|
| cliff | **+0.024** [−0.139, +0.194] | **−0.288** [−0.408, −0.182] |
| non-cliff | −0.307 [−0.413, −0.249] | −0.309 [−0.435, −0.238] |
| all | −0.204 [−0.282, −0.149] | −0.296 [−0.411, −0.225] |

with `C_cliff ≈ −0.003` (official). Inside the cliff subset the model's departure from its
neighbourhood is **uncorrelated** with the label's departure, so there is nothing to amplify.
On the scaffold protocol `λ*_cliff` is significantly *negative*: the best move is to shrink
*toward* the neighbourhood mean, the opposite of the pre-registered prediction.

**Do not quote an "exchange rate".** At `λ = 0` the cliff error is stationary, so any ratio of
derivatives divides by approximately zero and the printed value is an artefact.

### 4.2 Widening to the full affine family, with oracle coefficients

Now allow the best affine combination

> **(F6)**&nbsp;&nbsp;`ŷ = a f + b μ + c`, with `(a, b, c)` fitted by ordinary least squares
> **directly on the evaluated subset** — which no legitimate method may do.

This is the strongest member of the family: it upper-bounds everything a post-hoc recombination of
these two predictors could achieve, including every global/local blend and every residual
correction of the form used in this project. Measured on the frozen test partition, the oracle
gains **4.01%** of cliff RMSE on official and **6.56%** on scaffold — and gains **3.32%** and
**5.00%** on the *non-cliff* subset. The attainable gain is therefore **not cliff-specific**: it
is ordinary recalibration.

### 4.3 Scope, stated narrowly

This bounds **affine recombinations of two specific predictors** — a global fingerprint model and
a similarity-weighted local mean — with free coefficients fitted by an oracle on the evaluated
subset. It covers this project's own residual corrections and the global/local blends they belong
to. It does **not** bound: non-linear post-hoc corrections; corrections that read additional
inputs; per-molecule or per-stratum coefficients; or anything learned during training. It is a
result about one family, verified on one benchmark, **not an impossibility theorem for cliff
prediction**. [hu2026cliffsplit] reduce the cliff-to-smooth gap by up to 30% with a train-time
reweighting, and [cui2026acanet] dominate their own fingerprint baseline on both subsets, which
are published demonstrations that new information can help even when recombining old information
cannot.

---

## 5. The representation-collision floor

For a representation `φ` and any **deterministic** predictor `f = g ∘ φ`, `f` emits one value per
equivalence class of `φ`. On an evaluated set `T`, the best any such predictor can do is predict
each class's mean, so

> **(F1)**&nbsp;&nbsp;`MSE_T(f) ≥ (1/|T|) Σ_g |g ∩ T| · Var(y over g ∩ T)`,

with equality for the oracle class-mean predictor. The bound is driven entirely by collisions —
distinct molecules receiving an identical whole vector — holds for every deterministic model whose
input is exactly `φ(x)`, and does **not** extend to a model reading anything further (a graph, a
3-D structure, an assay profile).

Measured over the whole dataset, independently re-derived from raw structures and asserted against
the stored values at 1e-12 (`results/descriptive/table_representation_floors.csv`):

| representation | collision groups | RMSE floor, test | floor on the cliff subset |
|---|---|---|---|
| MACCS (166 keys) | 5 446 | 0.1120 | 0.1191 |
| ECFP r=1, 2048 bits, binary | 2 409 | 0.0441 | 0.0448 |
| **ECFP r=2, 2048 bits, binary** (in use) | **308** | **0.0080** | **0.0046** |
| ECFP r=2, counts | 79 | 0.0044 | 0.0017 |
| ECFP r=3, binary | 80 | 0.0015 | 0.0005 |
| descriptors / canonical graph | 0 | 0 | 0 |

Against an observed cliff RMSE near 0.78 the floor for the configuration in use is 0.0046, and 26
of 30 targets have a floor of exactly zero. **Collisions do not explain cliff error.** A
molecule-level collision is not a bit-level collision; conflating the two would be an error.

---

## 6. Robustness of the noise assumption (A2)

Across ten assumption sets — Student *t* with 3 and 5 degrees of freedom, a 90/10 Gaussian
mixture, lognormal heteroscedasticity, neighbour correlations of 0.3 and 0.6, and cliff-dependent
model error — the **implied noise level is stable**, with the median `σ` between **0.456 and
0.559** log units (`results/descriptive/selection_robustness_summary.csv`).

The **ratio prediction is not stable**. Under heavy-tailed noise the cross-target correlation
collapses from 0.761 to 0.053 and the predicted ratio inflates to 1.83. The bioactivity literature
indicates heavy tails are realistic. This is the single largest weakness of §1–§3 and must be
stated wherever the theory is presented.

---

## 7. Inference across targets

Not a derivation, but the statistical convention every interval in the package follows.

1. **Seeds are averaged within a target** before any across-target statistic, so repeated seeds
   never inflate the apparent sample size. Seed-to-seed spread is reported separately.
2. **Targets are clustered** by shared molecules: an edge joins two targets sharing more than 10%
   of the smaller compound set, and clusters are the connected components. The 30 targets form
   **12 clusters** of sizes 7, 6, 4, 3, 2, 2 and six singletons.
3. **The bootstrap resamples whole clusters**, 20 000 draws, seed 42, and each draw's statistic is
   the **size-weighted** mean `Σ_c Σ_{t∈c} x_t / Σ_c |c|`, so the interval brackets the
   **mean over targets**, matching the point estimate. Using equal cluster means instead would
   estimate a different quantity: for the Tanimoto-SVR comparison the mean over targets is
   −0.0228 while the mean of cluster means is −0.0295. Both are reported in the CSVs
   (`cluster_ci_*` and `equal_cluster_ci_*`); only the first is quoted.
4. **Two-sided p-values** are read from the same bootstrap distribution as
   `2 · min(P(draw ≤ 0), P(draw ≥ 0))`.
5. **Multiplicity** across the family of sixteen label-free signals is corrected by **Holm** and,
   alongside, by **Benjamini–Hochberg**. Reported results use the Holm level, which is the
   stricter.
