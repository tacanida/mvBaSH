# Best-subset diagnostic: where is exact recovery lost?

Scripts: `diagnose_subsets.R` (fits; results in `diagnose_subsets.rds`, log in
`diagnose_subsets.log`) and `summarize_diagnose_subsets.R` (all tables; full
output in `diagnose_subsets_summary.md`, per-SNP scores in
`diagnose_subsets_scores.rds`). 40 datasets per setting, 30 min on 22 cores.

## Design

Settings 1–4 are the datasets of `benchmark_subsets.R` (same seeds; the
current rule's exact recovery on all causal SNPs matches that benchmark to
within 0.5 points). In all six settings n = 500, p = 100, ρ_Y = 0.66,
σ²_Y = 8 and true subset sizes are uniform on 1..q. Settings 5–6 replace the
simulator's effects b ~ N(0, s²Σ) by independent effects
b ~ N(0, s² diag(Σ)).

For every causal SNP the posterior over its non-empty trait patterns, given
inclusion, is estimated in four ways:

| estimator | what it is |
|---|---|
| freq_short | pattern frequencies, 1 chain × 3000 iterations (current package) |
| rb_short | Rao–Blackwellised: exact enumerated conditional over all 2^q patterns of row j (b_j integrated out), averaged over 500 thinned draws of the same run |
| freq_long | pattern frequencies, 4 chains × 15000 iterations (5000 burn-in) |
| rb_long | Rao–Blackwellised on the long run (reference) |
| oracle_full / oracle_diag | b_j integrated out under N(0, s²Σ) / N(0, s² diag Σ), with every other effect, Σ and s² at the generating values |

Priors applied to each posterior, by reweighting with p_new / p_old (p_old =
the model's Binomial prior at the posterior mean of π_ω): **model** (none),
**uniform** over patterns (the `bayes_factor` rule), **true** (size uniform
on 1..q, uniform within size), **eb** / **eb_pool** (size distribution
estimated by EM from the SNPs selected at BFDR 10% in one dataset / in all
datasets of a setting). Rules: **map**, **median** (Hamming loss),
**size_first** (most probable size, then most probable pattern of that size)
and **jaccard** (maximise expected Jaccard).

Scores below are for causal SNPs selected at BFDR 5% (28, 96, 254, 129, 128,
145 SNPs per setting). With about 130 SNPs, the standard error of an exact
recovery rate near 0.4 is about 4 points, so single-setting differences under
about 8 points are noise. Setting 1 (28 SNPs) is especially noisy.

## Results

### 1. Monte Carlo error: total-variation distance to rb_long

| setting | freq_short | rb_short | freq_long | between chains (long) |
|---|---|---|---|---|
| q4, s²=0.015, 5/5 | 0.133 | 0.131 | 0.008 | 0.043 |
| q4, s²=0.05, 5/5 | 0.104 | 0.100 | 0.009 | 0.034 |
| q4, s²=0.05, 10/3 | 0.058 | 0.052 | 0.011 | 0.026 |
| q6, s²=0.05, 5/5 | 0.072 | 0.062 | 0.014 | 0.039 |
| q4, indep | 0.062 | 0.059 | 0.009 | 0.029 |
| q6, indep | 0.065 | 0.052 | 0.016 | 0.039 |

The short run's pattern probabilities are 0.06–0.13 (TV) away from the long
run's. Rao–Blackwellising the short run removes almost none of that, so the
error is not within-iteration sampling noise. It comes from slow mixing of
the rest of the chain. Even 10000-iteration chains disagree with each other by
0.03–0.04.

**Cause: s² and π_ω mix very slowly.** Four extra short fits of setting 2
(seeds 2001–2004) gave:

| | s² | π_ω |
|---|---|---|
| ESS out of 2000 draws | 14–38 | 6–14 |
| lag-1 autocorrelation | ≈ 0.98 | |
| posterior sd within a dataset | | 0.15–0.27 |
| posterior mean across datasets | 2–6× the true value (≈ 0.018 on the standardized scale) | 0.34–0.85 |

The s² update uses all p·q effects, and the π_ω update uses all p·q
indicators. About 95% of each are draws from their prior (Kuo–Mallick
pseudo-prior draws for excluded cells). Each update is therefore dominated by
values that were drawn given the previous s² or π_ω.

### 2. Exact recovery, MAP rule

| setting | freq_short, model | rb_long, model | oracle_full, model | oracle_full, true | oracle_diag, true |
|---|---|---|---|---|---|
| q4, s²=0.015, 5/5 | 0.429 | 0.464 | 0.464 | **0.714** | 0.393 |
| q4, s²=0.05, 5/5 | 0.417 | 0.417 | 0.510 | **0.531** | 0.417 |
| q4, s²=0.05, 10/3 | 0.469 | 0.465 | 0.508 | **0.508** | 0.469 |
| q6, s²=0.05, 5/5 | 0.372 | 0.380 | 0.403 | **0.450** | 0.349 |
| q4, indep | 0.336 | 0.359 | 0.352 | 0.391 | **0.469** |
| q6, indep | 0.241 | 0.248 | 0.207 | 0.276 | **0.317** |

* **Perfect mixing buys almost nothing on average.** The long run is within
  0–4 points of the short run. The 0.06–0.13 TV error moves probabilities but
  rarely changes the MAP pattern.
* **Not knowing the other effects (LD, Σ, s²) costs 0–9 points** with
  Σ-correlated effects, and nothing with independent effects. Compare
  rb_long with oracle_full under the same model prior.
* **The pattern prior is worth 0–25 points, but only inside the model.**
  The oracle under the true prior beats the oracle under the model's prior in
  every Σ-effect setting.
* **The slab matters about as much as anything else, in both directions.**
  * When effects really are Σ-correlated, the diagonal-slab oracle loses 4–32
    points to the full-slab oracle.
  * When effects are independent, it gains 4–8 points.

### 3. Post-hoc reweighting does not work

Reweighting the fitted posterior is unreliable:

* **true:** gains 6–10 points with independent effects, but loses up to 11
  with Σ-correlated effects.
* **eb / eb_pool:** loses 8–25 points with Σ-correlated effects and is
  neutral to +9 with independent effects. Calibration is badly off
  (reported 0.88–0.94, observed 0.24–0.26).

The EM size estimate shows why:

| setting | EM on oracle_full likelihoods | EM on fitted posterior ÷ Binomial(π̂_ω) |
|---|---|---|
| q4, s²=0.05, 5/5 | 0.19 0.30 0.25 0.26 | 0.31 0.02 0.01 0.66 |
| q4, s²=0.05, 10/3 | 0.20 0.29 0.27 0.23 | 0.25 0.01 0.01 0.73 |
| q6, s²=0.05, 5/5 | 0.19 0.16 0.18 0.10 0.21 0.17 | 0.36 0.03 0.01 0.01 0.01 0.58 |

The truth is uniform. On oracle likelihoods the EM recovers it. On the fitted
posterior it puts all its mass on sizes 1 and q. The model's effective
pattern prior is therefore not Binomial(π̂_ω). π_ω is wide, self-reinforcing
(a SNP's own pattern pulls π_ω towards it) and slow-mixing, so averaging over
it gives an over-dispersed, U-shaped prior that favours sizes 1 and q.
Dividing by a Binomial at a single π_ω value leaves that U-shape in the
"likelihood". A different pattern prior has to go into the sampler; it
cannot be swapped in afterwards.

### 4. Decision rules (freq_short, model prior)

| setting | map | median | size_first | jaccard |
|---|---|---|---|---|
| q4, s²=0.015, 5/5 | 0.429 | 0.429 | 0.357 | 0.393 |
| q4, s²=0.05, 5/5 | 0.417 | 0.448 | 0.396 | 0.448 |
| q4, s²=0.05, 10/3 | 0.469 | 0.425 | 0.449 | 0.441 |
| q6, s²=0.05, 5/5 | 0.372 | 0.349 | 0.388 | 0.357 |
| q4, indep | 0.336 | 0.359 | 0.352 | 0.375 |
| q6, indep | 0.241 | 0.283 | 0.248 | 0.262 |

No rule wins consistently (within ±4 points of MAP, except size_first at −7
in the small setting 1). On mean Jaccard, `jaccard` is up to 0.03 better than
MAP, or within 0.01 of it. MAP remains a sensible default for exact
recovery.

## Conclusions

1. **The decision rule is not the bottleneck.** Neither post-hoc priors nor
   alternative rules give consistent gains.
2. **The hyperparameters mix badly.** s² and π_ω have ESS of about 10–40 per
   2000 draws, because their updates condition on pseudo-prior draws. This
   makes pattern probabilities unstable from run to run (TV 0.06–0.13). It
   barely changes average recovery, but it does make individual answers
   unreliable. The fix is cheap: update s² and π_ω with the pseudo-prior draws
   integrated out (a partially collapsed step), then redraw those draws.
3. **The prior on patterns is the largest lever we can control, and it must
   live in the sampler.** A joint (γ_j, ω_j) update that enumerates the 2^q
   patterns accepts any pattern prior. Examples are a Dirichlet over sizes
   with uniform patterns within a size (conjugate), or the current Binomial.
   This, not noise reduction, is the main reason to implement it. Its
   Rao–Blackwellised probabilities are a small free bonus.
4. **The slab choice cuts both ways.** Neither full Σ nor diag(Σ) dominates.
   The cost of the wrong choice is larger when effects are truly correlated
   (up to 32 points) than when they are independent (4–8 points). This
   supports a learned middle ground, e.g.
   U = D^½[(1−λ)I + λR]D^½ with R the residual correlation and a single
   λ ∈ [0, 1] (λ = 1 is the current model, λ = 0 is diag). It is updated with
   the pseudo-prior draws integrated out, for the same reason as s².
5. **Ceiling.** Even the best oracle (true prior, correct slab) recovers the
   exact subset for only 32–71% of selected SNPs. Much of the remaining gap
   is information that the data do not contain.

## Follow-up: collapsed hyperparameter updates (`collapse_hyper = TRUE`)

Script: `diagnose_collapse.R` (results in `diagnose_collapse.rds`, log in
`diagnose_collapse.log`). The datasets are the same 240. Each gets two
independent short runs (3000 iterations) with the version 2.0 updates and two
with the collapsed updates of `docs/derivations.md` §4.5b, §4.8b and §4.9b.
The figures below are for causal SNPs selected at BFDR 5%.

| setting | TV run-to-run, before → after | TV to long ref, before → after | same MAP in both runs, before → after | exact recovery, before → after (long ref) |
|---|---|---|---|---|
| q4, s²=0.015, 5/5 | 0.152 → 0.046 | 0.133 → 0.045 | 0.86 → 0.93 | 0.429 → 0.536 (0.464) |
| q4, s²=0.05, 5/5 | 0.119 → 0.040 | 0.104 → 0.036 | 0.82 → 0.96 | 0.417 → 0.427 (0.417) |
| q4, s²=0.05, 10/3 | 0.078 → 0.041 | 0.058 → 0.029 | 0.84 → 0.96 | 0.469 → 0.472 (0.465) |
| q6, s²=0.05, 5/5 | 0.101 → 0.052 | 0.072 → 0.037 | 0.88 → 0.95 | 0.372 → 0.372 (0.380) |
| q4, indep | 0.095 → 0.038 | 0.062 → 0.031 | 0.92 → 0.98 | 0.336 → 0.359 (0.359) |
| q6, indep | 0.101 → 0.051 | 0.065 → 0.042 | 0.89 → 0.93 | 0.241 → 0.248 (0.248) |
| **pooled** | **0.097 → 0.044** | **0.071 → 0.035** | **0.87 → 0.96** | **0.381 → 0.392** |

Per fit, the median ESS per 2000 draws rose from 25 to 1259 for s² and from 15
to 185 for π_ω. The median run time went from 5.7 s to 6.2 s.

* **Run-to-run instability roughly halves.** A single 3000-iteration run is
  now about as close to the long reference as two of them are to each other.
  The best subset agrees with the reference's in 96% of SNPs, up from 88%.
* **Average exact recovery hardly moves** (+1 point pooled), as section 2
  predicted. The gain is reliability, not accuracy. The +11 points in setting
  1 are 3 of 28 SNPs.
* The remaining π_ω stickiness comes from the state (γ_j = 1, ω_j· = 0),
  which counts as q zeros. The joint pattern update would remove that state.
