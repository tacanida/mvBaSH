# mvbash (development version)

## Model

* **New default model: the `"size"` pattern prior.** `mvbash_priors()` now
  defaults to `pattern = "size"`. Use `pattern = "paper"` for the paper's
  model, which fits from version 2.0 and their `update()` keep using.
  `mvbash()` falls back to `"paper"` with a message under
  `sampler = "conditional"`, which the default cannot use. The deprecated
  `f()` wrapper always uses `"paper"`.
* **Pattern priors (`mvbash_priors(pattern = )`).** Two new priors put the
  prior on each predictor's trait pattern directly: P(excluded) = 1 − π(γ)
  and P(pattern M) = π(γ)·p(M).
  * `"independent"`: p(M) is the paper's independent-Bernoulli pattern prior
    given inclusion.
  * `"size"`: p(M) = w_|M| / choose(q, |M|), with a Dirichlet prior on the
    size weights w, so the model learns how many traits causal predictors
    act on.
  * `"paper"` is unchanged.
  * **Sampling (`mvbash(pattern_update = )`):**
    * `"joint"` draws each pattern from all 2^q patterns in one step, and
      keeps Rao–Blackwellised pattern probabilities in `fit$pattern_rb`.
      `best_subset()` and `subset_pip()` use them by default
      (`estimator = "auto"`). It needs q ≤ 10.
    * `"single"` keeps no Rao–Blackwellised probabilities, so the subset
      functions use pattern frequencies.
    * `"single"` flips one trait at a time, with no limit on q.
    * `"auto"` (default) uses `"joint"` for q ≤ 4 and `"single"` above.
    * In simulations (`legacy/sim/benchmark_pattern_update.md`) the two
      were equally accurate. `"joint"` was more stable from run to run (same
      best subset in 98% vs 95% of SNPs), but cost 1.2, 1.9 and 4.8 times
      `"single"`'s run time at q = 4, 6 and 8.
    * Single updates cost 1.15–1.55 times the `"paper"` model's run time
      (q = 4–10).
  * `pip()`, `trait_pip()` and `group_pip()` still count the stored draws.
  * Both priors need the collapsed sampler. See `docs/derivations.md` §2b,
    §4.2b, §4.2c and §4.8c–4.9c.
  * The Dirichlet concentration `size_conc` = 1 gave the largest gain.
    Smaller values (0.25) remove the loss on all-traits loci but give up
    about 3 points elsewhere (`legacy/sim/benchmark_patterns.md`).
  * In simulations (`legacy/sim/benchmark_patterns.md`), `"size"` raised
    exact best-subset recovery by 4.7 points (SE 1.2) when causal SNPs hit
    varied numbers of traits, and gave better-calibrated subset
    probabilities. It was neutral on average with skewed sizes, but lost 4–8
    points when every causal SNP hits all q = 6 traits.
  * `"independent"` performed like `"paper"`.
  * Predictor-level selection was unchanged. With joint updates, run time
    rose by about 35% at q = 4 and 2.7× at q = 6, which led to the
    single-trait updates and `pattern_update = "auto"`.
* **Trait-rate pattern prior (`mvbash_priors(pattern = "trait")`).**
  * p(M) = ∏ π_k^{z_k} (1 − π_k)^{1 − z_k} / (1 − ∏ (1 − π_k)), with one rate
    per trait and π_k ~ Beta(`pi_omega`). The model learns which traits
    causal predictors act on.
  * The zero truncation is removed by data augmentation: the number of
    empty draws before each pattern is negative binomial, and the rates are
    then conjugate Beta. Both updates are exact Gibbs draws, with no MH step
    and no tuning (`docs/derivations.md` §4.9c).
  * The rates are in `fit$draws$pi_trait`. `print()`, `summary()`,
    `plot_trace(which = "pi_trait")`, `mcmc_diagnostics()` and
    `best_subset(method = "bayes_factor")` use them.
  * In simulations (`legacy/sim/benchmark_trait_rates.md`) exact subset
    recovery against `"size"` was:
    * +10 to +13 points when traits differ in how often they are hit;
    * neutral with equal rates;
    * −8 points when subset sizes are uniform on 1..q, because the prior
      shrinks all-trait loci towards smaller subsets.
  * Predictor-level selection was unchanged. `"size"` stays the default.
* **Size × trait-weight pattern prior (`mvbash_priors(pattern = "size_trait")`).**
  * p(M) = w_|M| ∏_{k∈M} λ_k / e_|M|(λ): the size comes from the `"size"`
    Dirichlet weights, and which traits from weights λ_k = exp(θ_k), with
    θ_k ~ N(0, `trait_sd`²), default 2. Equal weights give `"size"`.
  * Only the relative weights are identified. They are stored as λ_k / Σλ in
    `fit$draws$trait_weight`, and the traces, summaries and `bayes_factor`
    rule use them.
  * θ has exact Gibbs updates by Pólya–Gamma augmentation, with a built-in
    PG(1, c) sampler (Devroye's method). Its unidentified mean is redrawn
    from its prior. There is no MH step and no tuning
    (`docs/derivations.md` §4.9c).
  * In simulations (`legacy/sim/benchmark_size_trait.md`), exact subset
    recovery against `"size"` was:
    * +6 to +11 points when traits differ in how often they are hit;
    * +3 when sizes are uniform but traits are skewed;
    * about −2 with equal rates or uniform sizes.
  * It tied `"trait"` pooled. It lost 4 points to `"trait"` in `"trait"`'s
    own design and won 7 where `"trait"` fails.
  * The default `trait_sd = 2` gave 97% coverage of the true weights, against
    65% with 1. Its exact recovery was 0.6 points higher pooled: 2–3 points
    higher where traits differ and 3 points lower with equal rates. The
    numbers above are for `trait_sd = 1`. With 2, the gain over `"size"` is
    +4.1 (SE 0.6) pooled: +14.0 with a dominant trait, +7.8 with skewed
    rates and +5.6 with uniform sizes and skewed traits, against −2.5 with
    uniform sizes and −4.5 with equal rates.
* **Slab options (`mvbash_priors(slab = )`).** The effect prior is
  b ~ N(0, s²U):
  * `"sigma"` (default): U = Σ, the paper.
  * `"diag"`: U = diag(S_Y), the diagonal of the sample covariance of Y.
  * `"mix"`: U = (1 − λ)·diag(S_Y) + λ·S_Y, with λ learned on a grid.
  * With `"diag"` or `"mix"`, the update of Σ uses the likelihood only, and
    λ is drawn with the inactive effects integrated out.
  * In simulations (`legacy/sim/benchmark_slabs.md`) neither beat the
    default. `"diag"` lost 3.9 points of exact subset recovery and `"mix"`
    lost 1.7, even when the true effects were uncorrelated.
  * `"mix"` helped only when effects were partially correlated, because a
    single locus barely identifies λ. Both are offered as options; the
    default is unchanged.
* `fit$draws$size_prob` records the prior size distribution of an included
  predictor for every draw, under every model. `best_subset(method =
  "bayes_factor")` now divides by this fitted pattern prior.

## Sampler

* **Faster-mixing hyperparameter updates (`collapse_hyper = TRUE`, the
  default).**
  * s², π(ω) and the probit coefficients d are now drawn with the
    pseudo-prior draws integrated out: the cells of b with z = 0, the ω of
    excluded predictors, and the γ of predictors that cannot enter the model.
    Those draws are then refreshed from their prior. The target posterior is
    unchanged.
  * Before, each update conditioned on draws from its own prior, so the
    chains barely moved. Median ESS per 2000 draws over the 240 diagnostic
    datasets (`legacy/sim/diagnose_subsets.md`, paper model):
    * s²: 25 → 1259
    * π(ω): 15 → 185
  * Pattern probabilities are much more stable: on the diagnostic designs,
    two independent runs choose the same best subset 96% of the time instead
    of 87%. See `legacy/sim/diagnose_subsets.md` and `docs/derivations.md`
    §4.5b, §4.8b and §4.9b.
  * Run time rises by about 10%.
  * `collapse_hyper = FALSE` restores the version 2.0 sampler, and `update()`
    of a fit from version 2.0 keeps using it. The s² part is skipped for the
    Jeffreys prior `s2 = c(0, 0)`, whose conditional is improper when no
    cell is active.

## Summaries and diagnostics

* **`credible_subset()`** reports credible sets of response subsets
  instead of a single best subset. For each predictor it gives a *core*
  (traits it acts on), the *possible* traits (those not ruled out) and the
  undecided traits between them. `method = "pattern"` (default) uses a
  highest-probability set of patterns, and `"marginal"` thresholds each
  trait's probability. In simulations (`legacy/sim/benchmark_credible.md`),
  95% sets of selected SNPs covered the true pattern 95.3% of the time, and
  99.2% of core traits were true. The data rarely ruled a trait out, though,
  so the possible set was usually all traits.
  * `method = "bfdr"` applies the Bayesian FDR rule to the trait PIPs of all
    the predictors shown, so the core is controlled at FDR `1 - level` over
    predictor-trait pairs instead of trait by trait. It finds more true
    traits than the per-trait rule, which leaves most of its error budget
    unused, and comes close to an oracle that knows every other parameter
    (`legacy/sim/benchmark_credible.md`, `legacy/sim/oracle_core.R`).
* `plot_trace()`, `mcmc_diagnostics()` and `as_mcmc()` follow the fitted
  model. They include λ for `slab = "mix"`. For `pattern = "size"`, the
  diagnostics include the size weights `w[k]`, and π(ω) is labelled
  `trait_share`, its meaning there. `plot_trace(which = c("lambda",
  "size_weights"))` plots them on request.
* `summary()` reports the same hyperparameters, and marks a selected
  predictor with no trait at trait-level PIP ≥ 0.5 by `-` instead of an empty
  string.
* The pattern prior of a fit is now looked up by its exact name. Before,
  `priors$pattern` partially matched `pattern_explicit` when `pattern` was
  missing (fits from version 2.0).

# mvbash 2.0.0

The package was renamed from MBIVS to mvbash and rewritten. The original code
is kept in `legacy/` of the source repository.

## Corrections to the sampler

* **The full conditional of the effect row b_j was wrong.**
  * The correct conditional is N(P⁻¹h, P⁻¹) with
    P = x_j'x_j (Ω ∘ z_j z_j') + Ω/s² and h = z_j ∘ (Ω x_j'R_(j)).
  * The supplement's S1.2 leaves out the cross-trait residual terms whenever a
    SNP is selected for some traits but not others.
  * Version 1.x sampled all rows at once, from a ridge fit on all SNPs masked
    by Z, with the S1.2 covariance.
* **Probit latent variables are now truncated normals.** Version 1.x drew them
  from folded normals, which biased d and the eQTL prior probabilities.
* **Singleton groups no longer enter the update of π(α).** Their α is fixed at
  1.
* **Robustness.**
  * Group labels may be of any type and need not be contiguous or sorted.
  * Bernoulli draws use log-odds, so there is no overflow.
  * Arguments are no longer matched by partial names.
* **Paper typos.** The supplement's typos in S1.1 (s⁻¹ → s⁻q), S1.7 (Σ_kk⁻¹ →
  full Ω), S1.8 (s²B'B → s⁻²b'b) and the d update ([0, A] → [1, A]) are
  documented in `vignette("mvbash-derivations")`. The code already used the
  correct forms for S1.7 and S1.8.

## Sampler

* **No dependence on n.** All updates use X'X and a running X'E, so the cost
  per iteration no longer depends on n. Per iteration this is 50–400× faster
  than version 1.x.
* **New default `sampler = "collapsed"`.** This partially collapsed Gibbs
  sampler integrates the effects out when updating the group, SNP and trait
  indicators. `sampler = "conditional"` keeps the supplement's scheme, with
  the corrections above.
* **s² prior.** The default is now IG(1, 0.1) on the standardized scale.
  * `mvbash_priors(s2 = c(0, 0))` gives the improper prior of version 1.x.
  * `mcem_nu()` tunes the rate by Monte Carlo EM, as in the paper.
* **Run control.** New options: `n_chains`, `cores`, `seed`, `thin`, `init`
  and `store_b`. `update()` continues the chains.

## Inference and graphics

* **Exports.** `pip()`, `trait_pip()`, `group_pip()`, `bfdr()` (now the
  largest set with BFDR ≤ α), `selected()`, `coef()` (posterior median or
  mean, standardized or original scale), `predict()`, `trait_effects()`,
  `residual_cov()`, and `summary()`/`print()` methods.
* **Subsets.** `subset_pip()` (eq. 12, exact-pattern or size-conditional
  definitions) and `best_subset()`.
  * Methods: `"map"` (default), `"bayes_factor"`, `"median"` and
    `"permutation"`.
  * The `"permutation"` method is Algorithm 1, with the manuscript's
    cell-permutation reference or the original script's row-resampling
    reference.
* **Plots.** `plot_pip()`, `plot_trait_pip()`, `plot_effects()`,
  `plot_subsets()`, `plot_group_pip()`, `plot_sigma()`, `plot_trace()`,
  `plot_running_pip()`, `plot_ld()`, and a `plot()` method.
* **Diagnostics.** `mcmc_diagnostics()` (ESS and split R-hat) and `as_mcmc()`
  (coda).
* **Simulation.** `simulate_mvbash()` implements the simulation designs of
  the paper (scenarios I–V).

## Deprecated

* `f()`, `f_extend()`, `get_pips()` and `pos_med()` call the new functions.
* `bfdr2()` was removed.
* The data object in `data(simulated_X)` is now called `simulated_X`. It was
  `X`.
