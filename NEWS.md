# mvbash (development version)

## Sampler

* **Faster-mixing hyperparameter updates (`collapse_hyper = TRUE`, the
  default).**
  * s², π(ω) and the probit coefficients d are now drawn with the
    pseudo-prior draws integrated out: the cells of b with z = 0, the ω of
    excluded predictors, and the γ of predictors that cannot enter the model.
    Those draws are then refreshed from their prior. The target posterior is
    unchanged.
  * Before, each update conditioned on draws from its own prior, so the
    chains barely moved. Median ESS per 2000 draws (paper design, q = 4):
    * s²: 18 → 1531
    * π(ω): 11 → 126
    * d₀, d₁: 25, 40 → 60, 144
    * model size: 64 → 299
  * Pattern probabilities are much more stable: on the diagnostic designs,
    two independent runs choose the same best subset 96% of the time instead
    of 87%. See `legacy/sim/diagnose_subsets.md` and `docs/derivations.md`
    §4.5b, §4.8b and §4.9b.
  * Run time rises by about 10%.
  * `collapse_hyper = FALSE` restores the version 2.0 sampler, and `update()`
    of a fit from version 2.0 keeps using it. The s² part is skipped for the
    Jeffreys prior `s2 = c(0, 0)`, whose conditional is improper when no
    cell is active.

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
