# mvbash

Multivariate Bayesian variable selection for multi-trait genetic fine mapping
(mvBaSH; Canida, Ke, Chen, Ye and Ma, 2025, *JRSS Series C* 74(2):331–351,
[doi:10.1093/jrsssc/qlae055](https://doi.org/10.1093/jrsssc/qlae055)).

mvBaSH regresses q correlated traits on p grouped SNPs with a multivariate
spike-and-slab prior that has three levels of selection:

* **group** (α): an LD block or annotated region carries signal
* **SNP** (γ): a SNP within the group is causal, with eQTL or other annotations
  raising its prior probability through a probit model
* **SNP × trait** (ω): the SNP acts on a particular trait

The output answers which SNPs are causal, which traits each one affects, and
how large the effects are.

## Installation

```r
# install.packages("remotes")
remotes::install_github("tacanida/mvbash", build_vignettes = TRUE)
```

## Example

```r
library(mvbash)
set.seed(7)
sim <- simulate_mvbash(scenario = "IV", q = 4, s2 = 0.05)   # paper's Scenario IV

fit <- mvbash(sim$Y, sim$X, group = sim$group, A = sim$A,
              n_iter = 3000, burnin = 1000, n_chains = 2, seed = 1)
fit
summary(fit, alpha = 0.05)          # BFDR selection, trait-level PIPs, hyperparameters
mcmc_diagnostics(fit)               # ESS and split R-hat

pip(fit); trait_pip(fit); group_pip(fit)
selected(fit, alpha = 0.05)
best_subset(fit, alpha = 0.05)      # traits each selected SNP acts on
credible_subset(fit, alpha = 0.05)  # core and possible traits, 95% credible
coef(fit)                           # posterior median (the paper's estimator)

plot(fit)                           # PIPs with the BFDR threshold
plot(fit, "trait_pip")              # SNP x trait PIP heatmap
plot(fit, "effects")                # forest plot by trait
plot(fit, "trace")                  # MCMC traces
```

See `vignette("mvbash")` for a walk-through and `vignette("mvbash-derivations")`
for the model, the derivation of every full conditional, and the corrections
relative to the published supplement.

## Development version

* **Model.** The default pattern prior is now `"size"`. It puts the prior on
  each SNP's whole trait pattern, uniform over the number of traits and
  learned from the data.
  * In the paper's heterogeneous designs it recovers the exact trait subset
    more often (+4.7 points), and its subset probabilities are better
    calibrated.
  * It is slightly worse when every SNP acts on all of many traits.
  * `mvbash_priors(pattern = "paper")` gives the paper's model.
* **Sampler.**
  * s², π(ω) and the probit coefficients no longer condition on draws from
    their own prior. The effective sample size of s² rose about 50-fold and
    that of π(ω) about 12-fold, and repeated runs agree on the best subset
    96% of the time instead of 87%.
  * For q ≤ 4, each SNP's trait pattern is drawn from all 2^q patterns at
    once, and best subsets use Rao–Blackwellised pattern probabilities. For
    larger q it is updated one trait at a time, which keeps the run time
    within about 1.5× of the paper model's.

## What changed in version 2.0

Version 2.0 is a rewrite of the original MBIVS code (kept in `legacy/`).

* **Correctness.**
  * The full conditional of the effect sizes is fixed. The supplement's
    version (S1.2) drops the cross-trait residual terms whenever a SNP acts on
    some traits but not others. The original code was further off: it used a
    ridge fit on all SNPs.
  * The probit latent variables are now drawn from truncated normals. The
    original code drew them from folded normals.
  * Every update is checked against a direct R implementation, brute-force
    calculations and a Geweke joint-distribution test.
* **Speed.** All updates work on sufficient statistics: 50–400× faster per
  iteration, with a cost independent of n.
* **Sampler.** A partially collapsed Gibbs sampler (the default) integrates
  the effect sizes out when updating the indicators.
* **Inference.**
  * Exact BFDR selection.
  * Subset PIPs, and best-subset selection by posterior mode (default), Bayes
    factor, conditional median or the paper's permutation method.
  * Plotting and diagnostic functions; multiple chains; `update()` to extend
    a run.
  * Monte Carlo EM for the s² prior.

See `NEWS.md` for the full list.

## Tests

`devtools::test()` runs the checks of the sampler against an R reference
implementation, brute-force conditionals, Geweke tests (with negative controls
showing that the published b update and the folded-normal probit draws are
detected), and checks of the summaries and plots.
