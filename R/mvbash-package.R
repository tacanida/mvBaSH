#' mvbash: multivariate Bayesian variable selection for multi-trait fine mapping
#'
#' The package fits mvBaSH (Canida et al., 2025), a multivariate spike-and-slab
#' regression of \eqn{q} correlated traits on \eqn{p} grouped predictors
#' (typically SNPs in LD blocks or annotated regions). By default the prior
#' on each predictor's trait pattern is the `"size"` prior, which learns how
#' many traits causal predictors act on; `mvbash_priors(pattern = "paper")`
#' gives the paper's model.
#'
#' @section Main functions:
#' * [mvbash()] fits the model by Gibbs sampling; [update.mvbash()] continues the
#'   chains; [mvbash_priors()] sets the hyperparameters; [mcem_nu()] tunes the
#'   rate of the \eqn{s^2} prior by Monte Carlo EM, as in the paper.
#' * [pip()], [trait_pip()], [group_pip()] and [bfdr()] give posterior
#'   inclusion probabilities and Bayesian FDR selection; [coef.mvbash()] the
#'   posterior median estimator; [trait_effects()] interval summaries;
#'   [subset_pip()] and [best_subset()] subset PIPs and the trait subset of
#'   each selected predictor (posterior mode by default, or Algorithm 1 of the
#'   paper).
#' * [plot.mvbash()] and the `plot_*()` functions draw PIPs, trait-level PIP
#'   heatmaps, effect forest plots, best-subset scores, residual
#'   correlations, LD and MCMC traces; [mcmc_diagnostics()] and [as_mcmc()]
#'   give convergence checks.
#' * [simulate_mvbash()] generates data from the simulation designs of the paper.
#'
#' The derivation of every full conditional, and the corrections relative to
#' the published supplementary material, are in the package's
#' `docs/derivations.md` file and in `vignette("mvbash-derivations")`.
#'
#' @references Canida T, Ke H, Chen S, Ye Z, Ma T (2025). Multivariate Bayesian
#'   variable selection for multi-trait genetic fine mapping. Journal of the
#'   Royal Statistical Society Series C 74(2), 331-351.
#'   \doi{10.1093/jrsssc/qlae055}
#' @keywords internal
#' @useDynLib mvbash, .registration = TRUE
#' @importFrom Rcpp evalCpp
"_PACKAGE"

#' Simulated genotype matrix
#'
#' Genotypes (minor-allele counts) for 500 individuals at 100 SNPs, as used in
#' the examples of the original package. Pass it as `X` to [simulate_mvbash()]
#' to simulate traits on fixed genotypes. (Before version 2.0 the object was
#' called `X`.)
#'
#' @format A numeric matrix with 500 rows and 100 columns.
#' @examples
#' data(simulated_X)
#' sim <- simulate_mvbash(X = simulated_X, q = 3, n_causal = 3, heterogeneous = TRUE)
"simulated_X"
