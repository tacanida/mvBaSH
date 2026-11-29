#' Deprecated functions from mvbash 1.x (MBIVS)
#'
#' These wrappers keep scripts written for the original code running. They
#' call the new functions and return their results, so the output is an
#' `mvbash` object rather than the old list of full chains.
#'
#' * `f(X, Y, group, A, burnin, niter)` is `mvbash(Y, X, group, A, n_iter =
#'   burnin + niter, burnin = burnin, sampler = "conditional", priors =
#'   mvbash_priors(s2 = c(0, 0), pattern = "paper"))`, i.e. the model, sampler
#'   and \eqn{s^2} prior of the original code, with the corrected full
#'   conditionals.
#' * `f_extend(output, nupdate)` is `update(output, n_iter = nupdate)`.
#' * `get_pips(output)` is [pip()] and `pos_med(output)` is [coef.mvbash()].
#'
#' @param X,Y,group,A,burnin,niter Arguments of the original `f()`.
#' @param output An `mvbash` fit.
#' @param nupdate Additional iterations.
#' @return See Details.
#' @name mvbash-deprecated
#' @keywords internal
NULL

#' @rdname mvbash-deprecated
#' @export
f <- function(X, Y, group, A, burnin = 2500, niter = 5000) {
  .Deprecated("mvbash", package = "mvbash")
  mvbash(Y, X, group = group, A = A, n_iter = burnin + niter, burnin = burnin,
         sampler = "conditional", priors = mvbash_priors(s2 = c(0, 0), pattern = "paper"))
}

#' @rdname mvbash-deprecated
#' @export
f_extend <- function(output, nupdate) {
  .Deprecated("update.mvbash", package = "mvbash")
  stats::update(output, n_iter = nupdate)
}

#' @rdname mvbash-deprecated
#' @export
get_pips <- function(output) {
  .Deprecated("pip", package = "mvbash")
  pip(output)
}

#' @rdname mvbash-deprecated
#' @export
pos_med <- function(output) {
  .Deprecated("coef.mvbash", package = "mvbash")
  stats::coef(output, type = "median")
}
