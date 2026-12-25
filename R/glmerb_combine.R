#' Combining glmerb fits of the same model
#'
#' Pools the posterior draws of two or more \code{\link{glmerb}} fits that
#' differ only in the number of draws \code{n}, for example a main run and a
#' later top-up run. The result has exactly the structure of a single fit, so
#' \code{summary()}, \code{ranef()}, \code{extractAIC()} and the other
#' methods apply unchanged.
#'
#' The fits must share the data, family, prior, ridge weight \code{rwt} and
#' \code{tv_tol}. Draws are concatenated in the order given, and the
#' \code{draw} column of \code{groupef} is renumbered \code{1..N}. The ridge
#' importance weights are rebuilt from the pooled ridge gaps, so their ESS,
#' total variation and Pareto k refer to all \code{N} draws, and the
#' importance-weighted DIC is recomputed from the pooled draws. The posterior
#' means are recomputed as well. The \code{glmer} reference fit, the modes,
#' the certification (\code{m_convergence}, \code{convergence}), the pilot
#' and the sweep history are taken from the first fit.
#'
#' @param ... Two or more \code{glmerb} fits, or a single list of them.
#' @return An object of class \code{"glmerb"} with the same components as
#'   the first fit: \code{popef}, \code{groupef} and the other per-draw
#'   components hold all \code{N} draws, \code{popef.means} and the other
#'   means are recomputed, \code{ridge_weights} (when present) is rebuilt
#'   from the pooled ridge gaps, \code{Dbar}, \code{Dthetabar}, \code{pD} and
#'   \code{DIC} are recomputed, and \code{call$n} is \code{N}. All other
#'   components are those of the first fit.
#' @seealso \code{\link{glmerb}}, \code{\link{glmerb_topup}}
#'
#'   Worked example: \code{demo("Ex_26_glmerb_topup_combine", package = "lmebayes")}
#'   adds draws to a certified fit and pools the two.
#' @family mixedmethods
#' @export
glmerb_combine <- function(...) {
  fits <- glmbayesCore:::.lmebayes_combine_args(...)
  glmbayesCore:::.lmebayes_combine_check(fits, "model_setup", "glmerb")
  out <- glmbayesCore:::.lmebayes_combine_draws(fits)
  N <- nrow(as.matrix(out$popef[[1L]]))
  if (!is.null(out$call) && !is.null(out$call$n)) {
    out$call$n <- N
  }
  if (!is.null(out$DIC)) {
    rw <- glmbayesCore:::.lmebayes_resolve_ridge_weights(out, "psis")
    dic <- .glmerb_dic(out, w = rw$w)
    if (!is.null(dic)) {
      out[names(dic)] <- dic
    }
  }
  class(out) <- class(fits[[1L]])
  out
}
