#' Adding draws to a glmerb fit
#'
#' Draws further chains for a fitted \code{\link{glmerb}} model without
#' repeating its setup: the \code{glmer} reference fit, the ICM posterior
#' mode, the rate and ridge bounds, the Monte Carlo sweep certificate and
#' the timing run are taken from \code{fit}. The new chains start from the
#' same certified start, run the same number of sweeps at the same ridge
#' weight \code{rwt}, and so target the same distribution as the draws in
#' \code{fit}. Pool the two with \code{\link{glmerb_combine}}.
#'
#' Supply either \code{n} or \code{target_ess}. With \code{target_ess},
#' \code{n} is the smallest number of further draws for which the ESS of the
#' ridge importance weights of the pooled draws reaches \code{target_ess}
#' with probability at least \code{prob}; see
#' \code{rglmerb_topup()} in \pkg{glmbayesCore}.
#'
#' @param fit A \code{glmerb} fit with ridge importance weights (a
#'   non-Gaussian family with \code{dNormal} population priors).
#' @param n Number of further draws, or \code{NULL} when \code{target_ess}
#'   is given.
#' @param target_ess Target ESS of the pooled draws (\code{fit} plus the
#'   top-up), or \code{NULL} when \code{n} is given.
#' @param prob Probability that the pooled ESS reaches \code{target_ess}.
#' @param progbar Show progress bars and the planning messages.
#' @return An object of class \code{"glmerb"} with the same components as
#'   \code{fit}, holding only the \code{n} new draws: \code{popef},
#'   \code{groupef} and the other per-draw components, \code{popef.means},
#'   \code{ridge_weights} and \code{Dbar}, \code{Dthetabar}, \code{pD} and
#'   \code{DIC} refer to the new draws. The \code{glmer} reference fit, the
#'   modes, \code{m_convergence}, \code{convergence} (except its
#'   \code{timing}), \code{pilot}, \code{rwt}, \code{prior} and
#'   \code{model_setup} are those of \code{fit}, and \code{call} is the call
#'   to \code{glmerb_topup()}. \code{NULL}, with a message, when \code{fit}
#'   already reaches \code{target_ess}.
#' @seealso \code{\link{glmerb}}, \code{\link{glmerb_combine}}
#'
#'   Worked example: \code{demo("Ex_26_glmerb_topup_combine", package = "lmebayes")}
#'   adds draws to a certified fit and pools the two.
#' @family mixedmethods
#' @export
glmerb_topup <- function(fit, n = NULL, target_ess = NULL, prob = 0.95,
                         progbar = TRUE) {
  cl <- match.call()
  if (!inherits(fit, "glmerb")) {
    stop("'fit' must be a glmerb fit.", call. = FALSE)
  }
  if (isTRUE(fit$prior$any_non_normal)) {
    stop(
      "glmerb_topup() requires a known-variance fit with dNormal population priors.",
      call. = FALSE
    )
  }
  n <- glmbayesCore:::.lmebayes_topup_n(fit, n, target_ess, prob)
  if (n == 0L) {
    message(sprintf("'fit' already reaches an ESS of %g; no top-up drawn.",
                    target_ess))
    return(invisible(NULL))
  }
  topup_run <- glmbayesCore:::.lmebayes_rglmerb_topup_run
  sampler <- topup_run(
    fit, n,
    design  = fit$model_setup,
    cl      = cl,
    progbar = progbar
  )
  .glmerb_build_fit(
    cl             = cl,
    formula        = fit$formula,
    family         = fit$family,
    glmer_fit      = fit$glmer,
    glmmTMB_fit    = fit$glmmTMB,
    dispformula    = fit$dispformula,
    dispersion_fit = fit$dispersion_fit,
    design         = fit$model_setup,
    sampler        = sampler,
    gap_tol        = fit$gap_tol,
    mode_gap_max   = fit$mode_gap_max,
    simulate       = TRUE
  )
}
