## Re-export mixed-model setup and matrix samplers from glmbayesCore.

#' @inherit glmbayesCore::dGamma_list title description details params return seealso examples
#' @family mixedsetup
#' @export
dGamma_list <- glmbayesCore::dGamma_list

#' @inherit glmbayesCore::plot_mean_convergence title description details params return seealso examples
#' @param hist Object of class \code{"two_block_sweep_history"}, as carried
#'   by a fitted object's \code{sweep_history} (see
#'   \code{\link[glmbayesCore]{print.two_block_sweep_history}}).
#' @seealso \code{\link{plot_var_convergence}},
#'   \code{\link[glmbayesCore]{print.two_block_sweep_history}},
#'   \code{\link{glmerb}}, \code{\link{rglmerb}}.
#'
#'   Worked example on a certified \code{glmerb} run:
#'   \code{demo("Ex_25_glmerb_convergence_plots", package = "lmebayes")}.
#' @order 1
#' @family twoblockfuncs
#' @export
plot_mean_convergence <- glmbayesCore::plot_mean_convergence

#' @inherit glmbayesCore::print_groupef title description details params return seealso examples
#' @family twoblockfuncs
#' @export
print_groupef <- glmbayesCore::print_groupef

#' @inherit glmbayesCore::plot_var_convergence title description details params return seealso examples
#' @seealso \code{\link{plot_mean_convergence}},
#'   \code{\link[glmbayesCore]{print.two_block_sweep_history}},
#'   \code{\link{glmerb}}, \code{\link{rglmerb}}.
#'
#'   Worked example on a certified \code{glmerb} run:
#'   \code{demo("Ex_25_glmerb_convergence_plots", package = "lmebayes")}.
#' @order 1
#' @family twoblockfuncs
#' @export
plot_var_convergence <- glmbayesCore::plot_var_convergence

#' The Bayesian Linear Mixed-Effects Model Distribution
#'
#' Draws from the posterior of a Bayesian linear mixed model. In
#' \pkg{lmebayes}, every population component must be \code{dNormal()}.
#' Residual dispersion may be fixed or follow a \code{dGamma()} prior.
#' The call is passed to \code{\link[glmbayesCore]{rlmerb}}.
#'
#' @inheritParams glmbayesCore::rlmerb
#' @return An object of class \code{c("rlmerb", "list")}, as returned by
#'   \code{\link[glmbayesCore]{rlmerb}}.
#' @seealso \code{\link{lmerb}}, \code{\link[glmbayesCore]{rlmerb}}
#' @family mixedmodelfuns
#' @example inst/examples/Ex_rlmerb.R
#' @export
rlmerb <- function(
    n,
    design,
    pfamily_list,
    dispprior_list,
    offset              = NULL,
    weights             = 1,
    tv_tol              = 0.01,
    progbar             = TRUE,
    verbose             = TRUE,
    print_icm_table     = TRUE,
    gap_tol             = 0.0196,
    mode_gap_max        = 1.0,
    diag_sweeps         = FALSE,
    sim_method          = "DEFAULT",
    simulate            = TRUE
) {
  if (!missing(pfamily_list)) {
    .lmebayes_require_dnormal(pfamily_list, "rlmerb")
  }
  cl <- match.call()
  cl[[1L]] <- quote(glmbayesCore::rlmerb)
  eval(cl, envir = parent.frame())
}

#' The Bayesian Generalized Linear Mixed-Effects Model Distribution
#'
#' Draws from the posterior of a Bayesian generalized linear mixed model.
#' In \pkg{lmebayes}, every population component must be \code{dNormal()}.
#' The call is passed to \code{\link[glmbayesCore]{rglmerb}}.
#'
#' @details
#' Known-variance calls read the \code{glmbayesCore.rwt_max} and
#' \code{glmbayesCore.rwt_lambda_max} options.
#'
#' @inheritParams glmbayesCore::rglmerb
#' @return An object of class \code{c("rglmerb", "list")}, as returned by
#'   \code{\link[glmbayesCore]{rglmerb}}.
#' @seealso \code{\link{glmerb}}, \code{\link[glmbayesCore]{rglmerb}}
#' @family mixedmodelfuns
#' @example inst/examples/Ex_rglmerb.R
#' @export
rglmerb <- function(
    n,
    design,
    pfamily_list,
    family              = poisson(),
    dispprior_list      = NULL,
    offset              = NULL,
    weights             = 1,
    gap_tol             = 0.0196,
    tv_tol              = 0.01,
    mode_gap_max        = 1.0,
    collect_block1      = TRUE,
    verbose             = TRUE,
    progbar             = FALSE,
    sim_method          = "DEFAULT",
    simulate            = TRUE,
    rwt                 = 0.01,
    rwt_lambda_max      = NULL,
    gradient            = TRUE,
    newton              = TRUE,
    mc_alpha            = 0.05,
    mc_target_pct       = 0.01,
    topup               = TRUE
) {
  if (!missing(pfamily_list)) {
    .lmebayes_require_dnormal(pfamily_list, "rglmerb")
  }
  cl <- match.call()
  cl[[1L]] <- quote(glmbayesCore::rglmerb)
  eval(cl, envir = parent.frame())
}

#' @inherit glmbayesCore::model_setup title description details params return seealso examples
#' @family mixedsetup
#' @export
model_setup <- glmbayesCore::model_setup

#' @inherit glmbayesCore::Prior_Setup_GLMM title description details params return seealso examples
#' @family mixedsetup
#' @export
Prior_Setup_GLMM <- glmbayesCore::Prior_Setup_GLMM
