## Re-export symbols from lmebayesCore (mixed-model setup and matrix samplers).

#' @inherit glmbayesCore::dGamma_list title description details params return seealso examples
#' @export
dGamma_list <- glmbayesCore::dGamma_list

#' @inherit glmbayesCore::plot_mean_convergence title description details params return seealso
#' @param hist Object of class \code{"two_block_sweep_history"}, as carried
#'   by a fitted object's \code{sweep_history} (see
#'   \code{\link[glmbayesCore]{print.two_block_sweep_history}}).
#' @order 1
#' @export
plot_mean_convergence <- glmbayesCore::plot_mean_convergence

#' @inherit glmbayesCore::plot_var_convergence title description details params return seealso
#' @order 1
#' @export
plot_var_convergence <- glmbayesCore::plot_var_convergence

## Replicate-chain and block Gibbs engines below rlmerb()/rglmerb() (e.g.
## rGLMM, rLMMNormal_reg, rNormalGLM_reg_group) are lmebayesCore-only; lmebayes
## calls them with lmebayesCore:: internally.  C++ callbacks (EnvelopeOpt,
## EnvelopeSort, glmbfamfunc, rNormal_reg.wfit, rgamma_ct) resolve from the
## glmbayesCore namespace inside lmebayesCore's compiled code; they are not
## re-exported from lmebayes.

#' @inherit glmbayesCore::rlmerb title description details params return seealso
#' @export
rlmerb <- glmbayesCore::rlmerb

#' Matrix-level GLMM sampler
#'
#' Known-variance calls, with every population component \code{dNormal()},
#' go to \code{\link[glmbayesCore]{rglmerb}}. A call with any
#' \code{dIndependent_Normal_Gamma()} component stays on
#' \code{\link[lmebayesCore]{rglmerb}}.
#'
#' @details
#' Known-variance calls read the \code{glmbayesCore.rwt_max} and
#' \code{glmbayesCore.rwt_lambda_max} options. Estimated-variance calls
#' read the matching \code{lmebayesCore} options.
#'
#' @inheritParams glmbayesCore::rglmerb
#' @return An object of class \code{c("rglmerb", "list")}, as returned by
#'   the backend sampler.
#' @seealso \code{\link{glmerb}}, \code{\link[glmbayesCore]{rglmerb}},
#'   \code{\link[lmebayesCore]{rglmerb}}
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
  cl <- match.call()
  cl[[1L]] <- if (.rglmerb_all_dnormal(pfamily_list)) {
    quote(glmbayesCore::rglmerb)
  } else {
    quote(lmebayesCore::rglmerb)
  }
  eval(cl, envir = parent.frame())
}

#' Whether every population component is dNormal
#' @noRd
.rglmerb_all_dnormal <- function(pfamily_list) {
  if (!is.list(pfamily_list) || length(pfamily_list) == 0L) {
    return(FALSE)
  }
  types <- vapply(pfamily_list, function(pf) {
    if (is.list(pf) && !is.null(pf$pfamily)) {
      as.character(pf$pfamily)[1L]
    } else {
      NA_character_
    }
  }, character(1))
  all(!is.na(types) & types == "dNormal")
}

#' @inherit glmbayesCore::model_setup title description details params return seealso examples
#' @export
model_setup <- glmbayesCore::model_setup

#' @inherit glmbayesCore::Prior_Setup_GLMM title description details params return seealso examples
#' @export
Prior_Setup_GLMM <- glmbayesCore::Prior_Setup_GLMM
