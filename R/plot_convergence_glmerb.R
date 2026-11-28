## Convergence plot methods for glmerb fits. glmerb() keeps both stages'
## sweep histories in fit$sweep_history$pilot / $main and does not store n,
## so the glmbayesCore / lmebayesCore fit-object methods cannot be reused.
## Registered as glmbayesCore::<generic>: the generics here are re-exported
## copies, and a plain S3method() would land in lmebayes's own methods table,
## where dispatch on glmbayesCore's generic never looks.

#' Sweep history and chain count for one stage of a glmerb fit
#'
#' \code{n_chains} is the number of main draws (one chain per draw) for
#' \code{"main"} and \code{fit$pilot$n} for \code{"pilot"}; \code{NULL} when
#' it cannot be found, which drops the band.
#' @param fit A \code{glmerb} fit.
#' @param stage \code{"main"} or \code{"pilot"}.
#' @return List with \code{hist} and \code{n_chains}.
#' @noRd
.glmerb_convergence_inputs <- function(fit, stage) {
  hist <- fit$sweep_history[[stage]]
  if (is.null(hist)) {
    stop("No '", stage, "' sweep history on this glmerb fit.", call. = FALSE)
  }
  n_chains <- if (identical(stage, "pilot")) {
    fit$pilot$n
  } else {
    draws <- if (!is.null(fit$popef)) fit$popef else fit$fixef
    re1 <- fit$model_setup$groupef.names[1L]
    if (!is.null(draws[[re1]])) nrow(draws[[re1]]) else NULL
  }
  list(hist = hist, n_chains = n_chains)
}

#' @param stage \code{"main"} (default) or \code{"pilot"}: which of
#'   \code{fit$sweep_history$main} / \code{fit$sweep_history$pilot} to plot
#'   when \code{hist} is a \code{glmerb} fit. For a \code{glmerb} fit an
#'   omitted \code{n_chains} is the number of chains of that stage.
#' @param stage_label Title label; defaults to the sweep history's stage.
#' @name plot_var_convergence
#' @aliases plot_var_convergence.glmerb
#' @order 2
#' @method plot_var_convergence glmerb
#' @exportS3Method glmbayesCore::plot_var_convergence
plot_var_convergence.glmerb <- function(
    hist,
    coef_focus = NULL,
    component = c("fixef", "precision"),
    whitened = FALSE,
    engine = c("base", "ggplot"),
    n_chains,
    conf_level = 0.95,
    stage = c("main", "pilot"),
    stage_label = NULL,
    ...
) {
  component <- match.arg(component)
  engine <- match.arg(engine)
  stage <- match.arg(stage)
  inp <- .glmerb_convergence_inputs(hist, stage)
  glmbayesCore::plot_var_convergence(
    inp$hist,
    coef_focus  = coef_focus,
    component   = component,
    whitened    = whitened,
    engine      = engine,
    n_chains    = if (missing(n_chains)) inp$n_chains else n_chains,
    conf_level  = conf_level,
    stage_label = if (is.null(stage_label)) inp$hist$stage else stage_label,
    ...
  )
}

#' @param coef_focus,component,engine,conf_level Same meaning as in
#'   \code{\link{plot_var_convergence}}.
#' @param n_chains Chain count for the naive band. For a \code{glmerb} fit,
#'   omitting it uses the number of chains of the selected stage; pass
#'   \code{NULL} to drop the band.
#' @param stage \code{"main"} (default) or \code{"pilot"}: which of
#'   \code{fit$sweep_history$main} / \code{fit$sweep_history$pilot} to plot
#'   when \code{hist} is a \code{glmerb} fit.
#' @param stage_label Title label; defaults to the sweep history's stage.
#' @name plot_mean_convergence
#' @aliases plot_mean_convergence.glmerb
#' @order 2
#' @method plot_mean_convergence glmerb
#' @exportS3Method glmbayesCore::plot_mean_convergence
plot_mean_convergence.glmerb <- function(
    hist,
    coef_focus = NULL,
    component = c("fixef", "precision"),
    whitened = FALSE,
    engine = c("base", "ggplot"),
    n_chains,
    conf_level = 0.95,
    stage = c("main", "pilot"),
    stage_label = NULL,
    ...
) {
  component <- match.arg(component)
  engine <- match.arg(engine)
  stage <- match.arg(stage)
  inp <- .glmerb_convergence_inputs(hist, stage)
  glmbayesCore::plot_mean_convergence(
    inp$hist,
    coef_focus  = coef_focus,
    component   = component,
    whitened    = whitened,
    engine      = engine,
    n_chains    = if (missing(n_chains)) inp$n_chains else n_chains,
    conf_level  = conf_level,
    stage_label = if (is.null(stage_label)) inp$hist$stage else stage_label,
    ...
  )
}
