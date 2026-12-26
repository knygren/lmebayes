#' Human-readable sampler-engine label for \code{print()}/\code{summary()} headers
#'
#' \code{sim_method_used} is \code{"DEFAULT"} exactly when the exact-iid
#' engine ran (\code{\link[glmbayesCore]{rLMMNormal_reg_known_vcov_iid}} /
#' \code{rLMMNormal_joint_iid()} in \pkg{glmbayesCore}), and
#' \code{"TWO_BLOCK_GIBBS"} whenever the two-block Gibbs engine ran instead
#' (either because \code{sim_method = "TWO_BLOCK_GIBBS"} was requested, or
#' because the model has no iid engine at all -- e.g. any
#' \code{dIndependent_Normal_Gamma} Block~2 component). \code{NULL}/missing
#' (e.g. \code{simulate = FALSE}, no sampler ran) also reports
#' \code{"two-block Gibbs"}, matching pre-\code{sim_method} behavior.
#' @noRd
.lmerb_engine_label <- function(sim_method_used) {
  if (identical(sim_method_used, "DEFAULT")) "exact iid" else "two-block Gibbs"
}

#' Reference fit backing calibration/summary tables for an \code{lmerb}/
#' \code{glmerb} object.
#'
#' Prefers \code{object$glmmTMB} when present: the reference for every
#' non-Gaussian \code{glmerb} fit (binomial, Poisson, Gamma), and for
#' Gaussian fits whose \code{dispformula} requested per-group dispersion
#' (where \code{object$lmer}/\code{object$glmer}, the plain
#' pooled-dispersion fit, would misreport per-group residual variance and
#' fixed-effect SEs). Falls back to \code{object$lmer}/\code{object$glmer}
#' otherwise (Gaussian with \code{dispformula = ~1}, or a failed glmmTMB
#' fit).
#' @noRd
## Label of the reference fit returned by .lmerb_reference_fit(): "glmmTMB"
## (non-Gaussian models, or per-group dispersion), otherwise "glmer" / "lmer".
#' @noRd
.lmerb_reference_label <- function(object) {
  ref <- tryCatch(.lmerb_reference_fit(object), error = function(e) NULL)
  if (inherits(ref, "glmmTMB")) {
    "glmmTMB"
  } else if (inherits(object, "glmerb")) {
    "glmer"
  } else {
    "lmer"
  }
}

.lmerb_reference_fit <- function(object) {
  if (!is.null(object$glmmTMB)) {
    return(object$glmmTMB)
  }
  if (inherits(object, "glmerb")) {
    if (is.null(object$glmer)) {
      stop("glmerb fit is missing component 'glmer'.", call. = FALSE)
    }
    return(object$glmer)
  }
  if (is.null(object$lmer)) {
    stop("lmerb fit is missing component 'lmer'.", call. = FALSE)
  }
  object$lmer
}


#' @noRd
.lmebayes_stage_v2_fixef <- function(
    out,
    fixef_mode,
    fixef_init,
    re_names,
    group_levels,
    n
) {
  x <- list(
    fixef_draws            = out$fixef_draws,
    coefficients           = out$coefficients,
    dispersion_fixef_draws = out$dispersion_fixef_draws,
    iters_fixef_draws      = out$iters_fixef_draws,
    iters_ranef_draws      = out$iters_ranef_draws,
    mu_all_last            = out$mu_all_last,
    re_coef_names          = re_names,
    group_levels           = group_levels,
    n                      = n
  )
  glmbayesCore:::.two_block_as_staged_names(
    x,
    fixef_mode = fixef_mode,
    fixef_init = fixef_init
  )
}

#' Whether every population component is dNormal
#' @noRd
.lmebayes_all_dnormal <- function(pfamily_list) {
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

#' Stop unless every population component is dNormal
#' @noRd
.lmebayes_require_dnormal <- function(pfamily_list, fn_name) {
  if (.lmebayes_all_dnormal(pfamily_list)) {
    return(invisible(TRUE))
  }
  stop(
    fn_name, "() requires every population component to be dNormal(). ",
    "Estimated between-group variances are not fitted by lmebayes.",
    call. = FALSE
  )
}

