#' Summarizing per-group residual variances
#'
#' @description
#' Lists the per-group residual variances \eqn{\sigma^2_j} of a fit in which
#' \code{dispersion_ranef} is a named numeric vector of fixed, known
#' per-group values (\code{dispformula = ~group};
#' \code{dispersion_mode == "fixed_vector"}). \code{\link{summary.lmerb}}
#' leaves out the residual-variance row for such fits, since there is no
#' single pooled value, so the per-group values are shown here instead.
#'
#' Each \eqn{\sigma^2_j} is known and constant, so nothing about it is
#' sampled: the result is one table of the fixed per-group values next to
#' the pooled \code{lmer}/\code{glmer} residual variance and its square
#' root, for reference.
#'
#' Per-group \code{\link{dGamma_list}()} priors (a random \eqn{\sigma^2_j}
#' per group) are not supported by \code{lmerb()} or \code{glmerb()}: no
#' convergence bound is available yet for that sampler.
#'
#' @param object An \code{lmerb} or \code{glmerb} fit.
#' @param type \code{"both"} (default), \code{"prior"}, or \code{"overview"}.
#'   For fixed per-group values only the \code{"prior"} table exists.
#' @param digits Number of significant digits for printing.
#' @param \ldots Ignored.
#' @return An object of class \code{"summary.sigma2.lmerb"}. Its \code{prior}
#'   component is the table of fixed per-group values; \code{overview} and
#'   \code{percentiles} are \code{NULL}. Also \code{group_name},
#'   \code{n_groups}, \code{simulated}, \code{mode} and \code{mer_label}.
#'   \code{as.data.frame()} returns the table.
#' @seealso \code{\link{summary.lmerb}}, \code{\link{lmerb}}.
#' @family mixedmethods
#' @example inst/examples/Ex_summary_sigma2.R
#' @export
summary_sigma2 <- function(object, ...) {
  UseMethod("summary_sigma2")
}

#' @rdname summary_sigma2
#' @export
#' @method summary_sigma2 lmerb
summary_sigma2.lmerb <- function(
    object,
    type = c("both", "prior", "overview"),
    digits = max(3L, getOption("digits") - 3L),
    ...
) {
  type <- match.arg(type)
  .lmerb_summary_sigma2_build(object, type, digits)
}

#' @rdname summary_sigma2
#' @export
#' @method summary_sigma2 glmerb
summary_sigma2.glmerb <- function(
    object,
    type = c("both", "prior", "overview"),
    digits = max(3L, getOption("digits") - 3L),
    ...
) {
  type <- match.arg(type)
  .lmerb_summary_sigma2_build(object, type, digits)
}

#' @keywords internal
#' @noRd
.lmerb_summary_sigma2_build <- function(object, type, digits) {
  if (!inherits(object, c("lmerb", "glmerb"))) {
    stop("object must be an lmerb or glmerb fit.", call. = FALSE)
  }
  mode <- object$prior$dispersion_mode
  if (!isTRUE(mode %in% c("gamma_list", "fixed_vector"))) {
    stop(
      "summary_sigma2() applies only when dispersion_ranef is per-group: ",
      "a named numeric vector of fixed values (dispersion_mode = ",
      "\"fixed_vector\"); got dispersion_mode = '", mode, "'.",
      call. = FALSE
    )
  }
  re_names  <- object$model_setup$groupef.names
  popef_draws <- if (!is.null(object$popef)) object$popef else object$fixef
  simulated <- !is.null(.lmerb_groupef_draws(object))
  n_draws   <- if (simulated && length(re_names)) {
    nrow(popef_draws[[re_names[1L]]])
  } else {
    NULL
  }
  mer_label <- if (inherits(object, "glmerb")) "glmer" else "lmer"

  if (identical(mode, "fixed_vector")) {
    prior <- .lmerb_sigma2_fixed_vector_overview(object)
    if (is.null(prior) || nrow(prior) == 0L) {
      stop(
        "No per-group fixed sigma^2 values found on ",
        "object$prior$group.dispersion.",
        call. = FALSE
      )
    }
    return(structure(
      list(
        call        = object$call,
        formula     = object$formula,
        type        = type,
        digits      = digits,
        group_name  = object$model_setup$group_name,
        n_groups    = nlevels(object$model_setup$group),
        simulated   = FALSE,
        n           = n_draws,
        mer_label   = mer_label,
        mode        = mode,
        prior       = if (type %in% c("both", "prior")) prior else NULL,
        overview    = NULL,
        percentiles = NULL
      ),
      class = "summary.sigma2.lmerb"
    ))
  }

  prior <- .lmerb_sigma2_gamma_list_prior_overview(object)
  if (is.null(prior) || nrow(prior) == 0L) {
    stop(
      "No per-group sigma^2 prior information found on object$prior.",
      call. = FALSE
    )
  }
  overview <- .lmerb_sigma2_gamma_list_posterior_overview(
    object, simulated = simulated, n_draws = n_draws
  )
  percentiles <- .lmerb_sigma2_gamma_list_percentiles_overview(
    object, simulated = simulated
  )

  structure(
    list(
      call        = object$call,
      formula     = object$formula,
      type        = type,
      digits      = digits,
      group_name  = object$model_setup$group_name,
      n_groups    = nlevels(object$model_setup$group),
      simulated   = simulated,
      n           = n_draws,
      mer_label   = mer_label,
      mode        = mode,
      prior       = if (type %in% c("both", "prior")) prior else NULL,
      overview    = if (type %in% c("both", "overview")) overview else NULL,
      percentiles = if (type %in% c("both", "overview")) percentiles else NULL
    ),
    class = "summary.sigma2.lmerb"
  )
}

#' @rdname summary_sigma2
#' @param x An object of class \code{"summary.sigma2.lmerb"}.
#' @export
#' @method print summary.sigma2.lmerb
print.summary.sigma2.lmerb <- function(x, digits = NULL, ...) {
  if (is.null(digits)) {
    digits <- x$digits
  }
  if (is.null(digits)) {
    digits <- max(3L, getOption("digits") - 3L)
  }
  mer_label <- if (!is.null(x$mer_label)) x$mer_label else "lmer"

  cat("Measurement dispersion (sigma^2, per group)\n")
  if (!is.null(x$formula)) {
    cat("Formula:", deparse1(x$formula), "\n")
  }
  cat(sprintf(
    "Groups: %s (%d level(s))",
    x$group_name, x$n_groups
  ))
  if (identical(x$mode, "fixed_vector")) {
    cat("  [fixed, known values; nothing sampled]\n\n")
  } else if (isTRUE(x$simulated)) {
    cat(sprintf("  [%d draws]\n\n", x$n))
  } else {
    cat("  [ICM only; no stored draws]\n\n")
  }

  if (!is.null(x$prior) && nrow(x$prior) > 0L) {
    if (identical(x$mode, "fixed_vector")) {
      cat(sprintf("Fixed values and %s reference:\n\n", mer_label))
    } else {
      cat(sprintf("Prior and %s reference:\n\n", mer_label))
    }
    .lmerb_print_summary_table(x$prior, digits = digits)
  }

  if (!is.null(x$overview) && nrow(x$overview) > 0L) {
    cat("\nOverview:\n")
    stats::printCoefmat(
      round(x$overview, digits = digits),
      digits = digits,
      quote = FALSE
    )
    if (!isTRUE(x$simulated)) {
      cat("\n  (Run with simulate = TRUE for MCMC means, SDs, and tail probabilities.)\n")
    }
  }

  if (!is.null(x$percentiles) && nrow(x$percentiles) > 0L) {
    cat("\nDistribution percentiles (sigma^2):\n\n")
    print(round(x$percentiles, digits = digits), right = TRUE)
  }

  invisible(x)
}

#' @rdname summary_sigma2
#' @param x An object of class \code{"summary.sigma2.lmerb"}.
#' @param row.names Ignored.
#' @export
#' @method as.data.frame summary.sigma2.lmerb
as.data.frame.summary.sigma2.lmerb <- function(x, row.names = NULL, ...) {
  if (is.null(x$prior)) {
    out <- x$overview
  } else if (is.null(x$overview)) {
    out <- x$prior
  } else {
    pri <- x$prior
    ovw <- x$overview
    ovw_cols <- setdiff(colnames(ovw), intersect(colnames(pri), colnames(ovw)))
    out <- cbind(pri, ovw[, ovw_cols, drop = FALSE])
  }
  if (!is.null(out)) {
    out[[x$group_name]] <- rownames(out)
    out <- out[, c(x$group_name, setdiff(names(out), x$group_name)), drop = FALSE]
    rownames(out) <- NULL
  }
  out
}
