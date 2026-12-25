#' Summarizing block-wise model fits
#'
#' @description
#' Summary methods for row-block fits: \code{\link[glmbayes]{lmb}} fits from
#' \code{\link{lmbBlock}} (class \code{"blmb"}) and
#' \code{\link[glmbayes]{glmb}} fits from \code{\link{glmbBlock}} (class
#' \code{"bglmb"}). Each applies \code{\link[glmbayes]{summary.glmb}} to every
#' block; the print methods follow \code{\link[glmbayes]{summary.mlmb}} with
#' per-block sections.
#'
#' @param object An object of class \code{"blmb"} from \code{\link{lmbBlock}}
#'   or \code{"bglmb"} from \code{\link{glmbBlock}}.
#' @param x An object of class \code{"summary.blmb"} or \code{"summary.bglmb"}.
#' @param digits Number of significant digits for printing.
#' @param \ldots Passed to \code{\link[glmbayes]{summary.glmb}} or print methods.
#' @return \code{summary.blmb} and \code{summary.bglmb} return a named list of
#'   \code{"summary.glmb"} objects, one per block, with class
#'   \code{"summary.blmb"} or \code{"summary.bglmb"}.
#' @family blockfuns
#' @name summary.blmb
#' @aliases summary.blmb print.summary.blmb summary.bglmb print.summary.bglmb
NULL

#' @rdname summary.blmb
#' @example inst/examples/Ex_lmbBlock.R
#' @export
#' @method summary blmb
summary.blmb <- function(object, ...) {
  res <- lapply(object, function(fit) {
    s <- summary(fit, ...)
    s$call <- fit$call
    s
  })
  names(res) <- names(object)
  attr(res, "blmb_call") <- attr(object, "call")
  attr(res, "coef_means") <- .blmb_coef_means_matrix(object)
  attr(res, "dic_table") <- .blmb_dic_table(object)
  class(res) <- "summary.blmb"
  res
}

#' @rdname summary.blmb
#' @export
#' @method print summary.blmb
print.summary.blmb <- function(
    x,
    digits = max(3, getOption("digits") - 3),
    ...
) {
  cl <- attr(x, "blmb_call")
  if (!is.null(cl)) {
    cat("\nCall:\n")
    if (is.call(cl)) {
      cat(paste(deparse(cl, width.cutoff = 500L), collapse = "\n"), "\n")
    } else {
      print(cl)
    }
  }

  cm <- attr(x, "coef_means")
  if (!is.null(cm) && length(cm)) {
    cat("\nPosterior mean coefficients (rows = blocks):\n")
    print.default(
      format(cm, digits = digits),
      print.gap = 2L,
      quote = FALSE
    )
  }

  dic_tab <- attr(x, "dic_table")
  if (!is.null(dic_tab) && nrow(dic_tab) >= 1L) {
    cat("\nBayesian fit (per block):\n")
    print.default(
      format(dic_tab, digits = digits),
      print.gap = 2L,
      quote = FALSE
    )
    cat(
      "Sum DIC:",
      format(sum(dic_tab[, "DIC"]), digits = digits),
      "\n",
      sep = ""
    )
  }

  for (nm in names(x)) {
    cat("\nBlock", nm, ":\n")
    print(x[[nm]], digits = digits, ...)
  }
  invisible(x)
}
