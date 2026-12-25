## Re-export glmbayes model-fitting entry points.  Each keeps a full help
## page inherited from glmbayes, so help(glmb) opens it directly when only
## lmebayes is attached.

#' @inherit glmbayes::lmb title description details params return seealso references examples
#' @export
lmb <- glmbayes::lmb

#' @inherit glmbayes::glmb title description details params return seealso references
#' @example inst/examples/Ex_glmb.R
#' @export
glmb <- glmbayes::glmb

#' @inherit glmbayes::directional_tail title description details params return seealso references examples
#' @export
directional_tail <- glmbayes::directional_tail
