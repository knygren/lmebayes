#' Shared Big Word Club model for manual lmerb validation scripts.
#'
#' Same \code{dat}, \code{form}, and school levels as
#' \code{test_lmerb_bwc_fixed_dispersion.R} and
#' \code{test_lmerb_bwc_dgamma.R}. Only the residual-dispersion prior
#' differs across those scripts. Population priors are the default
#' \code{pfamily_list(ps)}, with known between-group variances.
#'
#' After the usual NA / complete-case filter, every remaining school is
#' kept, including schools whose within-group design is rank-deficient.
#' Those schools stay in the fit: the Gaussian prior identifies the
#' deficient directions, and the level-2 rank check uses the estimable
#' schools.
#'
#' @param pop.pwt Prior weight for the population-level setup.
#' @return List with \code{dat}, \code{form}, \code{design}, \code{ps}.
#' @keywords internal
.prepare_bwc_lmerb_manual <- function(pop.pwt = 0.01) {
  data(big_word_club, package = "bayesrules")
  dat <- big_word_club
  dat$school_id <- factor(dat$school_id)
  dat <- subset(
    dat,
    !is.na(score_ppvt) &
      !is.na(invalid_ppvt) & invalid_ppvt == 0L &
      complete.cases(dat[, c(
        "score_ppvt", "distracted_a1", "distracted_ppvt",
        "private_school", "title1", "free_reduced_lunch", "school_id"
      )])
  )
  dat$school_id <- droplevels(dat$school_id)

  form <- score_ppvt ~
    private_school + title1 + free_reduced_lunch +
    distracted_ppvt + distracted_a1 +
    free_reduced_lunch:distracted_a1 +
    (1 + distracted_ppvt + distracted_a1 || school_id)

  design <- model_setup(form, data = dat)
  stopifnot(identical(nlevels(dat$school_id), 47L))
  stopifnot(identical(length(design$groupef.rank), 47L))
  stopifnot(all(design$popef.rank))

  ps <- Prior_Setup_GLMM(form, data = dat, pop.pwt = pop.pwt)
  list(dat = dat, form = form, design = design, ps = ps)
}
