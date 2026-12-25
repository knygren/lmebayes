## lmebayes README minimal working example: Gaussian LMM on
## bayesrules::big_word_club with a random intercept and a random
## distracted_ppvt slope by school.

if (requireNamespace("bayesrules", quietly = TRUE)) {

  data(big_word_club, package = "bayesrules")
  dat <- big_word_club
  dat$school_id <- factor(dat$school_id)
  dat <- subset(dat, !is.na(score_ppvt) & !is.na(invalid_ppvt) &
                  invalid_ppvt == 0L)
  dat <- dat[complete.cases(dat[, c("score_ppvt", "distracted_ppvt",
                                    "free_reduced_lunch", "school_id")]), ]

  form <- score_ppvt ~ free_reduced_lunch + distracted_ppvt +
    (1 + distracted_ppvt || school_id)

  ## Priors calibrated from a reference lmer fit (prior weight 0.01)
  ps <- Prior_Setup_GLMM(form, data = dat, pop.pwt = 0.01)

  ## Residual variance fixed at ps$group.dispersion: every variance is known,
  ## so the 1,000 default draws are exact and independent.
  fit <- lmerb(
    form,
    data             = dat,
    pfamily_list     = pfamily_list(ps),
    dispersion_ranef = ps$group.dispersion
  )

  print(fit)
  summary(fit)
  lme4::ranef(fit)
}
