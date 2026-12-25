## fixef(), ranef() and coef() for an lmerb() fit (README model:
## bayesrules::big_word_club, random intercept and distracted_ppvt slope by
## school).  lmebayes registers methods for the lme4 generics, so call them
## as lme4::fixef() and lme4::ranef() unless lme4 is attached.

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
  ps <- Prior_Setup_GLMM(form, data = dat, pop.pwt = 0.01)

  set.seed(1)
  fit <- lmerb(
    form,
    data             = dat,
    pfamily_list     = pfamily_list(ps),
    dispersion_ranef = ps$group.dispersion,
    n                = 200L
  )

  ## Fixed effects on the lmer scale, and the Block 2 hyperparameters
  ## (posterior mode, and the mean of the draws)
  lme4::fixef(fit)
  lme4::fixef(fit, type = "hyper")
  lme4::fixef(fit, type = "hyper.mean")

  ## Group-level coefficients: posterior means of the draws (default) or the
  ## posterior mode
  re <- lme4::ranef(fit)
  re
  summary(re, groups = levels(dat$school_id)[1:3])
  head(as.data.frame(re))
  head(lme4::ranef(fit, type = "mode")$school_id)

  ## Per-group coefficients in the layout of coef(<merMod>)
  head(coef(fit)$school_id)
  head(coef(fit, type = "mode")$school_id)
}
