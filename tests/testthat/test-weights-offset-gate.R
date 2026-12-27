## lmerb()/glmerb() stop straight after model_setup() when prior weights or an
## offset are given, since the samplers do not use them yet.  Priors come from
## Prior_Setup_GLMM() at its defaults on the same (unweighted) model.

test_that("lmerb() stops on weights and offset", {
  dat  <- lme4::sleepstudy
  n    <- nrow(dat)
  form <- Reaction ~ Days + (Days || Subject)
  ps   <- suppressMessages(Prior_Setup_GLMM(form, data = dat))
  expect_error(
    lmerb(form, data = dat, n = 10,
          pfamily_list = pfamily_list(ps),
          dispersion_ranef = ps$group.dispersion,
          weights = rep(2, n)),
    "non-unit 'weights'"
  )
  expect_error(
    lmerb(form, data = dat, n = 10,
          pfamily_list = pfamily_list(ps),
          dispersion_ranef = ps$group.dispersion,
          offset = rep(1, n)),
    "non-zero 'offset'"
  )
})

test_that("glmerb() stops on binomial trials given as weights", {
  ## Proportion response with the trials as prior weights (the glm
  ## convention). model_setup() does not take a two-column
  ## cbind(successes, failures) response. Prior_Setup_GLMM() is not gated,
  ## so the prior can come from the same weighted model.
  dat <- lme4::cbpp
  dat$prop <- dat$incidence / dat$size
  ps <- suppressWarnings(suppressMessages(Prior_Setup_GLMM(
    prop ~ 1 + (1 | herd),
    data = dat, family = binomial(), weights = dat$size
  )))
  expect_error(
    suppressWarnings(
      glmerb(prop ~ 1 + (1 | herd), data = dat, family = binomial(),
             n = 10, pfamily_list = pfamily_list(ps),
             weights = dat$size)
    ),
    "non-unit 'weights'"
  )
})
