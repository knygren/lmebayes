## weight_type at the lmebayes entry points: precision is the default and
## frequency is refused for mixed models until that path exists.

test_that("lmerb(): weight_type defaults to precision; frequency weights match replicated rows", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  expect_identical(formals(lmerb)$weight_type, "precision")
  expect_identical(formals(glmerb)$weight_type, "precision")

  data(sleepstudy, package = "lme4", envir = environment())
  dat <- sleepstudy
  dat$Subject <- factor(dat$Subject)
  set.seed(14)
  dat$w <- sample(1:3, nrow(dat), replace = TRUE)
  dr <- dat[rep(seq_len(nrow(dat)), dat$w), ]
  form <- Reaction ~ Days + (Days || Subject)
  ps <- Prior_Setup_GLMM(form, data = dr)
  set.seed(2L)
  f_f <- lmerb(form, data = dat, weights = w, weight_type = "frequency",
               pfamily_list = pfamily_list(ps),
               dispersion_ranef = ps$group.dispersion, n = 50L, progbar = FALSE)
  set.seed(2L)
  f_r <- lmerb(form, data = dr,
               pfamily_list = pfamily_list(ps),
               dispersion_ranef = ps$group.dispersion, n = 50L, progbar = FALSE)
  expect_identical(f_f$model_setup$weight_type, "frequency")
  expect_s3_class(f_f$glmmTMB, "glmmTMB")
  expect_equal(unlist(f_f$popef.mode), unlist(f_r$popef.mode), tolerance = 1e-6)
  expect_output(print(f_f), "glmmTMB reference fit", fixed = TRUE)
})

test_that("glmerb(gaussian()): reference fit uses lmer() directly and follows REML", {
  skip_on_cran()
  data(sleepstudy, package = "lme4", envir = environment())
  dat <- sleepstudy
  dat$Subject <- factor(dat$Subject)
  form <- Reaction ~ Days + (Days || Subject)
  ps <- Prior_Setup_GLMM(form, data = dat)
  fit_g <- function(reml) {
    set.seed(1L)
    expect_no_warning(
      f <- glmerb(form, data = dat, family = gaussian(),
                  pfamily_list = pfamily_list(ps),
                  dispersion_ranef = ps$group.dispersion,
                  n = 10L, progbar = FALSE, REML = reml)
    )
    f
  }
  f_reml <- fit_g(TRUE)
  f_ml   <- fit_g(FALSE)
  expect_true(lme4::isREML(f_reml$glmer))
  expect_false(lme4::isREML(f_ml$glmer))
  ## same reference as lmerb() / lmer() with the same REML setting
  expect_equal(lme4::VarCorr(f_ml$glmer)$Subject[1],
               lme4::VarCorr(lme4::lmer(form, data = dat, REML = FALSE))$Subject[1],
               tolerance = 1e-6)
})
