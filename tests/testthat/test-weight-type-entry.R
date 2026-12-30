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

test_that("glmerb(Gamma, frequency): DIC equals the replicated-row DIC with the same draws", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(52)
  J <- 10L
  nj <- 6L
  g <- factor(rep(seq_len(J), each = nj))
  xg <- rep(stats::rnorm(J), each = nj)
  mu <- exp(1 + 0.3 * xg + rep(stats::rnorm(J, 0, 0.3), each = nj))
  dat <- data.frame(y = stats::rgamma(J * nj, shape = 4, rate = 4 / mu), xg = xg, g = g,
                    w = sample(1:3, J * nj, replace = TRUE))
  dr <- dat[rep(seq_len(nrow(dat)), dat$w), ]
  form <- y ~ xg + (1 | g)
  fam <- Gamma(link = "log")
  ps <- suppressWarnings(suppressMessages(Prior_Setup_GLMM(form, data = dr, family = fam)))
  set.seed(3L)
  utils::capture.output(f_f <- suppressWarnings(suppressMessages(
    glmerb(form, data = dat, family = fam, weights = w, weight_type = "frequency",
           pfamily_list = pfamily_list(ps), dispersion_ranef = ps$group.dispersion,
           n = 20L, progbar = FALSE))))
  expect_identical(f_f$model_setup$weight_type, "frequency")
  ## same group draws, replicated design: the frequency log-likelihood is the
  ## replicated one, so DIC matches exactly
  f_r <- f_f
  f_r$model_setup <- suppressWarnings(suppressMessages(
    glmbayesCore::model_setup(form, data = dr, family = fam, fit_mer = FALSE)))
  d_f <- .glmerb_dic(f_f)
  d_r <- .glmerb_dic(f_r)
  expect_equal(d_f$DIC, d_r$DIC, tolerance = 1e-8)
  expect_equal(d_f$pD, d_r$pD, tolerance = 1e-8)
})
