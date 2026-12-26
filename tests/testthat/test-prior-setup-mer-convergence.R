## Binomial models calibrate from a glmmTMB reference fit; a glmer
## convergence problem alone is only a warning.  On this model (all six
## reasons, Ex_18) glmer does not converge, while glmmTMB converges to a
## singular fit (zero variance for lgbtq_i), so Prior_Setup_GLMM() stops at
## its zero-variance check.
test_that("Prior_Setup_GLMM stops on the singular Ex_18 reference fit", {
  skip_on_cran()
  skip_if_not_installed("bayesrules")

  data(book_banning, package = "bayesrules", envir = environment())
  reasons <- c(
    "explicit", "antifamily", "occult",
    "language", "lgbtq", "violent"
  )
  dat <- book_banning[, c("state", "removed", reasons)]
  dat <- dat[stats::complete.cases(dat), ]
  dat$removed_i <- as.integer(dat$removed == TRUE | dat$removed == 1L)
  for (v in reasons) {
    dat[[paste0(v, "_i")]] <- as.integer(dat[[v]] == TRUE | dat[[v]] == 1L)
  }

  fix <- paste(paste0(reasons, "_i"), collapse = " + ")
  re <- paste0(
    "(1 + ", paste(paste0(reasons, "_i"), collapse = " + "), " || state)"
  )
  form <- stats::as.formula(paste("removed_i ~", fix, "+", re))

  expect_error(
    suppressWarnings(
      Prior_Setup_GLMM(form, dat, family = binomial(), pop.pwt = 0.01)
    ),
    "random-effect variance is zero or on the boundary",
    fixed = FALSE
  )
})

test_that("Prior_Setup_GLMM accepts a converged reference fit (violent only, Ex_16)", {
  skip_on_cran()
  skip_if_not_installed("bayesrules")

  data(book_banning, package = "bayesrules", envir = environment())
  dat <- book_banning[, c("state", "removed", "violent")]
  dat <- dat[stats::complete.cases(dat), ]
  dat$removed_i <- as.integer(dat$removed == TRUE | dat$removed == 1L)
  dat$violent_i <- as.integer(dat$violent == TRUE | dat$violent == 1L)

  form <- removed_i ~ violent_i + (1 + violent_i || state)
  ps <- Prior_Setup_GLMM(form, dat, family = binomial(), pop.pwt = 0.01)

  expect_s3_class(ps, "Prior_Setup_GLMM")
  expect_s3_class(ps$fit_ref, "glmmTMB")
  expect_identical(ps$calibration_source, "glmmTMB")
  expect_true(inherits(ps$mer_fit, "glmerMod"))
})
