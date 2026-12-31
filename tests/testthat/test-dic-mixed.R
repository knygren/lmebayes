## DIC of lmerb() and glmerb() fits: the observation-level (conditional)
## deviance of glmbayesCore (DESIGN_model_comparison.md, round 1b).

dm_dat <- lme4::sleepstudy

dm_fit <- function(formula, fun = lmerb, simulate = TRUE, n = 400L, seed = 3, ...) {
  ps <- suppressMessages(Prior_Setup_GLMM(formula, data = dm_dat))
  set.seed(seed)
  suppressMessages(fun(
    formula, data = dm_dat, pfamily_list = pfamily_list(ps),
    dispersion_ranef = ps$group.dispersion, n = n, simulate = simulate,
    progbar = FALSE, ...
  ))
}

## Direct computation from the stored draws: Gaussian log density per
## observation, sigma^2 fixed at the fit's value.
dm_brute <- function(fit) {
  d <- fit$model_setup
  ge <- fit$groupef
  re <- d$groupef.names
  S <- max(ge$draw)
  s2 <- fit$group.dispersion
  eta_s <- function(s) {
    B <- as.matrix(ge[ge$draw == s, re, drop = FALSE])
    rownames(B) <- ge[ge$draw == s, d$group_name]
    e <- rowSums(as.matrix(d$D)[, re, drop = FALSE] * B[as.character(d$group), , drop = FALSE])
    if (!is.null(fit[["commonef"]])) e <- e + as.vector(d$X_common %*% fit[["commonef"]][s, ])
    e
  }
  dev <- function(eta) -2 * sum(stats::dnorm(d$y, eta, sqrt(s2), log = TRUE))
  etas <- lapply(seq_len(S), eta_s)
  Dbar <- mean(vapply(etas, dev, numeric(1)))
  Dthetabar <- dev(Reduce(`+`, etas) / S)
  c(pD = Dbar - Dthetabar, DIC = 2 * Dbar - Dthetabar)
}

test_that("lmerb() stores the observation-level DIC", {
  fit <- dm_fit(Reaction ~ Days + (Days || Subject))
  expect_true(all(c("Dbar", "Dthetabar", "pD", "DIC") %in% names(fit)))
  expect_equal(extractAIC(fit), dm_brute(fit), tolerance = 1e-8)
  ## pD between complete pooling (2 coefficients) and no pooling (18 x 2)
  expect_gt(fit$pD, 2)
  expect_lt(fit$pD, 36)
  expect_output(print(fit), "DIC:", fixed = TRUE)
  sm <- summary(fit)
  expect_equal(unname(sm$dic[c("pD", "DIC")]), unname(extractAIC(fit)))
  expect_output(print(sm), "observation-level deviance", fixed = TRUE)

  ## with a common effect: alpha enters the linear predictor
  fit_ce <- dm_fit(Reaction ~ Days + (1 | Subject))
  expect_equal(extractAIC(fit_ce), dm_brute(fit_ce), tolerance = 1e-8)
  ## the random-slope model fits sleepstudy better
  expect_lt(fit$DIC, fit_ce$DIC)

  ## no draws: no DIC
  pt <- dm_fit(Reaction ~ Days + (Days || Subject), simulate = FALSE)
  expect_null(pt$DIC)
  expect_null(extractAIC(pt))
})

test_that("glmerb(family = gaussian()) now has the same DIC as lmerb()", {
  f <- Reaction ~ Days + (Days || Subject)
  fl <- dm_fit(f, n = 2000L)
  fg <- dm_fit(f, fun = glmerb, n = 2000L, family = gaussian())
  expect_false(is.null(fg$DIC))
  expect_equal(extractAIC(fg), dm_brute(fg), tolerance = 1e-8)
  ## same model, independent draws: Monte Carlo agreement
  expect_lt(abs(fg$DIC - fl$DIC), 3)
  expect_lt(abs(fg$pD - fl$pD), 2)
})
