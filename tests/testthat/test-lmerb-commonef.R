## Common effects in lmerb(): a fixed effect without a matching random effect
## (Days in Reaction ~ Days + (1 | Subject)) is one coefficient shared by
## every group, drawn exactly with the population effects (glmbayesCore).

ce_dat <- lme4::sleepstudy
ce_form <- Reaction ~ Days + (1 | Subject)

ce_fit <- function(formula = ce_form, simulate = TRUE, n = 200L) {
  ps <- suppressMessages(Prior_Setup_GLMM(formula, data = ce_dat))
  set.seed(11)
  suppressMessages(lmerb(
    formula, data = ce_dat, pfamily_list = pfamily_list(ps),
    dispersion_ranef = ps$group.dispersion, n = n, simulate = simulate,
    progbar = FALSE
  ))
}

test_that("lmerb() stores the common effects", {
  fit <- ce_fit()
  expect_equal(dim(fit$commonef), c(200L, 1L))
  expect_identical(names(fit$commonef.mode), "Days")
  expect_identical(names(fit$commonef.means), "Days")
  ## close to lmer's estimate (default prior: mean 0, pwt 0.01)
  ref <- lme4::fixef(fit$lmer)[["Days"]]
  expect_lt(abs(fit$commonef.mode[["Days"]] - 0.99 * ref), 0.05)
  expect_output(print(fit), "(common)", fixed = TRUE)

  pt <- ce_fit(simulate = FALSE)
  expect_null(pt$commonef)
  expect_equal(pt$commonef.mode, fit$commonef.mode, tolerance = 1e-8)
  expect_output(print(pt), "(common)", fixed = TRUE)
})

test_that("fixef() and coef() include the common effects", {
  fit <- ce_fit()
  h <- fixef(fit, type = "hyper")
  expect_true(".commonef.Days" %in% names(h))
  expect_equal(h[[".commonef.Days"]], fit$commonef.mode[["Days"]])
  hm <- fixef(fit, type = "hyper.mean")
  expect_equal(hm[[".commonef.Days"]], fit$commonef.means[["Days"]])
  ## reference fit: an ordinary fixed effect
  expect_true("Days" %in% names(fixef(fit)))

  ## coef(): one column per fixed effect, as coef(merMod), with the common
  ## effect repeated in every group's row
  cf <- coef(fit, type = "mode")$Subject
  expect_identical(colnames(cf), colnames(coef(fit$lmer)$Subject))
  expect_true(all(cf$Days == fit$commonef.mode[["Days"]]))
  cm <- coef(fit)$Subject
  expect_true(all(cm$Days == fit$commonef.means[["Days"]]))

  ## no random intercept: the intercept is the common effect
  fit0 <- ce_fit(Reaction ~ Days + (0 + Days | Subject), simulate = FALSE)
  expect_identical(names(fit0$commonef.mode), "(Intercept)")
  cf0 <- suppressWarnings(coef(fit0))$Subject
  expect_identical(colnames(cf0), c("(Intercept)", "Days"))
  expect_true(all(cf0[["(Intercept)"]] == fit0$commonef.mode[["(Intercept)"]]))
})

test_that("summary() reports the common effects", {
  fit <- ce_fit()
  sm <- summary(fit)
  expect_identical(rownames(sm$commonef$coefficients), "Days")
  expect_identical(colnames(sm$commonef$coefficients1)[3:4], c("lmer", "lmer.se"))
  expect_equal(sm$commonef$coefficients1[["Days", "lmer"]],
               lme4::fixef(fit$lmer)[["Days"]])
  expect_equal(dim(sm$commonef$Percentiles), c(1L, 7L))
  expect_output(print(sm), "Common effects (same for every group)", fixed = TRUE)

  sm_pt <- summary(ce_fit(simulate = FALSE))
  expect_identical(colnames(sm_pt$commonef$coefficients), "Post.Mode")
  expect_null(sm_pt$commonef$Percentiles)

  ## models without common effects: nothing added
  ps <- suppressMessages(Prior_Setup_GLMM(Reaction ~ Days + (Days || Subject), data = ce_dat))
  fit2 <- suppressMessages(lmerb(
    Reaction ~ Days + (Days || Subject), data = ce_dat,
    pfamily_list = pfamily_list(ps), dispersion_ranef = ps$group.dispersion,
    n = 50L, progbar = FALSE
  ))
  expect_null(fit2$commonef.mode)
  expect_null(summary(fit2)$commonef)
  expect_false(any(grepl("commonef", names(fixef(fit2, type = "hyper")))))
})

test_that("the two-block route stops with common effects", {
  ps <- suppressMessages(Prior_Setup_GLMM(ce_form, data = ce_dat))
  expect_error(
    suppressMessages(lmerb(
      ce_form, data = ce_dat, pfamily_list = pfamily_list(ps),
      dispersion_ranef = ps$group.dispersion, n = 10L,
      sim_method = "TWO_BLOCK_GIBBS", progbar = FALSE
    )),
    "not by the two-block Gibbs sampler", fixed = TRUE
  )
})

test_that("glmerb(family = gaussian()) fits common effects as lmerb() does", {
  ps <- suppressMessages(Prior_Setup_GLMM(ce_form, data = ce_dat))
  pf <- pfamily_list(ps)
  fit_args <- list(ce_form, data = ce_dat, pfamily_list = pf,
                   dispersion_ranef = ps$group.dispersion, progbar = FALSE)

  ## point estimates: the same exact solve
  pt_l <- suppressMessages(do.call(lmerb, c(fit_args, list(simulate = FALSE))))
  pt_g <- suppressMessages(do.call(glmerb, c(fit_args, list(family = gaussian(),
                                                         simulate = FALSE))))
  expect_equal(pt_g$commonef.mode, pt_l$commonef.mode, tolerance = 1e-10)
  expect_null(pt_g[["commonef"]])
  expect_output(print(pt_g), "(common)", fixed = TRUE)

  ## draws
  set.seed(5)
  fg <- suppressMessages(do.call(glmerb, c(fit_args, list(family = gaussian(), n = 300L))))
  expect_equal(dim(fg[["commonef"]]), c(300L, 1L))
  expect_equal(fg$commonef.means, colMeans(fg[["commonef"]]))
  expect_lt(abs(fg$commonef.means[["Days"]] - pt_l$commonef.mode[["Days"]]),
            4 * stats::sd(fg[["commonef"]][, 1]) / sqrt(300))
  expect_output(print(fg), "(common)", fixed = TRUE)
  sm <- summary(fg)
  expect_identical(rownames(sm$commonef$coefficients), "Days")
  expect_output(print(sm), "Common effects (same for every group)", fixed = TRUE)
  expect_true(".commonef.Days" %in% names(fixef(fg, type = "hyper")))
  expect_true(all(coef(fg)$Subject$Days == fg$commonef.means[["Days"]]))

  ## combining two fits pools the common-effect draws
  set.seed(6)
  fg2 <- suppressMessages(do.call(glmerb, c(fit_args, list(family = gaussian(), n = 200L))))
  cb <- glmerb_combine(fg, fg2)
  expect_equal(cb[["commonef"]], rbind(fg[["commonef"]], fg2[["commonef"]]))
  expect_equal(cb$commonef.means, colMeans(cb[["commonef"]]))
})

test_that("glmerb() stops on common effects for other families", {
  dat <- ce_dat
  set.seed(8)
  dat$y <- stats::rpois(nrow(dat), 3)
  expect_error(
    suppressMessages(glmerb(y ~ Days + (1 | Subject), data = dat, family = poisson(),
                            pfamily_list = list("(Intercept)" = dNormal(
                              mu = 0, Sigma = matrix(1), dispersion = 1)),
                            n = 10L, progbar = FALSE)),
    "gaussian() only", fixed = TRUE
  )
})
