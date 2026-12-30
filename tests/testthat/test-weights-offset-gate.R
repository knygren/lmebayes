## Prior weights and an offset: lmerb() uses them (fixed sigma^2 on the exact
## and two-block routes, or a pooled dGamma() sigma^2); glmerb() stops rather
## than ignore them.  Priors come from
## Prior_Setup_GLMM() at its defaults on the same (unweighted) model.

test_that("lmerb(): weights on the exact and two-block routes", {
  dat  <- lme4::sleepstudy
  n    <- nrow(dat)
  form <- Reaction ~ Days + (Days || Subject)
  ps   <- suppressMessages(Prior_Setup_GLMM(form, data = dat))
  quiet <- function(expr) { utils::capture.output(r <- suppressMessages(expr)); r }

  ## Integer weights give the same posterior as replicated observations.
  set.seed(12)
  w <- sample(1:3, n, replace = TRUE)
  f_w <- quiet(lmerb(form, data = dat, n = 20, simulate = FALSE,
                     pfamily_list = pfamily_list(ps),
                     dispersion_ranef = ps$group.dispersion,
                     weights = w))
  f_rep <- quiet(lmerb(form, data = dat[rep(seq_len(n), w), ], n = 20,
                       simulate = FALSE,
                       pfamily_list = pfamily_list(ps),
                       dispersion_ranef = ps$group.dispersion))
  expect_equal(unlist(lme4::fixef(f_w, type = "hyper")),
               unlist(lme4::fixef(f_rep, type = "hyper")), tolerance = 1e-8)

  ## The two-block route uses them too: its certified start is the exact
  ## mode, so it matches the exact route's.
  f_tb <- quiet(lmerb(form, data = dat, n = 20,
                      pfamily_list = pfamily_list(ps),
                      dispersion_ranef = ps$group.dispersion,
                      sim_method = "TWO_BLOCK_GIBBS", progbar = FALSE,
                      weights = w))
  expect_equal(unlist(lme4::fixef(f_tb, type = "hyper")),
               unlist(lme4::fixef(f_w, type = "hyper")), tolerance = 1e-8)
})

test_that("glmerb(): binomial trials as weights equal the Bernoulli rows", {
  skip_on_cran()
  ## Proportion response with the trials as prior weights (the glm
  ## convention), against one Bernoulli row per trial.
  dat <- lme4::cbpp
  dat <- dat[dat$size > 0, ]
  dat$prop <- dat$incidence / dat$size
  bern <- do.call(rbind, lapply(seq_len(nrow(dat)), function(i) {
    data.frame(herd = dat$herd[i],
               prop = c(rep(1, dat$incidence[i]), rep(0, dat$size[i] - dat$incidence[i])))
  }))
  ps <- suppressWarnings(suppressMessages(Prior_Setup_GLMM(
    prop ~ 1 + (1 | herd), data = dat, family = binomial(), weights = size
  )))
  utils::capture.output(f_w <- suppressWarnings(suppressMessages(
    glmerb(prop ~ 1 + (1 | herd), data = dat, family = binomial(), n = 10,
           weights = size, pfamily_list = pfamily_list(ps), simulate = FALSE))))
  utils::capture.output(f_b <- suppressWarnings(suppressMessages(
    glmerb(prop ~ 1 + (1 | herd), data = bern, family = binomial(), n = 10,
           pfamily_list = pfamily_list(ps), simulate = FALSE))))
  expect_equal(unlist(f_w$popef.mode), unlist(f_b$popef.mode), tolerance = 1e-5)
})

test_that("summary(lmerb()): pooled dGamma() sigma^2 row shows its posterior mode and proposals", {
  dat  <- lme4::sleepstudy
  form <- Reaction ~ Days + (Days || Subject)
  ps   <- suppressMessages(Prior_Setup_GLMM(form, data = dat))
  m    <- ps$group.ing_prior
  disp <- dGamma(shape = m$shape, rate = m$rate,
                 beta = matrix(0, 1, 1, dimnames = list("(Intercept)", NULL)),
                 Inv_Dispersion = TRUE,
                 disp_lower = m$disp_lower, disp_upper = m$disp_upper)
  set.seed(20)
  utils::capture.output(fit <- suppressMessages(
    lmerb(form, data = dat, pfamily_list = pfamily_list(ps),
          dispersion_ranef = disp, n = 200, progbar = FALSE)
  ))
  expect_length(fit$group.dispersion.mode, 1L)
  sm <- summary(fit)
  ov <- sm$tau2_overview
  ## Post.Mode is the posterior mode, not the prior E[sigma^2].
  expect_equal(ov["Residual", "Post.Mode"], fit$group.dispersion.mode)
  expect_false(isTRUE(all.equal(ov["Residual", "Post.Mode"], m$rate / (m$shape - 1))))
  if ("Cand/draw" %in% colnames(ov)) {
    expect_equal(ov["Residual", "Cand/draw"], mean(fit$group.dispersion.iters))
  }
})

test_that("lmerb(): weights and offset are looked up in data first, as in lmer()", {
  dat  <- lme4::sleepstudy
  form <- Reaction ~ Days + (Days || Subject)
  set.seed(14)
  dat$w <- sample(1:3, nrow(dat), replace = TRUE)
  dat$o <- 5 * dat$Days
  ps <- suppressMessages(do.call(Prior_Setup_GLMM,
                                 list(form, data = dat, weights = dat$w, offset = dat$o)))
  quiet <- function(expr) { utils::capture.output(r <- suppressMessages(expr)); r }
  ## stray objects with the same names must not be used
  w <- stats::runif(378)
  o <- numeric(0)
  f_nse <- quiet(lmerb(form, data = dat, n = 20, simulate = FALSE,
                       pfamily_list = pfamily_list(ps),
                       dispersion_ranef = ps$group.dispersion,
                       weights = w, offset = o))
  f_vec <- quiet(lmerb(form, data = dat, n = 20, simulate = FALSE,
                       pfamily_list = pfamily_list(ps),
                       dispersion_ranef = ps$group.dispersion,
                       weights = dat$w, offset = dat$o))
  expect_equal(unlist(lme4::fixef(f_nse, type = "hyper")),
               unlist(lme4::fixef(f_vec, type = "hyper")), tolerance = 1e-10)
  ## subset is looked up in data too
  f_sub <- quiet(lmerb(form, data = dat, n = 20, simulate = FALSE,
                       pfamily_list = pfamily_list(ps),
                       dispersion_ranef = ps$group.dispersion,
                       subset = Days > 0))
  expect_equal(length(f_sub$model_setup$y), sum(dat$Days > 0))
})

test_that("glmerb(): the glmmTMB reference uses the same subset as the design", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  dat <- lme4::cbpp
  dat$prop <- dat$incidence / dat$size
  ps <- suppressWarnings(suppressMessages(Prior_Setup_GLMM(
    prop ~ 1 + (1 | herd), data = dat, family = binomial(), weights = size,
    subset = period != "1")))
  utils::capture.output(f <- suppressWarnings(suppressMessages(
    glmerb(prop ~ 1 + (1 | herd), data = dat, family = binomial(), n = 10,
           weights = size, subset = period != "1",
           pfamily_list = pfamily_list(ps), simulate = FALSE))))
  n_design <- length(f$model_setup$y)
  expect_equal(n_design, sum(dat$period != "1"))
  expect_equal(stats::nobs(f$glmmTMB), n_design)
  expect_equal(stats::nobs(f$glmer), n_design)
})
