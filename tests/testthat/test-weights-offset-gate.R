## Prior weights and an offset: lmerb() uses them on the exact route (fixed
## sigma^2, sim_method = "DEFAULT", or simulate = FALSE); glmerb() and the
## other routes stop rather than ignore them.  Priors come from
## Prior_Setup_GLMM() at its defaults on the same (unweighted) model.

test_that("lmerb(): weights and offset on the exact route; two-block route gated", {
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

  ## The two-block route does not use them yet.
  expect_error(
    lmerb(form, data = dat, n = 20,
          pfamily_list = pfamily_list(ps),
          dispersion_ranef = ps$group.dispersion,
          sim_method = "TWO_BLOCK_GIBBS",
          offset = rep(1, n)),
    "exact iid route"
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
