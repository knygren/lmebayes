# Manual validation: full Big Word Club model, known variances,
# fixed scalar residual dispersion.
#
# Keeps all 47 schools after the complete-case filter, including
# rank-deficient schools. Population priors are the default
# pfamily_list(ps), so every between-group variance is known.
# Residual dispersion is the fixed scalar ps$group.dispersion.
#
# Sampler: lmerb() defaults. No set.seed(). Main draws: n = 1000.
#
#   Rscript tests/manual/test_lmerb_bwc_fixed_dispersion.R

source("tests/manual/_load.R")
source("tests/manual/_bwc_lmerb_fixture.R")
.manual_test_load(load_glmbayes_core = TRUE)
source("tests/manual/_block2_fixef_validate.R")
.bind_manual_block2_fixef()
source("tests/manual/_lmerb_re_validate.R")
.bind_lmerb_re_validate()

N_DRAWS <- 1000L

fx <- .prepare_bwc_lmerb_manual(pop.pwt = 0.01)
dat <- fx$dat
form <- fx$form
ps <- fx$ps
pf <- pfamily_list(ps)
expected_re <- fx$design$groupef.names

stopifnot(identical(nlevels(dat$school_id), 47L))
stopifnot(identical(
  expected_re,
  c("(Intercept)", "distracted_ppvt", "distracted_a1")
))
stopifnot(all(vapply(pf, function(x) identical(x$pfamily, "dNormal"), logical(1L))))

cat("\n=== lmerb BWC, known variances, fixed residual dispersion; n =",
    N_DRAWS, "===\n\n")

fit <- lmerb(
  form,
  data             = dat,
  pfamily_list     = pf,
  dispersion_ranef = ps$group.dispersion,
  n                = N_DRAWS,
  progbar          = TRUE
)

stopifnot(inherits(fit, "lmerb"))
stopifnot(identical(fit$prior$dispersion_mode, "fixed"))
stopifnot(!isTRUE(fit$prior$any_non_normal))
stopifnot(identical(fit$model_setup$groupef.names, expected_re))
stopifnot(identical(nrow(fit$popef[[expected_re[1L]]]), N_DRAWS))
stopifnot(identical(fit$draw_engine, "rLMMNormal_joint_iid"))
stopifnot(identical(fit$convergence$method, "exact_iid"))
stopifnot(identical(as.integer(fit$m_convergence), 1L))
stopifnot(is.null(fit$pilot))
stopifnot(isTRUE(all.equal(
  as.numeric(fit$group.dispersion),
  as.numeric(ps$group.dispersion)
)))

stopifnot(is.matrix(fit$popef.dispersion))
stopifnot(identical(nrow(fit$popef.dispersion), N_DRAWS))
stopifnot(identical(colnames(fit$popef.dispersion), expected_re))
for (k in expected_re) {
  t2 <- fit$popef.dispersion[, k]
  stopifnot(stats::sd(t2) == 0)
  stopifnot(isTRUE(all.equal(
    unique(t2),
    pf[[k]]$prior_list$dispersion,
    tolerance = 1e-6
  )))
}

## All 47 schools: posterior SD can sit a little further below the lmer SE
## than the default 0.85 floor. Keep the printed ratio; use 0.80 for now.
.validate_manual_block2_fixef(
  fit,
  label = "BWC fixed dispersion, known variances",
  se_ratio_min = 0.80,
  se_ratio_min_null_effects = 0.80
)
.validate_lmerb_re(fit, label = "BWC fixed dispersion, known variances")

cat("\ntest_lmerb_bwc_fixed_dispersion: OK\n")
