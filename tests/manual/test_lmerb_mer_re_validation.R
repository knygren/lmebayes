# Manual validation: lmerb Gibbs + mer_full vs chain-mean RE.

# Run after major sampler / Block~2 / centering changes.

#

# Sampler: lmerb() defaults (tv_tol, gap_tol, mode_gap_max). No set.seed().

# Main draws: n = 1000 (Gaussian). progbar = TRUE only.

#

# Routes:

#   rLMMNormal_reg_known_vcov       (Big Word Club; Block~2 vs lmer + RE cor)

#

#   Rscript tests/manual/test_lmerb_mer_re_validation.R



source("tests/manual/_load.R")
source("tests/manual/_bwc_lmerb_fixture.R")
.manual_test_load()
source("tests/manual/_block2_fixef_validate.R")
.bind_manual_block2_fixef()
source("tests/manual/_lmerb_re_validate.R")
.bind_lmerb_re_validate()



N_GAUSSIAN <- 1000L



## --- Shared Big Word Club model (see _bwc_lmerb_fixture.R) -------------------



fx <- .prepare_bwc_lmerb_manual(pwt = 0.01)

dat  <- fx$dat

form <- fx$form

expected_re <- fx$design$re_coef_names

stopifnot(identical(

  expected_re,

  c("(Intercept)", "distracted_ppvt", "distracted_a1")

))



## --- 1. Gaussian known vcov (Ex_12-style) ------------------------------------



ps <- fx$ps



cat("\n=== lmerb Gaussian known vcov; n =", N_GAUSSIAN, "===\n\n")

fit <- lmerb(

  form,

  data             = dat,

  pfamily_list     = pfamily_list(ps),

  dispersion_ranef = ps$dispersion_ranef,

  n                = N_GAUSSIAN,

  progbar          = TRUE

)



stopifnot(inherits(fit, "lmerb"))

re_names <- fit$model_setup$re_coef_names

stopifnot(identical(re_names, expected_re))

n_draws <- nrow(fit$fixef[[re_names[1L]]])

stopifnot(identical(n_draws, N_GAUSSIAN))



.validate_manual_block2_fixef(fit, label = "Gaussian known vcov")



.validate_lmerb_re(fit, label = "Gaussian known vcov")

cat("\ntest_lmerb_mer_re_validation: OK\n")
