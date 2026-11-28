# Manual validation: glmerb Poisson on airbnb_small at rwt = 0.75 -- a heavy
# ridge where Pareto k may reach the problematic range (>= 0.7), to see how
# the [ridge] message and warning report it.
#
# Model and checks: see tests/manual/_glmerb_airbnb_small_ridge.R.
# TV and Pareto k are reported, not asserted; a ridge warning is captured and
# printed rather than failing the script. The DIC checks still apply.
# Sampler: rwt set below; otherwise glmerb() defaults. No set.seed().
# Main draws n = 4000 (optional trailing arg sets n). progbar = TRUE only.
#
#   Rscript tests/manual/test_glmerb_airbnb_small_rwt075.R
#   Rscript tests/manual/test_glmerb_airbnb_small_rwt075.R 1000
#
# From an R session, keep the fit (e.g. for plot_var_convergence()):
#
#   fit <- source("tests/manual/test_glmerb_airbnb_small_rwt075.R")$value

args <- commandArgs(trailingOnly = TRUE)
n_draws <- if (length(args) >= 1L) as.integer(args[1L]) else 4000L
rwt <- 0.75

source("tests/manual/_load.R")
.manual_test_load()
source("tests/manual/_glmerb_airbnb_small_ridge.R")

fit <- .run_glmerb_airbnb_small(rwt = rwt, n_draws = n_draws, k_max = NULL)

plot_var_convergence(fit)                        # intercept / slope screens, with band


cat("\ntest_glmerb_airbnb_small_rwt075: OK\n")
invisible(fit)
