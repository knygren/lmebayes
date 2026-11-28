# Manual validation: glmerb Poisson on airbnb_small at rwt = 0.25 -- a faster
# run whose total variation distance to the rwt = 0 posterior may sit a bit
# above 0.01.
#
# Model and checks: see tests/manual/_glmerb_airbnb_small_ridge.R.
# TV and Pareto k are reported, not asserted; compare TV and elapsed time
# with test_glmerb_airbnb_small_dic.R (rwt = 0.01).
# Sampler: rwt set below; otherwise glmerb() defaults. No set.seed().
# Main draws n = 4000 (optional trailing arg sets n). progbar = TRUE only.
#
#   Rscript tests/manual/test_glmerb_airbnb_small_rwt025.R
#   Rscript tests/manual/test_glmerb_airbnb_small_rwt025.R 1000
#
# From an R session, keep the fit (e.g. for plot_var_convergence()):
#
#   fit <- source("tests/manual/test_glmerb_airbnb_small_rwt025.R")$value

args <- commandArgs(trailingOnly = TRUE)
n_draws <- if (length(args) >= 1L) as.integer(args[1L]) else 4000L
rwt <- 0.25

source("tests/manual/_load.R")
.manual_test_load()
source("tests/manual/_glmerb_airbnb_small_ridge.R")

fit <- .run_glmerb_airbnb(rwt = rwt, n_draws = n_draws, k_max = NULL)


plot_var_convergence(fit)                        # intercept / slope screens, with band

plot_mean_convergence(fit)


cat("\ntest_glmerb_airbnb_small_rwt025: OK\n")
invisible(fit)
