# Manual validation: glmerb Poisson on the full airbnb data at rwt = 0.01
# (default accuracy) -- ridge distance, DIC, and per-group summary.
#
# Model and checks: see tests/manual/_glmerb_airbnb_ridge.R (7 fixed effects,
# 3 uncorrelated random effects over 43 neighborhoods). Compare TV and elapsed
# time with test_glmerb_airbnb_small_dic.R. Here Pareto k must be below 0.7.
# Sampler: rwt set below; otherwise glmerb() defaults. No set.seed().
# Main draws n = 4000 (optional trailing arg sets n). progbar = TRUE only.
#
#   Rscript tests/manual/test_glmerb_airbnb_dic.R
#   Rscript tests/manual/test_glmerb_airbnb_dic.R 1000
#
# From an R session, keep the fit (e.g. for plot_var_convergence()):
#
#   fit <- source("tests/manual/test_glmerb_airbnb_dic.R")$value

args <- commandArgs(trailingOnly = TRUE)
n_draws <- if (length(args) >= 1L) as.integer(args[1L]) else 4000L
rwt <- 0.01

source("tests/manual/_load.R")
.manual_test_load()
source("tests/manual/_glmerb_airbnb_ridge.R")

fit <- .run_glmerb_airbnb(rwt = rwt, n_draws = n_draws, k_max = 0.7)

plot_var_convergence(fit)                        # intercept / slope screens, with band

plot_mean_convergence(fit)


cat("\ntest_glmerb_airbnb_dic: OK\n")
invisible(fit)
