# Manual: glmerb cloglog (book_banning, all states) at rwt = 0.25. Same data,
# formula and prior setup as the logit test_glmerb_book_banning_rwt025.R.
# Faster than rwt = 0.02; TV may sit a bit above 0.01. TV / Pareto k /
# elapsed are reported, not asserted. The "compare" mode-weights option also
# reports the ridge rate and sweep count under observed and Fisher weights.
#
#   Rscript tests/manual/test_glmerb_book_banning_cloglog_rwt025.R          # n = 4000
#   Rscript tests/manual/test_glmerb_book_banning_cloglog_rwt025.R 1000     # quicker
#
# From an R session, keep the fit (e.g. for plot_var_convergence()):
#
#   fit <- source("tests/manual/test_glmerb_book_banning_cloglog_rwt025.R")$value

options(lmebayesCore.mode_weights = "compare")

args <- commandArgs(trailingOnly = TRUE)
n_arg <- suppressWarnings(as.integer(args[1L]))
n_draws <- if (length(args) >= 1L && !is.na(n_arg)) n_arg else 4000L
rwt <- 0.25

source("tests/manual/_load.R")
.manual_test_load()
source("tests/manual/_glmerb_book_banning_ridge.R")

fit <- .run_glmerb_book_banning(rwt = rwt, n_draws = n_draws, k_max = NULL,
                                link = "cloglog")

plot_var_convergence(fit)                        # intercept / slope screens, with band

plot_mean_convergence(fit)


cat("\ntest_glmerb_book_banning_cloglog_rwt025: OK\n")
invisible(fit)
