# Manual: glmerb probit (book_banning, all states) at rwt = 0.75. Same data,
# formula and prior setup as the logit test_glmerb_book_banning_rwt075.R.
# Heavy ridge; Pareto k may reach >= 0.7. The ridge warning is captured and
# printed, not fatal. The "compare" mode-weights option also reports the
# ridge rate and sweep count under observed and Fisher weights.
#
#   Rscript tests/manual/test_glmerb_book_banning_probit_rwt075.R          # n = 4000
#   Rscript tests/manual/test_glmerb_book_banning_probit_rwt075.R 1000     # quicker
#
# From an R session, keep the fit (e.g. for plot_var_convergence()):
#
#   fit <- source("tests/manual/test_glmerb_book_banning_probit_rwt075.R")$value

#options(lmebayesCore.block_timing = TRUE,
#        lmebayesCore.mode_weights = "compare")

options(lmebayesCore.offset_bound = "compare")


args <- commandArgs(trailingOnly = TRUE)
n_arg <- suppressWarnings(as.integer(args[1L]))
n_draws <- if (length(args) >= 1L && !is.na(n_arg)) n_arg else 4000L
rwt <- 0.75

source("tests/manual/_load.R")
.manual_test_load()
source("tests/manual/_glmerb_book_banning_ridge.R")

fit <- .run_glmerb_book_banning(rwt = rwt, n_draws = n_draws, k_max = NULL,
                                link = "probit")

plot_var_convergence(fit)                        # intercept / slope screens, with band

plot_mean_convergence(fit)


cat("\ntest_glmerb_book_banning_probit_rwt075: OK\n")
invisible(fit)
