# Manual: glmerb cloglog (book_banning, all states) at rwt = 0.02 (default
# accuracy). Same data, formula and prior setup as the logit
# test_glmerb_book_banning_dic.R. Ridge distance (TV, ESS, Pareto k; asserts
# k < 0.7), DIC vs a dbinom() recomputation, extractAIC(), and the summary
# printed for every state. The "compare" mode-weights option also reports the
# ridge rate and sweep count under observed and Fisher weights, and the
# observed-weight check against the ridge curvature.
#
#   Rscript tests/manual/test_glmerb_book_banning_cloglog_dic.R          # n = 500
#   Rscript tests/manual/test_glmerb_book_banning_cloglog_dic.R 1000     # n = 1000
#
# From an R session, keep the fit (e.g. for plot_var_convergence()):
#
#   fit <- source("tests/manual/test_glmerb_book_banning_cloglog_dic.R")$value

options(lmebayesCore.mode_weights = "compare")

args <- commandArgs(trailingOnly = TRUE)
n_arg <- suppressWarnings(as.integer(args[1L]))
n_draws <- if (length(args) >= 1L && !is.na(n_arg)) n_arg else 500L
rwt <- 0.02

source("tests/manual/_load.R")
.manual_test_load()
source("tests/manual/_glmerb_book_banning_ridge.R")

fit <- .run_glmerb_book_banning(rwt = rwt, n_draws = n_draws, k_max = 0.7,
                                link = "cloglog")

plot_var_convergence(fit)                        # intercept / slope screens, with band

plot_mean_convergence(fit)


cat("\ntest_glmerb_book_banning_cloglog_dic: OK\n")
invisible(fit)
