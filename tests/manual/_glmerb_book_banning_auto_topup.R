# Manual validation: automatic top-up inside glmerb() on book_banning, where
# the ridge ESS falls well short of n (about 0.94 per draw at the raised
# rwt), so the top-up is a real share of the run.
#
# Model: demo Ex_19 / data-raw/bb_1.R, logit, rwt 0.01 with
# rwt_lambda_max = 0.98 (raised to about 0.21), glmerb() defaults otherwise
# (gradient, newton and topup TRUE). The main run takes about 25 minutes at
# n = 1000 and asks for confirmation; answer y. No set.seed().
#
#   Rscript tests/manual/_glmerb_book_banning_auto_topup.R        # n = 1000
#   Rscript tests/manual/_glmerb_book_banning_auto_topup.R 2000
#
# From an R session, keep the fit:
#
#   fit <- source("tests/manual/_glmerb_book_banning_auto_topup.R")$value

args <- commandArgs(trailingOnly = TRUE)
n <- if (length(args) >= 1L) as.integer(args[1L]) else 1000L

source("tests/manual/_load.R")
.manual_test_load()

rows <- function(f) nrow(as.matrix(f$popef[[1L]]))

data("book_banning", package = "bayesrules", envir = environment())
dat <- book_banning
st_vars <- c("political_value_index", "median_income", "hs_grad_rate")
dat <- dat[stats::complete.cases(dat[, c("removed", "explicit", "language",
                                         "violent", "state", st_vars)]), ]
dat$removed_i  <- as.integer(as.character(dat$removed)  == "1")
dat$explicit_i <- as.integer(as.character(dat$explicit) == "1")
dat$language_i <- as.integer(as.character(dat$language) == "1")
dat$violent_i  <- as.integer(as.character(dat$violent)  == "1")
st <- unique(dat[, c("state", st_vars)])
z  <- function(v) as.numeric(scale(st[[v]]))[match(dat$state, st$state)]
dat$pvi_c    <- z("political_value_index")
dat$income_c <- z("median_income")
dat$hs_c     <- z("hs_grad_rate")
dat$state    <- droplevels(factor(dat$state))

form <- removed_i ~ explicit_i + language_i + violent_i + pvi_c + income_c +
  hs_c + (1 + explicit_i + language_i + violent_i || state)
ps <- Prior_Setup_GLMM(form, data = dat, family = binomial(), pop.pwt = 0.01)

cat("\n=== glmerb defaults with automatic top-up: book_banning, n = ", n,
    " ===\n\n", sep = "")
fit <- glmerb(form, data = dat, family = binomial(),
              pfamily_list = pfamily_list(ps), n = n, rwt = 0.01,
              rwt_lambda_max = 0.98, progbar = TRUE)

tp <- fit$convergence$topup
stopifnot(isTRUE(fit$newton), !is.null(tp), tp$n_main == n,
          rows(fit) == n + tp$n_topup,
          fit$ridge_weights$n == rows(fit),
          identical(sort(unique(fit$groupef$draw)), seq_len(rows(fit))),
          is.finite(fit$DIC))
rw <- fit$ridge_weights
cat(sprintf(paste0("\ntop-up: main ESS %.1f of %d, %d draws added (%.1f%%), ",
                   "pooled ESS %.1f of %d (target %d %s)\n"),
            tp$ess_main, n, tp$n_topup, 100 * tp$n_topup / n, tp$ess_pooled,
            rows(fit), n, if (tp$ess_pooled >= n) "reached" else "missed"))
cat(sprintf("ridge: rwt %.4g, TV %.3g, Pareto k %.2f;  DIC %.2f (pD %.2f)\n",
            fit$rwt, rw$tv, rw$k_hat, fit$DIC, fit$pD))

print(summary(fit))

cat("\n_glmerb_book_banning_auto_topup: OK\n")
invisible(fit)
