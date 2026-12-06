# Manual validation: automatic top-up inside glmerb() (gradient, newton and
# topup all TRUE by default).
#
# Model: airbnb_small reviews ~ walk_c + rating_c + (1 + rating_c ||
# neighborhood), Poisson, n 4000 at rwt 0.2 (ESS/n ~ 0.995, so the top-up
# adds a few dozen draws; at rwt = 0.01 ESS/n ~ 0.9997 and it adds one or
# two). Checks that the default fit tops up to ESS >= n and returns the
# pooled draws as one fit, that topup = FALSE and newton = FALSE return
# exactly the requested draws (n_check = 500, to keep them short), and that
# a Gaussian fit on the defaults prints no "'gradient' / 'newton' ignored"
# message. No set.seed(). For a larger top-up see
# _glmerb_book_banning_auto_topup.R.
#
#   Rscript tests/manual/_glmerb_auto_topup.R             # n = 4000, rwt = 0.2
#   Rscript tests/manual/_glmerb_auto_topup.R 1000 0.01
#
# From an R session, keep the default fit:
#
#   fit <- source("tests/manual/_glmerb_auto_topup.R")$value

args <- commandArgs(trailingOnly = TRUE)
n <- if (length(args) >= 1L) as.integer(args[1L]) else 4000L
rwt <- if (length(args) >= 2L) as.numeric(args[2L]) else 0.2
n_check <- 500L

source("tests/manual/_load.R")
.manual_test_load()

rows <- function(f) nrow(as.matrix(f$popef[[1L]]))
messages_of <- function(expr) {
  m <- character()
  withCallingHandlers(expr, message = function(c) {
    m <<- c(m, conditionMessage(c))
    invokeRestart("muffleMessage")
  })
  m
}

data("airbnb_small", package = "bayesrules", envir = environment())
dat <- airbnb_small
dat$rating_c <- dat$rating - mean(dat$rating, na.rm = TRUE)
dat$walk_c   <- dat$walk_score - mean(dat$walk_score, na.rm = TRUE)
dat <- dat[stats::complete.cases(dat[, c(
  "reviews", "rating_c", "walk_c", "neighborhood"
)]), ]
dat$neighborhood <- droplevels(factor(dat$neighborhood))

form <- reviews ~ walk_c + rating_c + (1 + rating_c || neighborhood)
ps <- Prior_Setup_GLMM(form, data = dat, family = poisson(), pop.pwt = 0.01)
fit_n <- function(n_draws = n, ...) {
  glmerb(form, data = dat, family = poisson(), pfamily_list = pfamily_list(ps),
         n = n_draws, rwt = rwt, progbar = TRUE, ...)
}

## --- 1. defaults: certificate, Newton step and top-up ------------------------

cat("\n=== 1. glmerb defaults: airbnb_small, n = ", n, ", rwt = ", rwt,
    " ===\n\n", sep = "")
fit <- fit_n()
tp <- fit$convergence$topup
stopifnot(isTRUE(fit$gradient), isTRUE(fit$newton), is.finite(fit$DIC))
if (is.null(tp)) {
  cat("\nNo top-up: the main run already reached ESS", n, "\n")
  stopifnot(rows(fit) == n)
} else {
  stopifnot(tp$n_main == n, tp$n_topup >= 1L,
            rows(fit) == n + tp$n_topup,
            fit$ridge_weights$n == rows(fit),
            identical(sort(unique(fit$groupef$draw)), seq_len(rows(fit))),
            isTRUE(all.equal(tp$ess_pooled, fit$ridge_weights$ess)))
  cat(sprintf(paste0("\ntop-up: main ESS %.1f of %d, %d draws added, pooled ",
                     "ESS %.1f of %d (target %d %s)\n"),
              tp$ess_main, n, tp$n_topup, tp$ess_pooled, rows(fit), n,
              if (tp$ess_pooled >= n) "reached" else "missed"))
}

## --- 2. topup = FALSE and newton = FALSE return exactly n_check draws --------

cat("\n=== 2. n = ", n_check, ": topup = FALSE, then gradient = newton = ",
    "FALSE ===\n\n", sep = "")
fit_nt <- fit_n(n_check, topup = FALSE)
stopifnot(rows(fit_nt) == n_check, is.null(fit_nt$convergence$topup),
          isTRUE(fit_nt$newton))
fit_nn <- fit_n(n_check, gradient = FALSE, newton = FALSE)
stopifnot(rows(fit_nn) == n_check, is.null(fit_nn$convergence$topup),
          !isTRUE(fit_nn$newton))
cat(sprintf(paste0("m_convergence: defaults %d, topup = FALSE %d, ",
                   "a priori bound %d\n"),
            fit$m_convergence, fit_nt$m_convergence, fit_nn$m_convergence))

## --- 3. Gaussian on the defaults: no 'ignored' message -----------------------

cat("\n=== 3. glmerb(family = gaussian()) messages ===\n\n")
data(sleepstudy, package = "lme4", envir = environment())
sl <- sleepstudy
sl$Subject <- factor(sl$Subject)
fs <- Reaction ~ Days + (Days || Subject)
pss <- Prior_Setup_GLMM(fs, data = sl, pop.pwt = 0.01)
fit_gauss <- function(...) {
  suppressWarnings(glmerb(fs, data = sl, family = gaussian(),
                          pfamily_list = pfamily_list(pss),
                          dispersion_ranef = pss$group.dispersion, n = 50L,
                          ...))
}
m_def <- messages_of(fit_gauss())
m_exp <- messages_of(fit_gauss(newton = TRUE))
stopifnot(!any(grepl("ignored", m_def)), any(grepl("ignored", m_exp)))
cat("defaults: no 'ignored' message; newton = TRUE supplied: shown\n")

## --- methods -----------------------------------------------------------------

print(summary(fit))
invisible(lme4::ranef(fit))
invisible(stats::coef(fit))

cat("\n_glmerb_auto_topup: OK\n")
invisible(fit)
