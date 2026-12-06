# Manual validation: glmerb_topup() and glmerb_combine() on an airbnb_small
# Poisson glmerb fit.
#
# Model: reviews ~ walk_c + rating_c + (1 + rating_c || neighborhood), rwt
# 0.2. Fits the model with n1 draws, tops it up with n2 draws (reusing the
# certification of the first fit), combines them, and checks that the
# result has the single-fit structure, stacked and renumbered draws,
# concatenated ridge gaps with rebuilt weights, and a DIC recomputed on the
# combined draws. Mismatched fits must be rejected. No set.seed().
#
#   Rscript tests/manual/_glmerb_combine.R            # n1 = 1000, n2 = 500
#   Rscript tests/manual/_glmerb_combine.R 2000 1000
#
# From an R session, keep the combined fit:
#
#   fit <- source("tests/manual/_glmerb_combine.R")$value

args <- commandArgs(trailingOnly = TRUE)
n1 <- if (length(args) >= 1L) as.integer(args[1L]) else 1000L
n2 <- if (length(args) >= 2L) as.integer(args[2L]) else 500L
rwt <- 0.2

source("tests/manual/_load.R")
.manual_test_load()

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
fit_n <- function(n) {
  glmerb(form, data = dat, family = poisson(),
         pfamily_list = pfamily_list(ps), n = n, rwt = rwt, progbar = TRUE,
         topup = FALSE)
}

cat("\n=== glmerb_topup + glmerb_combine: airbnb_small, n = ", n1, " + ", n2,
    ", rwt = ", rwt, " ===\n\n", sep = "")
g1 <- fit_n(n1)
g2 <- glmerb_topup(g1, n = n2)
fit <- glmerb_combine(g1, g2)
N <- n1 + n2

## --- top-up reuses the plan --------------------------------------------------

stopifnot(identical(class(g2), class(g1)),
          identical(names(g2), names(g1)),
          nrow(as.matrix(g2$popef[[1L]])) == n2,
          g2$rwt == g1$rwt,
          g2$m_convergence == g1$m_convergence,
          identical(g2$convergence$ridge, g1$convergence$ridge),
          identical(g2$popef.mode, g1$popef.mode))
stopifnot(is.null(suppressMessages(glmerb_topup(g1, target_ess = 1))))
stopifnot(inherits(try(glmerb_topup(g1, n = 10, target_ess = 100),
                       silent = TRUE), "try-error"))
cat(sprintf("top-up: %d draws, ESS %.1f\n", n2, g2$ridge_weights$ess))

## --- structure ---------------------------------------------------------------

stopifnot(identical(class(fit), class(g1)),
          identical(names(fit), names(g1)),
          nrow(as.matrix(fit$popef[[1L]])) == N,
          fit$call$n == N)

## --- draws -------------------------------------------------------------------

d <- fit$groupef
stopifnot(identical(sort(unique(d$draw)), seq_len(N)),
          nrow(d) == nrow(g1$groupef) + nrow(g2$groupef))
d2 <- g2$groupef
re <- fit$model_setup$groupef.names
stopifnot(isTRUE(all.equal(as.matrix(d[d$draw == n1 + 1L, re]),
                           as.matrix(d2[d2$draw == 1L, re]),
                           check.attributes = FALSE)))
for (k in seq_along(fit$popef)) {
  stopifnot(isTRUE(all.equal(as.matrix(fit$popef[[k]]),
                             rbind(as.matrix(g1$popef[[k]]),
                                   as.matrix(g2$popef[[k]])),
                             check.attributes = FALSE)))
}

## --- ridge weights -----------------------------------------------------------

rw <- fit$ridge_weights
stopifnot(rw$n == N,
          isTRUE(all.equal(rw$h, c(g1$ridge_weights$h, g2$ridge_weights$h))))
cat(sprintf("ridge:  ESS %.1f of %d (runs %.1f of %d, %.1f of %d)  TV %.3g\n",
            rw$ess, N, g1$ridge_weights$ess, n1, g2$ridge_weights$ess, n2,
            rw$tv))

## --- DIC ---------------------------------------------------------------------

stopifnot(is.finite(fit$DIC))
e <- stats::extractAIC(fit)
stopifnot(isTRUE(all.equal(unname(e), c(fit$pD, fit$DIC))))
cat(sprintf("DIC:    combined %.2f  (runs %.2f, %.2f)  pD %.2f\n",
            fit$DIC, g1$DIC, g2$DIC, fit$pD))

## --- incompatible fits are rejected ------------------------------------------

err <- function(expr) tryCatch({ expr; NA_character_ },
                               error = function(e) conditionMessage(e))
stopifnot(!is.na(err(glmerb_combine(g1))))
g_bad <- g2
g_bad$rwt <- g_bad$rwt + 0.1
stopifnot(grepl("rwt", err(glmerb_combine(g1, g_bad))))

## --- methods -----------------------------------------------------------------

s <- summary(fit, groups = levels(dat$neighborhood))
print(s)
invisible(lme4::ranef(fit))
invisible(lme4::fixef(fit))
invisible(stats::coef(fit))
plot_var_convergence(fit)
plot_mean_convergence(fit)

cat("\n_glmerb_combine: OK\n")
invisible(fit)
