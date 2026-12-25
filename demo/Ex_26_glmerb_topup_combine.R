## Demo: adding draws with glmerb_topup() and pooling with glmerb_combine()
## (airbnb_small, Poisson)
##
## glmerb() draws from a ridged posterior (ridge weight rwt) and reweights
## the draws to the target with Pareto-smoothed importance sampling.  The
## effective sample size (ESS) of those weights is below the number of draws.
## By default glmerb() adds draws itself until the ESS reaches n with
## probability 0.95 (topup = TRUE).  This demo switches that off, adds draws
## by hand with glmerb_topup(), which reuses the certified plan of the first
## fit, and pools the two with glmerb_combine().
##
##   demo("Ex_26_glmerb_topup_combine", package = "lmebayes")

if (!requireNamespace("bayesrules", quietly = TRUE)) {
  stop("This demo requires the 'bayesrules' package.", call. = FALSE)
}

## Model of demo("Ex_14_glmerb_airbnb_small"): review counts for Chicago
## Airbnb listings, with a neighborhood random intercept and rating_c random
## slope; neighborhood walkability (walk_c) predicts the intercepts.

data(airbnb_small, package = "bayesrules")
dat <- airbnb_small
dat$rating_c <- dat$rating - mean(dat$rating, na.rm = TRUE)
dat$walk_c   <- dat$walk_score - mean(dat$walk_score, na.rm = TRUE)
dat <- dat[complete.cases(dat[, c("reviews", "rating_c", "walk_c",
                                  "neighborhood")]), ]
dat$neighborhood <- droplevels(factor(dat$neighborhood))

form <- reviews ~ walk_c + rating_c + (1 + rating_c || neighborhood)
ps   <- Prior_Setup_GLMM(form, data = dat, family = poisson(), pop.pwt = 0.01)

## First run: 500 draws, no automatic top-up.
set.seed(1)
fit <- glmerb(
  form,
  data         = dat,
  family       = poisson(),
  pfamily_list = pfamily_list(ps),
  n            = 500L,
  topup        = FALSE
)
rw <- fit$ridge_weights
cat(sprintf("\nFirst run: %d draws, ESS %.1f, Pareto k %.2f\n\n",
            rw$n, rw$ess, rw$k_hat))

## Top-up: enough further draws for the pooled ESS to reach 1000 with
## probability 0.95.  The setup (reference fit, ICM mode, certificate,
## sweeps per chain) is taken from fit, so only the new chains are run.
top <- glmerb_topup(fit, target_ess = 1000)
cat(sprintf("Top-up: %d further draws\n", top$ridge_weights$n))

## Pool the two runs; the importance weights are rebuilt over all draws.
pooled <- glmerb_combine(fit, top)
rwp <- pooled$ridge_weights
cat(sprintf("Pooled: %d draws, ESS %.1f, Pareto k %.2f\n\n",
            rwp$n, rwp$ess, rwp$k_hat))

## The certification is that of the first fit.
stopifnot(identical(pooled$convergence$m_convergence,
                    fit$convergence$m_convergence))

## Posterior means of the population effects: first run, top-up, pooled.
re_names <- pooled$model_setup$groupef.names
means_of <- function(f) unlist(lapply(re_names, function(k) f$popef.means[[k]]))
tab <- cbind(first = means_of(fit), topup = means_of(top), pooled = means_of(pooled))
rownames(tab) <- unlist(lapply(re_names, function(k)
  paste0(k, "::", names(pooled$popef.means[[k]]))))
print(round(tab, 4))

## The pooled fit works with every method of a single fit.
summary(pooled)
