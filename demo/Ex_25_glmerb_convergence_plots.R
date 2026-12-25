## Demo: convergence plots for a certified glmerb() run (airbnb_small, Poisson)
##
## glmerb() certifies how many Gibbs sweeps each chain needs: a Monte Carlo
## sweep certificate (gradient and Newton steps, on by default) bounds the
## total-variation distance of every stored draw from the target.  Each
## stored draw is the last state of an independent chain, and the sweep
## history records the cross-chain means and variances of the population
## effects at every sweep.  plot_mean_convergence() and plot_var_convergence()
## show that history, so they are meant for a certified run like this one.
##
##   demo("Ex_25_glmerb_convergence_plots", package = "lmebayes")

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

## Default settings: certificate on, 1000 chains.
set.seed(1)
fit <- glmerb(
  form,
  data         = dat,
  family       = poisson(),
  pfamily_list = pfamily_list(ps),
  n            = 1000L
)

cat("\nCertified sweeps per chain (m_convergence):",
    fit$convergence$m_convergence, "\n")
cat("Timing run:", fit$convergence$n_pilot, "chains\n\n")

hist_main <- fit$sweep_history$main
print(hist_main, max_sweeps = 5)

## Means: each trace is a coefficient's cross-chain mean minus its reference
## mean, divided by the cross-chain SD at that sweep.  A settled run scatters
## around zero with no trend, well before the last (certified) sweep.
plot_mean_convergence(hist_main)

## Variances: each trace is a coefficient's cross-chain variance divided by
## its reference variance.  A settled run flattens near 1.
plot_var_convergence(hist_main)

## One coefficient at a time: the population mean of the rating_c slope.
focus <- list(c("rating_c", "(Intercept)"))
plot_mean_convergence(hist_main, coef_focus = focus)
plot_var_convergence(hist_main, coef_focus = focus)

## The walk_c effect on the neighborhood intercepts.
focus2 <- list(c("(Intercept)", "walk_c"))
plot_mean_convergence(hist_main, coef_focus = focus2)
plot_var_convergence(hist_main, coef_focus = focus2)

## The timing run (a few chains, used only to estimate the run time) has its
## own history; with so few chains its traces are much noisier.
if (!is.null(fit$sweep_history$pilot)) {
  plot_mean_convergence(fit$sweep_history$pilot)
  plot_var_convergence(fit$sweep_history$pilot)
}
