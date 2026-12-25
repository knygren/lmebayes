## Demo: glmerb() hierarchical Gamma (log link) model for insurance claim
## severity on insuranceData::dataOhlsson (Swedish motorcycle insurance).
##
## Response: cost per claim (skadkost / antskad) for the policies with claims.
## Groups: the 7 geographic rating zones (zon), as defined in Ohlsson and
## Johansson (2010), "Non-Life Insurance Pricing with Generalized Linear
## Models": 1 = central parts of the three largest cities, 2 = suburbs and
## middle-sized cities, 3 = lesser towns, 4 = small towns and countryside,
## 5 = northern towns, 6 = northern countryside, 7 = Gotland.
## Within-zone predictor: vehicle age (fordald, centred, per decade).
##
##   sev ~ age10 + (1 + age10 || zon),   family = Gamma(link = "log")
##
## Older motorcycles cost less per claim, and the size of that effect differs
## between zones; zones with few claims are shrunk toward the overall pattern
## (credibility).  Zone 7 (Gotland) has very few claims.
##
## Dispersion: glmerb() needs the Gamma dispersion phi as a fixed value
## (dispersion_ranef).  The demo uses glmmTMB's maximum-likelihood estimate.
## lme4's glmer() reports a different, moment-type phi for Gamma models and
## leaves phi out of its own conditional modes, so its random effects are
## those of phi = 1; glmmTMB is the better reference for Gamma models.
##
## Weights: a policy with several claims has its average cost per claim as
## the response; the usual analysis would weight it by the number of claims.
## glmerb() does not use prior weights yet, so the demo is unweighted (the
## number of such policies is printed).
##
##   demo("Ex_29_glmerb_gamma_motorcycle", package = "lmebayes")

for (pkg in c("insuranceData", "glmmTMB")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("This demo requires the '", pkg, "' package.", call. = FALSE)
  }
}

data(dataOhlsson, package = "insuranceData", envir = environment())

dat <- dataOhlsson[dataOhlsson$antskad > 0, ]
dat$sev   <- dat$skadkost / dat$antskad
dat       <- dat[dat$sev > 0, ]
dat$zon   <- factor(dat$zon)
age_mean  <- mean(dat$fordald)
dat$age10 <- (dat$fordald - age_mean) / 10

cat(sprintf("%d policies with claims; %d of them with more than one claim\n",
            nrow(dat), sum(dat$antskad > 1)))
cat(sprintf("Vehicle age: mean %.1f years (age10 = (fordald - %.1f) / 10)\n",
            age_mean, age_mean))
cat("\nClaims and mean cost per claim (SEK) by zone:\n")
print(data.frame(
  claims    = as.vector(table(dat$zon)),
  mean_cost = round(as.vector(tapply(dat$sev, dat$zon, mean))),
  row.names = levels(dat$zon)
))

fam  <- Gamma(link = "log")
form <- sev ~ age10 + (1 + age10 || zon)

## --- glmmTMB reference fit and the dispersion phi ---------------------------
fit_tmb <- glmmTMB::glmmTMB(sev ~ age10 + diag(1 + age10 | zon),
                            data = dat, family = fam)
phi <- stats::sigma(fit_tmb)^2
cat(sprintf("\nglmmTMB: phi = %.3f (Gamma shape %.3f)\n", phi, 1 / phi))
print(glmmTMB::fixef(fit_tmb)$cond)

## --- Prior at package defaults, then the sampler -----------------------------
ps <- Prior_Setup_GLMM(form, data = dat, family = fam)
print(ps)

fit <- glmerb(
  form,
  data             = dat,
  family           = fam,
  pfamily_list     = pfamily_list(ps),
  dispersion_ranef = phi,
  n                = 1000L,
  ## rwt = 0.5 as in the book_banning demos: the zone effects are strongly
  ## shrunk, which makes the two Gibbs blocks dependent and the default
  ## rwt = 0.01 slow.  Check the [ridge] line (ESS, Pareto k) for the PSIS
  ## reweighting to rwt = 0.
  rwt              = 0.5,
  progbar          = TRUE
)

cat("\nm_convergence used:", fit$convergence$m_convergence, "\n")
rw <- fit$ridge_weights
if (!is.null(rw)) {
  cat(sprintf("PSIS reweighting to rwt = 0: ESS = %.0f of %d, Pareto k = %.2f\n",
              rw$ess, rw$n, rw$k_hat))
}

print(fit)
summary(fit)

## --- Population effects: posterior means vs glmmTMB ---------------------------
## fixef() is an lme4 generic (lmebayes registers the method), so call it as
## lme4::fixef() unless lme4 is attached.
pm <- lme4::fixef(fit, type = "hyper.mean")
b_int <- unname(pm[grep("^\\(Intercept\\)\\.\\(Intercept\\)$", names(pm))])
b_age <- unname(pm[grep("^age10\\.\\(Intercept\\)$", names(pm))])
cat("\nPopulation effects (posterior mean | glmmTMB):\n")
print(rbind(
  glmerb  = c(intercept = b_int, age10 = b_age),
  glmmTMB = glmmTMB::fixef(fit_tmb)$cond[c("(Intercept)", "age10")]
), digits = 4)
cat(sprintf(paste0(
  "Expected cost per claim at average vehicle age: %.0f SEK; each extra ",
  "decade multiplies it by %.2f\n"), exp(b_int), exp(b_age)))

## --- Zone effects: posterior means vs glmmTMB --------------------------------
cb  <- coef(fit, type = "mean")$zon
ct  <- stats::coef(fit_tmb)$cond$zon  # coef.glmmTMB is an S3 method, not an export
zon_tab <- data.frame(
  claims          = as.vector(table(dat$zon)),
  intercept_bayes = cb[levels(dat$zon), "(Intercept)"],
  intercept_tmb   = ct[levels(dat$zon), "(Intercept)"],
  slope_bayes     = cb[levels(dat$zon), "age10"],
  slope_tmb       = ct[levels(dat$zon), "age10"],
  row.names       = levels(dat$zon)
)
zon_tab$per_decade_bayes <- exp(zon_tab$slope_bayes)
cat("\nZone coefficients (posterior mean | glmmTMB) and the per-decade multiplier:\n")
print(round(zon_tab, 3))

## --- Convergence plots for the certified run --------------------------------
coef_focus <- list(c("(Intercept)", "(Intercept)"), c("age10", "(Intercept)"))
plot_mean_convergence(fit$sweep_history$main, coef_focus = coef_focus)
plot_var_convergence(fit$sweep_history$main, coef_focus = coef_focus)
