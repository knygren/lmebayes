## Demo: glmerb() binomial probit workflow on bayesrules::book_banning
##
## Same data and model as demo/Ex_16_glmerb_book_banning.R (Bayes Rules!
## Ch. 18 book-removal outcomes with state random effects), fitted with the
## probit link instead of logit:
##
##   removed_i ~ violent_i + (1 + violent_i || state),
##   family = binomial(link = "probit")
##
## The demo checks that the binomial probit path runs end to end
## (Prior_Setup_GLMM -> glmerb -> summary) and compares the Bayesian fit with
## its classical reference fit (glmmTMB) on the same link.  Probit coefficients are on the
## standard-normal scale, roughly the logit coefficients of Ex_16 divided by
## 1.6-1.8.
##
##   demo("Ex_27_glmerb_book_banning_probit", package = "lmebayes")

if (!requireNamespace("bayesrules", quietly = TRUE)) {
  stop("This demo requires the 'bayesrules' package.", call. = FALSE)
}

data(book_banning, package = "bayesrules", envir = environment())

dat <- book_banning[, c(
  "state", "removed", "violent", "antifamily", "language"
)]
dat <- dat[stats::complete.cases(dat), ]
dat$removed_i <- as.integer(dat$removed == 1L | dat$removed == "1")
dat$violent_i <- as.integer(
  dat$violent == TRUE | dat$violent == 1L | dat$violent == "TRUE"
)

fam <- binomial(link = "probit")
## The priors are calibrated from a glmmTMB reference fit, which converges
## cleanly for this probit model.  With lme4's default optimizer the probit
## glmer fit stops just short of lme4's gradient tolerance (max|grad| about
## 0.035 against 0.002), and its Hessian-based standard errors are then far
## too small; glmer is kept only for comparison (fit$glmer), and any glmer
## convergence problem is reported as a message.
form_glmerb <- removed_i ~ violent_i + (1 + violent_i || state)

ps <- Prior_Setup_GLMM(form_glmerb, data = dat, family = fam, pop.pwt = 0.01)

print(ps)

fit <- glmerb(
  form_glmerb,
  data         = dat,
  family       = fam,
  pfamily_list = pfamily_list(ps),
  n            = 1000L,
  ## rwt = 0.5 as in Ex_16: at the default 0.01 the weakly identified state
  ## effects need several hundred sweeps per chain.  Check the [ridge] line
  ## (ESS, Pareto k) for the PSIS reweighting to rwt = 0.
  rwt          = 0.5,
  mode_gap_max = 1.0,
  progbar      = TRUE
)

stopifnot(identical(fit$family$link, "probit"))

cat("m_convergence used:", fit$convergence$m_convergence, "\n")
if (is.null(fit$pilot_chisq)) {
  ## Certified ridge plan: the pilot is a timing run, no chi-squared test.
  cat(sprintf("Pilot stage: timing run only (%d chains); main stage starts at the certified Newton point\n",
              fit$convergence$n_pilot))
} else {
  cat(sprintf(
    "Pilot vs mode (chi-squared): p = %.4g (n_pilot = %d)\n",
    fit$pilot_chisq$p_value,
    fit$pilot_chisq$n_pilot
  ))
}

if (!is.null(fit$ridge_weights)) {
  rw <- fit$ridge_weights
  cat(sprintf("PSIS reweighting to rwt = 0: ESS = %.0f of %d, Pareto k = %.2f\n",
              rw$ess, rw$n, rw$k_hat))
}

cat("\n--- glmmTMB reference on the same probit link ---\n")
fit_ref <- fit$glmmTMB  # glmerb's reference fit (fit$glmer is kept for comparison)
print(glmbayesCore:::.lmebayes_reference_fixef(fit_ref))

lmebayes:::print_coef_means(fit)
print(fit)
summary(fit)

coef_focus <- list(
  c("(Intercept)", "(Intercept)"),
  c("violent_i", "(Intercept)")
)
plot_mean_convergence(fit$sweep_history$main, coef_focus = coef_focus)
plot_var_convergence(fit$sweep_history$main, coef_focus = coef_focus)

cat("\n=== Random effects: glmmTMB reference vs glmerb chain mean ===\n\n")
lmebayes:::print_mer_bayes_re_compare(fit)
