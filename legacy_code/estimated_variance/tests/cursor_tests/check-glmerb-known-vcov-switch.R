## Stage 6: known-variance glmerb() calls glmbayesCore::rglmerb().
## Estimated-variance glmerb() stays on lmebayesCore.
## Run from the lmebayes package root:
##   Rscript tests/cursor_tests/check-glmerb-known-vcov-switch.R
##
## Draw equality against a seed is not required.

pkgload::load_all(".", quiet = TRUE)

stopifnot(grepl(
  "glmbayesCore::rglmerb",
  paste(deparse(body(rglmerb)), collapse = "\n"),
  fixed = TRUE
))
stopifnot(grepl(
  "lmebayesCore::rglmerb",
  paste(deparse(body(rglmerb)), collapse = "\n"),
  fixed = TRUE
))
stopifnot(grepl(
  "glmbayesCore:::.lmebayes_resolve_group_dispersion",
  paste(deparse(body(glmerb)), collapse = "\n"),
  fixed = TRUE
))
stopifnot(grepl(
  "glmbayesCore:::.lmebayes_resolve_group_dispersion",
  paste(deparse(body(lmerb)), collapse = "\n"),
  fixed = TRUE
))
stopifnot(!grepl(
  "lmebayesCore:::",
  paste(deparse(body(glmerb)), collapse = "\n"),
  fixed = TRUE
))
stopifnot(!grepl(
  "lmebayesCore:::",
  paste(deparse(body(lmerb)), collapse = "\n"),
  fixed = TRUE
))

data(sleepstudy, package = "lme4", envir = environment())
dat <- sleepstudy
dat$Subject <- factor(dat$Subject)
form <- Reaction ~ Days + (Days || Subject)
ps <- Prior_Setup_GLMM(form, data = dat, pop.pwt = 0.01)
pf <- pfamily_list(ps)

fit_fixed <- glmerb(
  form,
  data = dat,
  family = gaussian(),
  pfamily_list = pf,
  dispersion_ranef = ps$group.dispersion,
  n = 4L,
  progbar = FALSE
)
fit_lmer <- lmerb(
  form,
  data = dat,
  pfamily_list = pf,
  dispersion_ranef = ps$group.dispersion,
  n = 4L,
  progbar = FALSE
)
stopifnot(inherits(fit_fixed, "glmerb"))
stopifnot(identical(fit_fixed$draw_engine, fit_lmer$draw_engine))
stopifnot(identical(fit_fixed$sim_method_used, fit_lmer$sim_method_used))
stopifnot(all(is.finite(unlist(fit_fixed$popef))))
sum_fixed <- summary(fit_fixed)
sum_lmer <- summary(fit_lmer)
stopifnot(inherits(sum_fixed, "summary.lmerb"))
stopifnot(inherits(sum_lmer, "summary.lmerb"))

rejected <- tryCatch(
  glmbayesCore::rglmerb(
    n = 2L,
    design = fit_fixed$model_setup,
    pfamily_list = pfamily_list(ps, ptypes = "dIndependent_Normal_Gamma"),
    family = gaussian(),
    dispprior_list = ps$group.dispersion,
    progbar = FALSE,
    verbose = FALSE
  ),
  error = function(e) e
)
stopifnot(inherits(rejected, "error"))

disp_pool <- dGamma(shape = 2, rate = 1, beta = 0)
fit_pool <- glmerb(
  form,
  data = dat,
  family = gaussian(),
  pfamily_list = pf,
  dispersion_ranef = disp_pool,
  n = 4L,
  progbar = FALSE
)
stopifnot(identical(fit_pool$draw_engine, "lmm_pooled_sigma2_iid"))
stopifnot(identical(fit_pool$m_convergence, 1L) || identical(fit_pool$m_convergence, 1))

dat_p <- data.frame(Subject = dat$Subject)
set.seed(1)
dat_p$y <- stats::rpois(nrow(dat_p), lambda = 4)
form_p <- y ~ (1 | Subject)
pf_p <- list(`(Intercept)` = dNormal(mu = 0, Sigma = matrix(1, 1, 1), dispersion = 1))
fit_p <- glmerb(
  form_p,
  data = dat_p,
  family = poisson(),
  pfamily_list = pf_p,
  n = 4L,
  progbar = FALSE
)
stopifnot(inherits(fit_p, "glmerb"))
stopifnot(identical(fit_p$draw_engine, "rGLMM_sweep_cpp"))
stopifnot(all(is.finite(unlist(fit_p$popef))))

pf_est <- pfamily_list(ps, ptypes = "dIndependent_Normal_Gamma")
fit_est <- glmerb(
  form,
  data = dat,
  family = gaussian(),
  pfamily_list = pf_est,
  dispersion_ranef = ps$group.dispersion,
  n = 4L,
  gap_tol = NULL,
  progbar = FALSE
)
stopifnot(inherits(fit_est, "glmerb"))
stopifnot(isTRUE(fit_est$prior$any_non_normal))
stopifnot(all(is.finite(unlist(fit_est$popef))))
stopifnot(inherits(summary(fit_est), "summary.lmerb"))

cat("known-variance glmerb switch checks passed\n")
