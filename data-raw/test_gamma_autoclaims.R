## Test script: hierarchical Gamma (log link) model in lmebayes on
## insuranceData::AutoClaims (claim severity with state random effects).
##
## Purpose: confirm that the Gamma path runs end to end
## (glmer reference -> Prior_Setup_GLMM -> glmerb point -> glmerb draws) and
## that its results are sensible, before turning it into a demo.
##
## Requires: install.packages("insuranceData")
##
## Usage, from the lmebayes folder (non-interactive, so long-run prompts are
## skipped and progress bars print):
##   Rscript data-raw/test_gamma_autoclaims.R                  # all stages (rwt = 0.5)
##   Rscript data-raw/test_gamma_autoclaims.R screen           # stages 1-3 only (glmer + prior)
##   Rscript data-raw/test_gamma_autoclaims.R full 1000 0.25   # stages 1-5 with n = 1000, rwt = 0.25
##   Rscript data-raw/test_gamma_autoclaims.R smoke            # stages 1-5 with dispersion_ranef = NULL
##
## smoke mode: glmbayesCore 0.7.0 rejects a Gamma dispersion at the posterior-
## mode step (glmerb_posterior_mode() allows group.dispersion only for
## gaussian()), so a fit with phi = sigma^2 from glmer stops in stage 4.
## smoke passes dispersion_ranef = NULL instead; the samplers then use phi = 1.
## Here phi is about 2, so the likelihood is weighted about twice too heavily
## and the posterior is too narrow: smoke checks that the Gamma path runs and
## converges, not that its results are right.
## or from the RStudio console:
##   rstudioapi::terminalExecute("Rscript.exe data-raw/test_gamma_autoclaims.R",
##                               workingDir = "C:/Rpackages/lmebayes")
##
## Output also goes to data-raw/test_gamma_autoclaims.log; plots to
## data-raw/test_gamma_autoclaims.pdf.
##
## Stages
##   1. Data: response summary, groups, model variables.
##   2. glmer reference fit (Gamma, log link): convergence message, Hessian-
##      based vs RX-based standard errors (they disagreed for the probit demo),
##      allFit() agreement across optimizers, dispersion sigma^2.
##   3. Prior_Setup_GLMM(): default prior; checks that each population prior SD
##      is about sqrt((1 - pwt)/pwt) times the glmer standard error, i.e. that
##      the prior is as weak as pop.pwt says.
##   4. glmerb(simulate = FALSE): posterior mode only (fast).
##   5. glmerb() with draws: run length, PSIS diagnostics, posterior means vs
##      glmer, random effects vs glmer.
##
## Model:  PAID ~ age_c + (1 + age_c || STATE),  family = Gamma(link = "log")
##   age_c = (AGE - mean(AGE)) / 10, so age effects are per decade.
##   lmebayes needs each population slope to have a matching random slope.

if (interactive()) {
  stop("Run with Rscript or as an RStudio Background Job, not in the interactive ",
       "console (a long-run prompt would read the script's own lines).",
       call. = FALSE)
}

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1L) args[[1L]] else "full"
n_draws <- if (length(args) >= 2L) as.integer(args[[2L]]) else 1000L
## rwt = 0.5 by default: at the package default 0.01 the plan needs at least
## 536 sweeps per chain (and a Monte Carlo sweep certificate with ~200,000
## draws per state), because the state effects are heavily shrunk (prior share
## ~0.98-0.99: small between-state SDs, very noisy claims with phi ~ 2).
## At 0.5 it needs about 21.  Check the PSIS line (Pareto k < 0.7) for the
## reweighting to rwt = 0.  Pass a third argument to override.
rwt_arg <- if (length(args) >= 3L) as.numeric(args[[3L]]) else 0.5
stopifnot(mode %in% c("full", "screen", "smoke"))

log_file <- file.path("data-raw", "test_gamma_autoclaims.log")
pdf(file.path("data-raw", "test_gamma_autoclaims.pdf"))
con <- file(log_file, open = "wt")
sink(con, split = TRUE)
## Messages and progress bars stay on the terminal; an error is also written
## to the log before the script stops.
options(warn = 1, error = function() {
  cat("\n*** ERROR:", geterrmessage(), "\n")
  ## Function names only: a full traceback would print every argument,
  ## including the whole data set.
  calls <- sys.calls()
  fns <- vapply(calls, function(cl) {
    f <- cl[[1L]]
    if (is.name(f) || is.call(f)) paste(deparse(f, nlines = 1L), collapse = "") else "<fn>"
  }, character(1))
  cat("Call stack:", paste(utils::tail(fns, 12L), collapse = " -> "), "\n")
  ## A custom error handler stops Rscript from halting, so stop explicitly;
  ## otherwise later stages run on missing objects.
  cat("Script stopped at the first error.\n")
  quit(save = "no", status = 1L)
})
finish <- function() {
  sink(); close(con); invisible(grDevices::dev.off())
}

if (!requireNamespace("insuranceData", quietly = TRUE)) {
  stop("Install the 'insuranceData' package first.", call. = FALSE)
}
suppressPackageStartupMessages({
  library(lmebayes)
  library(lme4)
})

stage <- function(title) {
  cat("\n==================================================\n", title,
      "  [", format(Sys.time(), "%H:%M:%S"), "]",
      "\n==================================================\n", sep = "")
}
flag <- function(ok, what) {
  cat(sprintf("  [%s] %s\n", if (isTRUE(ok)) "OK  " else "FLAG", what))
  invisible(ok)
}
flags <- character()
note_flag <- function(ok, what) {
  flag(ok, what)
  if (!isTRUE(ok)) flags <<- c(flags, what)
}

cat("lmebayes", format(packageVersion("lmebayes")),
    "| glmbayesCore", format(packageVersion("glmbayesCore")),
    "| lme4", format(packageVersion("lme4")),
    "| insuranceData", format(packageVersion("insuranceData")),
    "|", R.version.string, "\n")
cat("mode =", mode, "| n =", n_draws, "| rwt =",
    if (is.null(rwt_arg)) "package default" else rwt_arg, "\n")

## ---------------------------------------------------------------------------
stage("1. Data")
data(AutoClaims, package = "insuranceData", envir = environment())
dat <- AutoClaims
dat <- dat[stats::complete.cases(dat[, c("PAID", "AGE", "STATE")]), ]
dat <- dat[dat$PAID > 0, ]
dat$STATE <- droplevels(factor(dat$STATE))
age_mean <- mean(dat$AGE)
dat$age_c <- (dat$AGE - age_mean) / 10

str(dat)
cat("\nPAID summary (US dollars):\n"); print(summary(dat$PAID))
cat(sprintf("  coefficient of variation: %.2f   (Gamma with dispersion phi has CV ~ sqrt(phi))\n",
            stats::sd(dat$PAID) / mean(dat$PAID)))
cat(sprintf("\nAGE: mean %.1f (age_c = (AGE - %.1f) / 10)\n", age_mean, age_mean))
cat("\nClaims per STATE:\n"); print(table(dat$STATE))
cat(sprintf("  %d claims, %d states\n", nrow(dat), nlevels(dat$STATE)))

fam  <- Gamma(link = "log")
form <- PAID ~ age_c + (1 + age_c || STATE)

## ---------------------------------------------------------------------------
stage("2. glmer reference fit")
mer_warn <- character()
m_ref <- withCallingHandlers(
  glmer(form, data = dat, family = fam),
  warning = function(w) {
    mer_warn <<- c(mer_warn, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
print(summary(m_ref))
conv_msgs <- m_ref@optinfo$conv$lme4$messages
note_flag(!length(conv_msgs) && !length(mer_warn),
          paste("glmer converged without warnings",
                if (length(c(conv_msgs, mer_warn)))
                  paste0("(", paste(unique(c(conv_msgs, mer_warn)), collapse = "; "), ")")
                else ""))
note_flag(!isSingular(m_ref), "glmer fit is not singular")

se_hess <- sqrt(diag(as.matrix(vcov(m_ref))))
se_rx   <- sqrt(diag(as.matrix(vcov(m_ref, use.hessian = FALSE))))
cat("\nFixed-effect standard errors, Hessian-based vs RX-based:\n")
print(cbind(estimate = fixef(m_ref), se_hessian = se_hess, se_RX = se_rx,
            ratio = se_hess / se_rx), digits = 4)
note_flag(all(se_hess / se_rx > 0.5 & se_hess / se_rx < 2),
          "Hessian and RX standard errors agree within a factor of 2")

disp_ref <- stats::sigma(m_ref)^2
disp_use <- if (identical(mode, "smoke")) NULL else disp_ref
cat(sprintf("\nGamma dispersion phi = sigma^2 = %.4f (shape 1/phi = %.3f)\n",
            disp_ref, 1 / disp_ref))

cat("\nallFit() across optimizers:\n")
af_res <- tryCatch({
  af <- suppressWarnings(allFit(m_ref, verbose = FALSE))
  ok_fit <- !vapply(af, inherits, logical(1), what = "error")
  if (any(!ok_fit)) {
    cat("  optimizers that errored:\n")
    for (nm in names(af)[!ok_fit]) cat("   ", nm, ":", conditionMessage(af[[nm]]), "\n")
  }
  ## summary.allFit() fails when any optimizer errored, so tabulate the
  ## successful fits directly.
  good <- af[ok_fit]
  if (!length(good)) stop("every optimizer failed")
  tab <- t(vapply(good, function(m) {
    c(fixef(m), sqrt(unlist(lapply(VarCorr(m), function(v) diag(as.matrix(v))))))
  }, numeric(length(fixef(m_ref)) + length(VarCorr(m_ref)))))
  colnames(tab) <- c(names(fixef(m_ref)), paste0("sd.", names(VarCorr(m_ref))))
  print(tab, digits = 5)
  cat("Log-likelihoods:\n")
  print(vapply(good, function(m) as.numeric(logLik(m)), numeric(1)), digits = 10)
  cat("Convergence messages:\n")
  for (nm in names(good)) {
    msg <- good[[nm]]@optinfo$conv$lme4$messages
    cat("  ", nm, ":", if (length(msg)) paste(msg, collapse = "; ") else "OK", "\n")
  }
  spread <- apply(tab, 2, function(x) diff(range(x)))
  cat("Spread across optimizers (max - min):\n"); print(spread, digits = 3)
  spread
}, error = function(e) {
  cat("  allFit() failed:", conditionMessage(e), "\n")
  NULL
})
note_flag(!is.null(af_res) && all(af_res[names(fixef(m_ref))] < 0.1 * se_rx),
          "optimizers agree on fixed effects to within 0.1 standard errors")

## ---------------------------------------------------------------------------
stage("2b. lme4 vs glmmTMB on the same model")
## Same model in glmmTMB: diag() is glmmTMB's form of (1 + age_c || STATE).
## Both fit by Laplace approximation; for Gamma, sigma(fit)^2 is the
## dispersion phi (shape 1/phi) in both packages.
##
## Which package gets the state effects right?  Given a package's own fixed
## effects, state SDs and phi, the correct conditional mode of each state's
## effects maximizes the exact log posterior
##   sum_i log dgamma(y_i | shape 1/phi, mean mu_i) - 1/2 sum_k (b_k / sd_k)^2.
## exact_modes() computes that by direct optimization per state.  A package
## whose reported random effects match it at its own estimates handles the
## dispersion correctly; lme4 is also compared with the same calculation at
## phi = 1 (the suspicion is that glmer leaves phi out of its conditional
## modes, which with phi ~ 2 would under-shrink).
comparison <- NULL
if (!requireNamespace("glmmTMB", quietly = TRUE)) {
  cat("  glmmTMB not installed; skipping this stage.\n")
} else {
  form_tmb <- PAID ~ age_c + diag(1 + age_c | STATE)
  t_tmb <- system.time(
    m_tmb <- glmmTMB::glmmTMB(form_tmb, data = dat, family = fam)
  )[["elapsed"]]
  tmb_ok <- isTRUE(m_tmb$sdr$pdHess) && identical(m_tmb$fit$convergence, 0L)
  note_flag(tmb_ok, sprintf(
    "glmmTMB converged with a positive-definite Hessian (%.1f s)", t_tmb))

  ## lme4 pieces
  beta_l  <- fixef(m_ref)
  sd_l    <- sqrt(unlist(lapply(VarCorr(m_ref), function(v) diag(as.matrix(v)))))
  names(sd_l) <- c("(Intercept)", "age_c")
  phi_l   <- stats::sigma(m_ref)^2
  re_l    <- as.matrix(ranef(m_ref)$STATE[, c("(Intercept)", "age_c")])
  ## glmmTMB pieces
  beta_t  <- glmmTMB::fixef(m_tmb)$cond
  sd_t    <- sqrt(diag(as.matrix(glmmTMB::VarCorr(m_tmb)$cond$STATE)))
  names(sd_t) <- c("(Intercept)", "age_c")
  phi_t   <- stats::sigma(m_tmb)^2
  re_t    <- as.matrix(glmmTMB::ranef(m_tmb)$cond$STATE[, c("(Intercept)", "age_c")])
  se_t    <- sqrt(diag(as.matrix(stats::vcov(m_tmb)$cond)))

  cat("\nEstimates:\n")
  est <- rbind(
    lme4    = c(beta_l, sd = sd_l, phi = phi_l, shape = 1 / phi_l,
                logLik = as.numeric(logLik(m_ref))),
    glmmTMB = c(beta_t, sd = sd_t, phi = phi_t, shape = 1 / phi_t,
                logLik = as.numeric(logLik(m_tmb)))
  )
  print(est, digits = 6)
  cat("\nFixed-effect standard errors:\n")
  print(rbind(lme4_hessian = se_hess, lme4_RX = se_rx, glmmTMB = se_t), digits = 4)

  exact_modes <- function(beta, sdv, phi) {
    out <- t(vapply(levels(dat$STATE), function(s) {
      r <- dat$STATE == s
      y <- dat$PAID[r]
      x <- dat$age_c[r]
      eta0 <- beta[[1L]] + beta[[2L]] * x
      nlp <- function(b) {
        mu <- exp(eta0 + b[1L] + b[2L] * x)
        -sum(stats::dgamma(y, shape = 1 / phi, scale = mu * phi, log = TRUE)) +
          0.5 * sum((b / sdv)^2)
      }
      stats::optim(c(0, 0), nlp, method = "BFGS",
                   control = list(reltol = 1e-12, maxit = 500))$par
    }, numeric(2)))
    colnames(out) <- c("(Intercept)", "age_c")
    out
  }
  ex_l   <- exact_modes(beta_l, sd_l, phi_l)
  ex_l1  <- exact_modes(beta_l, sd_l, 1)
  ex_t   <- exact_modes(beta_t, sd_t, phi_t)

  maxdiff <- function(a, b) max(abs(a - b))
  cat("\nMax |reported random effect - exact conditional mode| over states:\n")
  md <- c(
    `lme4 vs exact at lme4's phi`    = maxdiff(re_l, ex_l),
    `lme4 vs exact at phi = 1`       = maxdiff(re_l, ex_l1),
    `glmmTMB vs exact at its phi`    = maxdiff(re_t, ex_t)
  )
  print(md, digits = 3)
  note_flag(md[[3L]] < 0.005,
            "glmmTMB's random effects match the exact conditional modes")
  note_flag(md[[1L]] < 0.005,
            "lme4's random effects match the exact conditional modes at its phi")

  cat("\nState intercept effects (deviations from the population intercept):\n")
  comparison <- data.frame(
    n_claims       = as.integer(table(dat$STATE)[levels(dat$STATE)]),
    lme4           = re_l[, "(Intercept)"],
    exact_lme4_phi = ex_l[, "(Intercept)"],
    exact_phi_1    = ex_l1[, "(Intercept)"],
    glmmTMB        = re_t[, "(Intercept)"],
    exact_tmb      = ex_t[, "(Intercept)"],
    row.names      = levels(dat$STATE)
  )
  print(round(comparison, 4))
  cat("\nSpread of state intercept effects (SD across states):\n")
  print(round(vapply(comparison[-1L], stats::sd, numeric(1)), 4))

  ## Dispersion for glmerb: glmmTMB's maximum-likelihood phi.  lme4 reports a
  ## moment-type phi (about 2 here) but leaves it out of its own conditional
  ## modes (they match the exact modes at phi = 1, see above), and glmmTMB's
  ## log-likelihood is higher.  smoke mode keeps NULL.
  if (!identical(mode, "smoke")) disp_use <- phi_t
  cat(sprintf("\nglmerb will use dispersion_ranef = %.4f (glmmTMB ML; lme4's is %.4f)\n",
              phi_t, phi_l))
}

## ---------------------------------------------------------------------------
stage("3. Prior_Setup_GLMM (package defaults)")
ps <- Prior_Setup_GLMM(form, data = dat, family = fam)
print(ps)

prior_sd <- vapply(names(ps$pop.prior_list), function(k) {
  sqrt(diag(as.matrix(ps$pop.prior_list[[k]]$Sigma)))[1L]
}, numeric(1))
fe_for_k <- c("(Intercept)" = "(Intercept)", age_c = "age_c")[names(prior_sd)]
pwt_k <- if (!is.null(ps$pop.pwt)) unname(unlist(ps$pop.pwt))[seq_along(prior_sd)] else rep(0.01, length(prior_sd))
expected_sd <- sqrt((1 - pwt_k) / pwt_k) * se_rx[fe_for_k]
cat("\nPopulation prior SD vs sqrt((1 - pwt)/pwt) x glmer RX standard error:\n")
print(cbind(prior_sd = prior_sd, expected_sd = unname(expected_sd),
            ratio = prior_sd / unname(expected_sd)), digits = 4)
note_flag(all(prior_sd / expected_sd > 0.5),
          "population priors are as weak as pop.pwt implies (no tiny prior SDs)")

if (identical(mode, "screen")) {
  stage("Summary (screen mode)")
  if (length(flags)) { cat("FLAGS:\n"); cat(paste0("  - ", flags, "\n"), sep = "") } else cat("No flags.\n")
  finish()
  quit(save = "no", status = 0)
}

## ---------------------------------------------------------------------------
stage("4. glmerb posterior mode only (simulate = FALSE)")
cat("dispersion_ranef =", if (is.null(disp_use)) "NULL (smoke: samplers use phi = 1)" else format(disp_use), "\n")
t0 <- proc.time()[["elapsed"]]
pt <- withCallingHandlers(
  glmerb(form, data = dat, family = fam,
         pfamily_list     = pfamily_list(ps),
         dispersion_ranef = disp_use,
         simulate         = FALSE),
  message = function(m) {
    cat(conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
cat(sprintf("  done in %.1f s\n", proc.time()[["elapsed"]] - t0))
print(pt)
mode_vec <- fixef(pt, type = "hyper")
cat("\nPopulation posterior mode vs glmer fixef:\n")
print(mode_vec, digits = 4); print(fixef(m_ref), digits = 4)
if (!is.null(comparison) && !is.null(pt$groupef.mode)) try({
  gm <- as.matrix(pt$groupef.mode)
  cat("\nState intercepts: glmerb posterior mode vs lme4 and glmmTMB (absolute, incl. population intercept):\n")
  abs_tab <- data.frame(
    glmerb_mode = gm[rownames(comparison), 1L],
    lme4        = fixef(m_ref)[[1L]] + comparison$lme4,
    glmmTMB     = glmmTMB::fixef(m_tmb)$cond[[1L]] + comparison$glmmTMB,
    row.names   = rownames(comparison)
  )
  print(round(abs_tab, 4))
}, silent = FALSE)

## ---------------------------------------------------------------------------
stage("5. glmerb with draws")
## Called directly, not through do.call(): do.call() would put the whole data
## set into fit$call, and anything that prints the call would print it.
t0 <- proc.time()[["elapsed"]]
## Messages ([plan] lines etc.) are printed to stdout as well, so they reach
## the log; they still show on the terminal.
fit <- withCallingHandlers(
  glmerb(form, data = dat, family = fam,
         pfamily_list     = pfamily_list(ps),
         dispersion_ranef = disp_use,
         n                = n_draws,
         rwt              = rwt_arg,
         progbar          = TRUE),
  message = function(m) {
    cat(conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
cat(sprintf("rwt requested %s, used %s\n", format(rwt_arg),
            format(if (!is.null(fit$rwt)) fit$rwt else NA)))
secs <- proc.time()[["elapsed"]] - t0
cat(sprintf("\n  sampling done in %.1f min\n", secs / 60))

note_flag(identical(fit$family$family, "Gamma") && identical(fit$family$link, "log"),
          "fit used family Gamma with log link")
cat("m_convergence used:", fit$convergence$m_convergence, "\n")
rw <- fit$ridge_weights
if (!is.null(rw)) {
  cat(sprintf("PSIS reweighting to rwt = 0: ESS = %.0f of %d, Pareto k = %.2f, tv = %.3f\n",
              rw$ess, rw$n, rw$k_hat, rw$tv))
  note_flag(is.finite(rw$k_hat) && rw$k_hat < 0.7, "Pareto k < 0.7")
}

pm  <- fixef(fit, type = "hyper.mean")
cat("\nPopulation posterior means vs glmer (z = difference / glmer RX SE):\n")
## hyper.mean names are "<component>.<covariate>"; the population fixed effect
## for component k is its "(Intercept)" covariate.
pm_fe <- c(`(Intercept)` = unname(pm[grep("^\\(Intercept\\)\\.\\(Intercept\\)$", names(pm))]),
           age_c         = unname(pm[grep("^age_c\\.\\(Intercept\\)$", names(pm))]))
cmp <- cbind(posterior_mean = pm_fe, glmer = fixef(m_ref)[names(pm_fe)],
             se_RX = se_rx[names(pm_fe)])
cmp <- cbind(cmp, z = (cmp[, "posterior_mean"] - cmp[, "glmer"]) / cmp[, "se_RX"])
print(cmp, digits = 4)
note_flag(all(abs(cmp[, "z"]) < 2, na.rm = TRUE) && all(is.finite(cmp[, "z"])),
          paste("posterior means within 2 glmer standard errors of glmer",
                if (identical(mode, "smoke")) "(smoke: phi = 1, indicative only)" else ""))

print(fit)
summary(fit)

coef_focus <- list(c("(Intercept)", "(Intercept)"), c("age_c", "(Intercept)"))
try(plot_mean_convergence(fit$sweep_history$main, coef_focus = coef_focus))
try(plot_var_convergence(fit$sweep_history$main, coef_focus = coef_focus))

cat("\n=== Random effects: glmer reference vs glmerb chain mean ===\n\n")
try(lmebayes:::print_mer_bayes_re_compare(fit))

## ---------------------------------------------------------------------------
stage("Summary")
cat(sprintf("Sampling time %.1f min; m_convergence %s; draws %s\n", secs / 60,
            format(fit$convergence$m_convergence),
            if (!is.null(rw)) rw$n else "?"))
if (length(flags)) {
  cat("FLAGS (look at these before making a demo):\n")
  cat(paste0("  - ", flags, "\n"), sep = "")
} else {
  cat("No flags: the Gamma path ran and the results agree with glmer.\n")
}
finish()
