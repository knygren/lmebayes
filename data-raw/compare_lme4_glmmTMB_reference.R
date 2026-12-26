## Compare lme4 and glmmTMB as the reference fit for the lmebayes demo models.
##
## For each model it fits:
##   lme4  default     glmer() with its default optimizer (bobyqa, then Nelder-Mead)
##   lme4  bobyqa      glmer(control = glmerControl(optimizer = "bobyqa", maxfun 2e5))
##   lme4  restart     default glmer refitted from its own estimates (default optimizer)
##   lme4  restart+bq  default glmer refitted from its own estimates with bobyqa
##   glmmTMB           glmmTMB() with its default optimizer (nlminb)
##   glmmTMB BFGS      glmmTMB(control = glmmTMBControl(optimizer = optim, BFGS))
## and reports, per fit: convergence messages, the largest absolute gradient
## (lme4: its scaled check value; glmmTMB: gradient at the optimum), whether
## the Hessian is positive definite, log-likelihood, fixed effects, their
## standard errors, random-effect SDs, dispersion (Gamma) and run time.
##
## The binomial and Poisson log-likelihoods are comparable across packages
## (same likelihood, Laplace approximation in both).  For Gamma, lme4's
## log-likelihood uses its moment-type dispersion, so it is not comparable.
##
## Usage (interactive console is fine; about a minute):
##   setwd("C:/Rpackages/lmebayes"); source("data-raw/compare_lme4_glmmTMB_reference.R")
## Output also goes to data-raw/compare_lme4_glmmTMB_reference.log.

suppressPackageStartupMessages({
  library(lme4)
  library(glmmTMB)
})
sink(file.path("data-raw", "compare_lme4_glmmTMB_reference.log"), split = TRUE)

hdr <- function(x) cat("\n", strrep("=", 78), "\n", x, "\n", strrep("=", 78), "\n", sep = "")
bobyqa_ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

## Rewrite (a || g) as glmmTMB's diag(a | g).
tmb_formula <- function(f) {
  rw <- function(e) {
    if (!is.call(e)) return(e)
    if (identical(e[[1L]], as.name("(")) && is.call(e[[2L]]) &&
        identical(e[[2L]][[1L]], as.name("||"))) {
      return(call("diag", call("|", e[[2L]][[2L]], e[[2L]][[3L]])))
    }
    for (i in seq_along(e)[-1L]) if (!is.null(e[[i]])) e[[i]] <- rw(e[[i]])
    e
  }
  f[[3L]] <- rw(f[[3L]]); f
}

summ_lme4 <- function(label, fit_expr) {
  w <- character()
  t <- system.time(
    m <- tryCatch(withCallingHandlers(fit_expr(), warning = function(x) {
      w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
    }), error = function(e) e)
  )[["elapsed"]]
  if (inherits(m, "error")) {
    return(list(row = data.frame(fit = label, ok = FALSE, max_grad = NA, pd_hess = NA,
                                 logLik = NA, secs = round(t, 2),
                                 messages = conditionMessage(m)), fit = NULL))
  }
  msgs <- c(m@optinfo$conv$lme4$messages, w[grepl("converge", w, ignore.case = TRUE)])
  ## lme4's own scaled gradient check value, when it complained
  g <- regmatches(paste(msgs, collapse = " "),
                  regexpr("max\\|grad\\| = [0-9.e-]+", paste(msgs, collapse = " ")))
  grad <- if (length(g)) as.numeric(sub(".*= ", "", g)) else NA_real_
  h <- m@optinfo$derivs$Hessian
  pd <- if (!is.null(h)) all(eigen(h, symmetric = TRUE, only.values = TRUE)$values > 0) else NA
  list(row = data.frame(fit = label, ok = !length(msgs), max_grad = signif(grad, 3),
                        pd_hess = pd, logLik = round(as.numeric(logLik(m)), 4),
                        secs = round(t, 2),
                        messages = if (length(msgs)) paste(unique(msgs), collapse = "; ") else ""),
       fit = m)
}

summ_tmb <- function(label, fit_expr) {
  t <- system.time(m <- tryCatch(suppressWarnings(fit_expr()), error = function(e) e))[["elapsed"]]
  if (inherits(m, "error")) {
    return(list(row = data.frame(fit = label, ok = FALSE, max_grad = NA, pd_hess = NA,
                                 logLik = NA, secs = round(t, 2),
                                 messages = conditionMessage(m)), fit = NULL))
  }
  conv <- m$fit$convergence
  pd   <- isTRUE(m$sdr$pdHess)
  grad <- tryCatch(max(abs(m$sdr$gradient.fixed)), error = function(e) NA_real_)
  msgs <- c(if (!identical(as.numeric(conv), 0)) paste("convergence code", conv),
            if (!pd) "non-positive-definite Hessian")
  list(row = data.frame(fit = label, ok = !length(msgs), max_grad = signif(grad, 3),
                        pd_hess = pd, logLik = round(as.numeric(logLik(m)), 4),
                        secs = round(t, 2), messages = paste(msgs, collapse = "; ")),
       fit = m)
}

est_lme4 <- function(m) {
  if (is.null(m)) return(NULL)
  fe <- fixef(m)
  se <- sqrt(diag(as.matrix(vcov(m))))
  sds <- unlist(lapply(VarCorr(m), function(v) attr(v, "stddev")))
  c(setNames(fe, paste0("b:", names(fe))), setNames(se, paste0("se:", names(fe))),
    setNames(sds, paste0("sd:", seq_along(sds))),
    phi = if (family(m)$family == "Gamma") sigma(m)^2 else NA)
}
est_tmb <- function(m) {
  if (is.null(m)) return(NULL)
  fe <- fixef(m)$cond
  se <- sqrt(diag(as.matrix(vcov(m)$cond)))
  sds <- unlist(lapply(VarCorr(m)$cond, function(v) attr(v, "stddev")))
  c(setNames(fe, paste0("b:", names(fe))), setNames(se, paste0("se:", names(fe))),
    setNames(sds, paste0("sd:", seq_along(sds))),
    phi = if (family(m)$family == "Gamma") sigma(m)^2 else NA)
}

compare_model <- function(name, form, dat, fam) {
  hdr(sprintf("%s   [%s, %s link; %d obs]", name, fam$family, fam$link, nrow(dat)))
  r1 <- summ_lme4("lme4 default", function() glmer(form, data = dat, family = fam))
  r2 <- summ_lme4("lme4 bobyqa", function() glmer(form, data = dat, family = fam,
                                                  control = bobyqa_ctrl))
  st <- if (!is.null(r1$fit)) list(theta = getME(r1$fit, "theta"), fixef = fixef(r1$fit)) else NULL
  r3 <- summ_lme4("lme4 restart", function() glmer(form, data = dat, family = fam, start = st))
  r4 <- summ_lme4("lme4 restart+bq", function() glmer(form, data = dat, family = fam,
                                                      start = st, control = bobyqa_ctrl))
  ft <- tmb_formula(form)
  r5 <- summ_tmb("glmmTMB", function() glmmTMB(ft, data = dat, family = fam))
  r6 <- summ_tmb("glmmTMB BFGS", function() glmmTMB(
    ft, data = dat, family = fam,
    control = glmmTMBControl(optimizer = optim, optArgs = list(method = "BFGS"))))

  res <- list(r1, r2, r3, r4, r5, r6)
  tab <- do.call(rbind, lapply(res, `[[`, "row"))
  print(tab[, c("fit", "ok", "max_grad", "pd_hess", "logLik", "secs")], row.names = FALSE)
  msgs <- tab[nzchar(tab$messages), c("fit", "messages")]
  if (nrow(msgs)) {
    cat("\nMessages:\n")
    for (i in seq_len(nrow(msgs))) cat("  ", msgs$fit[i], ": ", msgs$messages[i], "\n", sep = "")
  }

  est <- list(
    `lme4 default`    = est_lme4(r1$fit), `lme4 bobyqa` = est_lme4(r2$fit),
    `lme4 restart`    = est_lme4(r3$fit), `lme4 restart+bq` = est_lme4(r4$fit),
    glmmTMB           = est_tmb(r5$fit),  `glmmTMB BFGS` = est_tmb(r6$fit)
  )
  est <- est[!vapply(est, is.null, logical(1))]
  if (length(est)) {
    cat("\nEstimates (b: fixed effect, se: its standard error, sd: random-effect SD, phi: Gamma dispersion):\n")
    print(round(do.call(rbind, est), 5))
  }
  invisible(tab)
}

cat("lme4", format(packageVersion("lme4")), "| glmmTMB", format(packageVersion("glmmTMB")),
    "|", R.version.string, "\n")

## ---- book_banning (Ex_16 / Ex_27 / Ex_28) ----------------------------------
if (requireNamespace("bayesrules", quietly = TRUE)) {
  data(book_banning, package = "bayesrules", envir = environment())
  bb <- book_banning[, c("state", "removed", "violent", "antifamily", "language")]
  bb <- bb[stats::complete.cases(bb), ]
  bb$removed_i <- as.integer(bb$removed == 1L | bb$removed == "1")
  bb$violent_i <- as.integer(bb$violent == TRUE | bb$violent == 1L | bb$violent == "TRUE")
  f_bb <- removed_i ~ violent_i + (1 + violent_i || state)
  for (lk in c("probit", "logit", "cloglog")) {
    try(compare_model(paste("book_banning", lk), f_bb, bb, binomial(link = lk)))
  }

  ## ---- airbnb_small (Ex_14) ------------------------------------------------
  data(airbnb_small, package = "bayesrules", envir = environment())
  ab <- airbnb_small
  ab$rating_c <- ab$rating - mean(ab$rating, na.rm = TRUE)
  ab$walk_c   <- ab$walk_score - mean(ab$walk_score, na.rm = TRUE)
  ab <- ab[stats::complete.cases(ab[, c("reviews", "rating_c", "walk_c", "neighborhood")]), ]
  ab$neighborhood <- droplevels(factor(ab$neighborhood))
  try(compare_model("airbnb_small Poisson",
                    reviews ~ walk_c + rating_c + (1 + rating_c || neighborhood),
                    ab, poisson()))
}

## ---- dataOhlsson (Ex_29) ------------------------------------------------------
if (requireNamespace("insuranceData", quietly = TRUE)) {
  data(dataOhlsson, package = "insuranceData", envir = environment())
  oh <- dataOhlsson[dataOhlsson$antskad > 0, ]
  oh$sev   <- oh$skadkost / oh$antskad
  oh$zon   <- factor(oh$zon)
  oh$age10 <- (oh$fordald - mean(oh$fordald)) / 10
  try(compare_model("dataOhlsson Gamma", sev ~ age10 + (1 + age10 || zon), oh,
                    Gamma(link = "log")))
}

sink()
cat("\nWritten to data-raw/compare_lme4_glmmTMB_reference.log\n")
