#' Fit the full airbnb Poisson glmerb at a given rwt and check ridge + DIC.
#'
#' Data: bayesrules::airbnb (1561 listings, 43 neighborhoods).
#' Model: reviews ~ walk_c + transit_c + rating_c + log_price_c +
#'   walk_c:rating_c + transit_c:log_price_c +
#'   (1 + rating_c + log_price_c || neighborhood).
#' Captures the "[ridge]" message and any ridge warning, prints TV / ESS /
#' Pareto k with a reading of k, the elapsed time, and the DIC; checks the
#' stored (importance-weighted) DIC against a weighted dpois() recomputation
#' from fit$groupef and fit$ridge_weights,
#' extractAIC() (the glmerb method), and the summary DIC block. Requires .manual_test_load() to have run.
#'
#' @param rwt Ridge weight passed to glmerb().
#' @param rwt_lambda_max Cap on lambda*_ridge passed to glmerb(). NULL uses
#'   the lmebayesCore.rwt_lambda_max option.
#' @param n_draws Main draws.
#' @param k_max Stop if Pareto k is at or above this; NULL only reports k.
#' @return The glmerb fit, invisibly.
#' @keywords internal
.run_glmerb_airbnb <- function(rwt, n_draws, k_max = NULL,
                             rwt_lambda_max = NULL) {
  data("airbnb", package = "bayesrules", envir = environment())
  dat <- airbnb
  dat$rating_c    <- dat$rating - mean(dat$rating, na.rm = TRUE)
  dat$log_price_c <- scale(log(dat$price + 1))[, 1]
  dat$walk_c      <- dat$walk_score - mean(dat$walk_score, na.rm = TRUE)
  dat$transit_c   <- dat$transit_score - mean(dat$transit_score, na.rm = TRUE)
  dat <- dat[stats::complete.cases(dat[, c(
    "reviews", "rating_c", "log_price_c", "walk_c", "transit_c", "neighborhood"
  )]), ]
  dat$neighborhood <- droplevels(factor(dat$neighborhood))

  form <- reviews ~
    walk_c + transit_c +
    rating_c + log_price_c +
    walk_c:rating_c + transit_c:log_price_c +
    (1 + rating_c + log_price_c || neighborhood)
  design <- model_setup(form, data = dat, family = poisson())
  stopifnot(isTRUE(design$popef.rank_ok), length(design$groupef.names) == 3L)
  ps <- Prior_Setup_GLMM(form, data = dat, family = poisson(), pop.pwt = 0.01)

  cat("\n=== glmerb Poisson airbnb (full); n = ", n_draws, ", rwt = ", rwt,
      " ===\n\n", sep = "")
  ridge_msg <- NA_character_
  ridge_warn <- character()
  t0 <- proc.time()[["elapsed"]]
  fit <- withCallingHandlers(
    glmerb(form, data = dat, family = poisson(),
           pfamily_list = pfamily_list(ps), n = n_draws, rwt = rwt,
           rwt_lambda_max = rwt_lambda_max,
           progbar = TRUE),
    message = function(m) {
      if (grepl("^\\[ridge\\]", conditionMessage(m))) {
        ridge_msg <<- trimws(conditionMessage(m))
      }
    },
    warning = function(w) {
      if (grepl("ridge|Pareto", conditionMessage(w))) {
        ridge_warn <<- c(ridge_warn, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    }
  )
  elapsed <- proc.time()[["elapsed"]] - t0
  stopifnot(inherits(fit, "glmerb"))

  ## --- ridge distance -------------------------------------------------------

  stopifnot(!is.na(ridge_msg))
  num_after <- function(lbl) {
    x <- regmatches(ridge_msg, regexpr(paste0(lbl, " [0-9.eE+-]+"), ridge_msg))
    if (length(x)) as.numeric(sub(paste0(lbl, " "), "", x)) else NA_real_
  }
  tv <- num_after("TV ~")
  k  <- num_after("Pareto k")
  k_read <- if (is.na(k)) {
    "not computed (loo not installed)"
  } else if (k < 0.5) {
    "reliable"
  } else if (k < 0.7) {
    "usable but noisy"
  } else {
    "unreliable: importance weights have too heavy a tail"
  }
  cat("\nridge:   ", ridge_msg, "\n", sep = "")
  for (w in ridge_warn) cat("warning: ", w, "\n", sep = "")
  cat(sprintf("summary: rwt %.2f  TV %.3g  Pareto k %s (%s)  elapsed %.1f s\n",
              rwt, tv, format(k, digits = 2), k_read, elapsed))
  if (!is.null(k_max) && !is.na(k)) {
    stopifnot(k < k_max)
  }

  ## --- DIC vs dpois() recomputation -----------------------------------------

  ms <- fit$model_setup
  re <- ms$groupef.names
  D  <- as.matrix(ms$D)[, re, drop = FALSE]
  g  <- as.character(ms$group)
  d  <- fit$groupef
  n_d <- max(d$draw)
  rw <- fit$ridge_weights
  w  <- if (!is.null(rw$psis_log_weights)) {
    exp(rw$psis_log_weights)
  } else if (!is.null(rw$weights)) {
    rw$weights
  } else {
    rep(1, n_d)
  }
  w <- w / sum(w)
  Dbar <- Dbar_u <- 0
  Dt   <- Dt_u   <- 0
  for (l in unique(g)) {
    r  <- which(g == l)
    Dr <- D[r, , drop = FALSE]
    dl <- d[as.character(d[[ms$group_name]]) == l, ]
    dl <- dl[order(dl$draw), ]
    B  <- as.matrix(dl[, re])
    wl <- w[dl$draw]
    ll <- apply(B, 1, function(b) sum(dpois(ms$y[r], exp(Dr %*% b), log = TRUE)))
    dev_at <- function(b) -2 * sum(dpois(ms$y[r], exp(Dr %*% b), log = TRUE))
    Dbar   <- Dbar - 2 * sum(wl * ll)
    Dt     <- Dt + dev_at(colSums(wl * B))
    Dbar_u <- Dbar_u - 2 * mean(ll)
    Dt_u   <- Dt_u + dev_at(colMeans(B))
  }
  hand   <- c(Dbar = Dbar, Dthetabar = Dt, pD = Dbar - Dt, DIC = 2 * Dbar - Dt)
  ridged_dic <- 2 * Dbar_u - Dt_u
  stored <- c(Dbar = fit$Dbar, Dthetabar = fit$Dthetabar, pD = fit$pD, DIC = fit$DIC)
  stopifnot(length(stored) == 4L, all(is.finite(stored)))

  err  <- max(abs(stored - hand))
  J    <- length(unique(g))
  p_re <- length(re)
  cat(sprintf(paste0("DIC %.2f (weighted)  ridged %.2f  pD %.2f  ",
                     "(between %d and %d)  max|stored - hand| %.2e\n"),
              stored[["DIC"]], ridged_dic, stored[["pD"]], p_re, J * p_re, err))
  stopifnot(err < 1e-6 * max(1, abs(stored[["DIC"]])))
  stopifnot(stored[["pD"]] > p_re, stored[["pD"]] < J * p_re)

  e <- stats::extractAIC(fit)
  stopifnot(identical(names(e), c("pD", "DIC")),
            isTRUE(all.equal(unname(e), unname(stored[c("pD", "DIC")]))))

  ## --- summary --------------------------------------------------------------

  s <- summary(fit, groups = levels(dat$neighborhood))
  stopifnot(isTRUE(all.equal(unname(s$dic), unname(stored[c("Dbar", "pD", "DIC")]))),
            isTRUE(all.equal(unname(s$dic_unweighted[["DIC"]]), ridged_dic)))
  out <- utils::capture.output(print(s))
  stopifnot(any(grepl("^DIC:", out)))
  print(s)

  invisible(fit)
}
