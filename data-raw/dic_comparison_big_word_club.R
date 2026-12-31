## DIC comparison across model specifications on bayesrules::big_word_club
##
## The same data (one fixed set of rows) and the same observation-level
## (conditional) deviance, -2 sum log N(y_i | eta_i, sigma^2), through four
## specifications of the school effects:
##
##   1. lmb()       complete pooling: every coefficient shared by all schools
##   2. lmbBlock()  no pooling: each school has its own coefficients (and its
##                  own sigma^2, the per-block default)
##   3. lmerb()     partial pooling of every coefficient: random intercept and
##                  random slopes, (1 + distracted_ppvt + distracted_a1 || school_id)
##   4. lmerb()     random intercept only; the two slopes are common effects
##                  shared by all schools, (1 | school_id)
##
## plus 2b, a supplementary no-pooling run with ONE sigma^2 for all schools
## (the value models 3 and 4 use), to separate "own coefficients" from
## "own variance" when reading model 2.
##
## Two panels:
##   A. sigma^2 FIXED (the package defaults: dNormal, pfamily_list() of
##      Prior_SetupGroup(), dispersion_ranef = group.dispersion). pD counts
##      coefficients only. A fixed sigma^2 is estimated from the same data but
##      not penalised, so model 2 (34 own variances) is favoured; read panel A
##      with that in mind, or compare 1, 2b, 3 and 4 only.
##   B. sigma^2 SAMPLED (dNormal_Gamma for lmb(); ptypes = "dNormal_Gamma" for
##      lmbBlock(), one sigma^2 per school; a pooled dGamma() from
##      Prior_Setup_GLMM()$group.ing_prior for lmerb()). pD then also counts
##      the variances, so the four models are scored the same way. A sampled
##      per-school sigma^2 in lmerb() is not available (Chapter 08).
##
## Data: Chapter 04's filter (valid PPVT score, complete cases on the variables
## used), restricted to schools where model 2 can be fitted: full rank for
## intercept + two slopes and estimable on their own (model_setup()'s
## groupef.rank and groupef.estimable), with at least p + min_resid_df pupils,
## so each school's own sigma^2 is estimable.
## All four models then use exactly these rows.
##
## Priors: package defaults throughout (Prior_Setup(), Prior_SetupGroup(),
## Prior_Setup_GLMM(), pfamily_list(), group.ing_prior). No set.seed(): the samplers run
## in parallel and do not reproduce draws from a seed; DIC varies slightly
## between runs (Monte Carlo error), much less than the differences between
## the specifications.
##
## Usage (from the lmebayes package root, with lmebayes, glmbayes,
## glmbayesCore installed):
##   source("data-raw/dic_comparison_big_word_club.R")
##   res <- dic_comparison_big_word_club()
##   res$table

dic_comparison_big_word_club <- function(n = 1000L, min_resid_df = 2L) {
  suppressPackageStartupMessages(library(lmebayes))
  if (!requireNamespace("bayesrules", quietly = TRUE)) stop("Install bayesrules.")
  quiet <- function(expr) {
    utils::capture.output(r <- suppressMessages(expr))
    r
  }

  ## ---- data ---------------------------------------------------------------
  data(big_word_club, package = "bayesrules", envir = environment())
  dat <- big_word_club
  dat$school_id <- factor(dat$school_id)
  vars <- c("score_ppvt", "distracted_ppvt", "distracted_a1", "school_id")
  dat <- subset(dat, !is.na(score_ppvt) & !is.na(invalid_ppvt) & invalid_ppvt == 0L &
                  complete.cases(dat[, vars]))
  dat$school_id <- droplevels(dat$school_id)
  n_all <- nrow(dat); k_all <- nlevels(dat$school_id)

  form1 <- score_ppvt ~ distracted_ppvt + distracted_a1
  form3 <- score_ppvt ~ distracted_ppvt + distracted_a1 +
    (1 + distracted_ppvt + distracted_a1 || school_id)
  form4 <- score_ppvt ~ distracted_ppvt + distracted_a1 + (1 | school_id)
  p <- 3L

  ## Schools where the no-pooling fit works: full rank and enough pupils.
  ds0 <- quiet(model_setup(form3, data = dat))
  ok_school <- ds0$groupef.rank & ds0$groupef.estimable
  if (is.null(ok_school)) stop("model_setup() returned no groupef.rank / groupef.estimable.")
  full_rank <- names(ok_school)[ok_school]
  n_j <- table(dat$school_id)
  enough <- names(n_j)[n_j >= p + min_resid_df]
  keep <- intersect(full_rank, enough)
  dropped <- setdiff(levels(dat$school_id), keep)
  if (!length(keep)) stop("no school is full rank, estimable and large enough.")
  dat <- subset(dat, school_id %in% keep)
  dat$school_id <- droplevels(dat$school_id)
  ds3 <- quiet(model_setup(form3, data = dat))
  stopifnot(all(ds3$groupef.rank & ds3$groupef.estimable))
  cat(sprintf(paste0("\nData: %d pupils in %d schools after the Chapter 04 filter; kept %d pupils ",
                     "in %d schools (full rank, estimable, >= %d pupils).\nDropped %d school(s): %s\n"),
              n_all, k_all, nrow(dat), nlevels(dat$school_id), p + min_resid_df,
              length(dropped), paste(dropped, collapse = ", ")))

  ## ---- 1. lmb(): complete pooling ------------------------------------------
  ps1 <- quiet(Prior_Setup(form1, family = gaussian(), data = dat))
  cat("Fitting 1 (lmb) ...\n")
  f1 <- quiet(lmb(form1, data = dat, n = n,
                  pfamily = dNormal(ps1$mu, ps1$Sigma, dispersion = ps1$dispersion)))

  ## ---- 2. lmbBlock(): no pooling (own coefficients, own sigma^2) ----------
  ps2 <- quiet(Prior_SetupGroup(form1, group = "school_id", data = dat, family = gaussian()))
  cat("Fitting 2 (lmbBlock) ...\n")
  f2 <- quiet(lmbBlock(form1, block = "school_id", pfamily_list = pfamily_list(ps2),
                       data = dat, n = n))

  ## ---- 3. lmerb(): random intercept and slopes ----------------------------
  ps3 <- quiet(Prior_Setup_GLMM(form3, data = dat))
  cat("Fitting 3 (lmerb, all coefficients vary) ...\n")
  f3 <- quiet(lmerb(form3, data = dat, pfamily_list = pfamily_list(ps3),
                    dispersion_ranef = ps3$group.dispersion, n = n, progbar = FALSE))

  ## ---- 4. lmerb(): random intercept, common slopes ------------------------
  ps4 <- quiet(Prior_Setup_GLMM(form4, data = dat))
  cat("Fitting 4 (lmerb, random intercept, common slopes) ...\n")
  f4 <- quiet(lmerb(form4, data = dat, pfamily_list = pfamily_list(ps4),
                    dispersion_ranef = ps4$group.dispersion, n = n, progbar = FALSE))

  ## ---- 2b. lmbBlock() with one common sigma^2 (supplementary) -------------
  s2_common <- as.numeric(ps3$group.dispersion)
  pf2b <- stats::setNames(lapply(names(ps2), function(b)
    dNormal(ps2[[b]]$mu, ps2[[b]]$Sigma, dispersion = s2_common)), names(ps2))
  cat("Fitting 2b (lmbBlock, common sigma^2) ...\n")
  f2b <- quiet(lmbBlock(form1, block = "school_id", pfamily_list = pf2b, data = dat, n = n))

  ## ---- panel B: sigma^2 sampled -------------------------------------------
  cat("Fitting 1s (lmb, sampled sigma^2) ...\n")
  f1s <- quiet(lmb(form1, data = dat, n = n,
                   pfamily = dNormal_Gamma(ps1$mu, Sigma_0 = ps1$Sigma_0,
                                           shape = ps1$shape, rate = ps1$rate)))
  cat("Fitting 2s (lmbBlock, sampled sigma^2 per school) ...\n")
  f2s <- quiet(lmbBlock(form1, block = "school_id",
                        pfamily_list = pfamily_list(ps2, ptypes = "dNormal_Gamma"),
                        data = dat, n = n))
  disp_gamma <- function(ps) {
    m <- ps$group.ing_prior
    dGamma(shape = m$shape, rate = m$rate,
           beta = matrix(0, 1, 1, dimnames = list("(Intercept)", NULL)),
           Inv_Dispersion = TRUE, max_disp_perc = m$max_disp_perc,
           disp_lower = m$disp_lower, disp_upper = m$disp_upper)
  }
  cat("Fitting 3s (lmerb, all coefficients vary, sampled sigma^2) ...\n")
  f3s <- quiet(lmerb(form3, data = dat, pfamily_list = pfamily_list(ps3),
                     dispersion_ranef = disp_gamma(ps3), n = n, progbar = FALSE))
  cat("Fitting 4s (lmerb, random intercept, sampled sigma^2) ...\n")
  f4s <- quiet(lmerb(form4, data = dat, pfamily_list = pfamily_list(ps4),
                     dispersion_ranef = disp_gamma(ps4), n = n, progbar = FALSE))

  ## ---- tables -------------------------------------------------------------
  one <- function(f) c(Dbar = f$Dbar, Dthetabar = f$Dthetabar, pD = f$pD, DIC = f$DIC)
  blk <- function(f) colSums(do.call(rbind, lapply(unclass(f), one)))
  ddic <- function(tab, ref_rows) cbind(tab, dDIC = tab[, "DIC"] - min(tab[ref_rows, "DIC"]))
  tabA <- ddic(rbind(
    "1  lmb: all shared"                    = one(f1),
    "2  lmbBlock: own coefs, own sigma2"    = blk(f2),
    "3  lmerb: (1 + slopes || school)"      = one(f3),
    "4  lmerb: (1 | school), common slopes" = one(f4),
    "2b lmbBlock: own coefs, common sigma2" = blk(f2b)
  ), 1:4)
  tabB <- ddic(rbind(
    "1s lmb: all shared"                    = one(f1s),
    "2s lmbBlock: own coefs, own sigma2"    = blk(f2s),
    "3s lmerb: (1 + slopes || school)"      = one(f3s),
    "4s lmerb: (1 | school), common slopes" = one(f4s)
  ), 1:4)
  s2_blocks <- vapply(names(ps2), function(b) as.numeric(ps2[[b]]$dispersion), numeric(1))
  post_mean <- function(f) mean(as.numeric(f$dispersion))
  s2_blocks_s <- vapply(unclass(f2s), post_mean, numeric(1))
  disp_draws <- function(f) {
    d <- f$group.dispersion
    if (is.null(d)) d <- f$dispersion
    mean(as.numeric(d))
  }
  sigma2 <- c(
    "1"  = sprintf("fixed %.1f (pooled lm)", ps1$dispersion),
    "2"  = sprintf("fixed, own per school: median %.1f, range %.1f-%.1f",
                   stats::median(s2_blocks), min(s2_blocks), max(s2_blocks)),
    "3"  = sprintf("fixed %.1f (within-school, lmer)", as.numeric(ps3$group.dispersion)),
    "4"  = sprintf("fixed %.1f (within-school, lmer)", as.numeric(ps4$group.dispersion)),
    "2b" = sprintf("fixed %.1f (model 3's value, all schools)", s2_common),
    "1s" = sprintf("sampled, posterior mean %.1f", post_mean(f1s)),
    "2s" = sprintf("sampled per school, posterior means: median %.1f, range %.1f-%.1f",
                   stats::median(s2_blocks_s), min(s2_blocks_s), max(s2_blocks_s)),
    "3s" = sprintf("sampled, posterior mean %.1f", disp_draws(f3s)),
    "4s" = sprintf("sampled, posterior mean %.1f", disp_draws(f4s))
  )
  n_obs <- c(nobs(f1), sum(vapply(unclass(f2), nobs, numeric(1))),
             nobs(f1s), sum(vapply(unclass(f2s), nobs, numeric(1))), nrow(dat))
  stopifnot(length(unique(n_obs)) == 1L)

  cat(sprintf("\n=== DIC comparison: %d pupils, %d schools, n = %d draws ===\n",
              nrow(dat), nlevels(dat$school_id), n))
  cat("\nA. sigma^2 fixed (package defaults; pD counts coefficients only)\n")
  print(round(tabA, 2))
  cat("\nB. sigma^2 sampled (pD also counts the variances)\n")
  print(round(tabB, 2))
  cat("\nsigma^2:\n")
  for (k in names(sigma2)) cat(sprintf("  %-3s %s\n", k, sigma2[k]))
  cat(paste0("\nDeviance: -2 x Gaussian log-likelihood of every pupil given his or her ",
             "school's coefficients and sigma^2;\nlmbBlock rows are sums over schools. ",
             "dDIC is relative to the best of the first four rows of each panel.\n",
             "In panel A a fixed sigma^2 is estimated from the data but adds nothing to pD, ",
             "so model 2's 34 own variances are not penalised; compare 1, 2b, 3, 4 there,\n",
             "and use panel B to compare own vs pooled variances.\n"))
  tab <- rbind(tabA, tabB)
  invisible(list(table = tab, sigma2 = sigma2, data = dat, dropped = dropped,
                 fits = list(f1 = f1, f2 = f2, f3 = f3, f4 = f4, f2b = f2b,
                             f1s = f1s, f2s = f2s, f3s = f3s, f4s = f4s)))
}
