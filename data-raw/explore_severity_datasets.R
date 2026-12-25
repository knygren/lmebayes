## Exploratory screen of claim-severity data sets in insuranceData for a
## hierarchical Gamma (log link) demo in lmebayes.
##
## Goal: find a data set with (a) a grouping factor with a reasonable number of
## levels and (b) a within-group (claim-level) predictor whose effect on claim
## size is clearly non-zero -- and ideally differs between groups.
##
## For each data set / grouping / predictor it reports:
##   - single-predictor strength in a Gamma(log) GLM: deviance explained,
##     F test p-value, and the multiplicative effect on expected claim size
##     (per unit, per SD, or by level);
##   - within-group share of the predictor's variation (needs to be well above
##     0 to support a random slope);
##   - for the strongest predictor per grouping: glmmTMB random-intercept vs
##     random-intercept-plus-slope fit (log-likelihood gain, slope SD).
##
## Usage (interactive console is fine; takes well under a minute):
##   setwd("C:/Rpackages/lmebayes"); source("data-raw/explore_severity_datasets.R")
## Output is also written to data-raw/explore_severity_datasets.log.

stopifnot(requireNamespace("insuranceData", quietly = TRUE))
has_tmb <- requireNamespace("glmmTMB", quietly = TRUE)
log_file <- file.path("data-raw", "explore_severity_datasets.log")
sink(log_file, split = TRUE)

hdr <- function(x) cat("\n", strrep("=", 78), "\n", x, "\n", strrep("=", 78), "\n", sep = "")

load_ds <- function(name) {
  e <- new.env()
  utils::data(list = name, package = "insuranceData", envir = e)
  get(name, envir = e)
}

## Within-group share of variation for a numeric predictor (1 - between/total).
within_share <- function(x, g) {
  x <- as.numeric(x)
  if (!is.finite(stats::var(x)) || stats::var(x) == 0) return(NA_real_)
  gm <- stats::ave(x, g)
  sum((x - gm)^2) / sum((x - mean(x))^2)
}

## Strength of one predictor in a Gamma(log) GLM, response y > 0.
screen_pred <- function(d, y, v) {
  f0 <- stats::as.formula(paste(y, "~ 1"))
  f1 <- stats::as.formula(paste(y, "~", v))
  m0 <- stats::glm(f0, data = d, family = Gamma(link = "log"))
  m1 <- tryCatch(stats::glm(f1, data = d, family = Gamma(link = "log"),
                            control = list(maxit = 100)),
                 error = function(e) NULL)
  if (is.null(m1)) return(NULL)
  a <- stats::anova(m0, m1, test = "F")
  dev_expl <- 1 - stats::deviance(m1) / stats::deviance(m0)
  x <- d[[v]]
  eff <- if (is.numeric(x)) {
    b <- stats::coef(m1)[2L]
    sprintf("x%.3f per SD (SD %.3g)", exp(b * stats::sd(x)), stats::sd(x))
  } else {
    cf <- stats::coef(m1)[-1L]
    sprintf("levels x%.2f..x%.2f vs ref", exp(min(c(0, cf))), exp(max(c(0, cf))))
  }
  data.frame(predictor = v,
             type = if (is.numeric(x)) "numeric" else
               paste0("factor(", nlevels(factor(x)), ")"),
             dev_expl_pct = round(100 * dev_expl, 2),
             p_value = signif(a[["Pr(>F)"]][2L], 3),
             effect = eff, stringsAsFactors = FALSE)
}

screen_dataset <- function(name, d, y, groups, preds, note = NULL) {
  hdr(sprintf("%s  (response %s)", name, y))
  if (!is.null(note)) cat(note, "\n")
  d <- d[is.finite(d[[y]]) & d[[y]] > 0, , drop = FALSE]
  d <- d[stats::complete.cases(d[, c(y, groups, preds)]), , drop = FALSE]
  cat(sprintf("%d positive claims\n", nrow(d)))
  cat(sprintf("%s: median %.4g, mean %.4g, max %.4g, CV %.2f\n", y,
              stats::median(d[[y]]), mean(d[[y]]), max(d[[y]]),
              stats::sd(d[[y]]) / mean(d[[y]])))
  for (g in groups) {
    tg <- table(d[[g]])
    cat(sprintf("grouping %-10s: %d levels, claims per level min %d / median %g / max %d\n",
                g, length(tg), min(tg), stats::median(tg), max(tg)))
  }

  cat("\nSingle-predictor strength (Gamma log-link GLM, no grouping):\n")
  st <- do.call(rbind, lapply(preds, function(v) screen_pred(d, y, v)))
  st <- st[order(-st$dev_expl_pct), ]
  print(st, row.names = FALSE)

  for (g in groups) {
    cat(sprintf("\nWithin-group share of numeric predictors' variation, grouping %s:\n", g))
    num <- preds[vapply(preds, function(v) is.numeric(d[[v]]), logical(1))]
    num <- setdiff(num, g)
    if (length(num)) {
      print(round(vapply(num, function(v) within_share(d[[v]], d[[g]]), numeric(1)), 3))
    } else cat("  (no numeric predictors)\n")
  }

  if (has_tmb) {
    for (g in groups) {
      cand <- st$predictor[st$predictor != g & st$type == "numeric"]
      if (!length(cand)) next
      v <- cand[1L]
      d2 <- d
      d2$.x <- (d2[[v]] - mean(d2[[v]])) / stats::sd(d2[[v]])
      d2$.g <- factor(d2[[g]])
      f_int <- stats::as.formula(paste(y, "~ .x + (1 | .g)"))
      f_slp <- stats::as.formula(paste(y, "~ .x + diag(1 + .x | .g)"))
      fi <- tryCatch(glmmTMB::glmmTMB(f_int, data = d2, family = Gamma(link = "log")),
                     error = function(e) NULL)
      fs <- tryCatch(glmmTMB::glmmTMB(f_slp, data = d2, family = Gamma(link = "log")),
                     error = function(e) NULL)
      if (is.null(fi) || is.null(fs)) {
        cat(sprintf("\nglmmTMB fit failed for %s within %s\n", v, g)); next
      }
      vc <- glmmTMB::VarCorr(fs)$cond$.g
      sds <- sqrt(diag(as.matrix(vc)))
      cat(sprintf(paste0(
        "\nglmmTMB, %s (standardized) within %s: fixed effect x%.3f per SD; ",
        "group SDs: intercept %.3f, slope %.3f; logLik gain from random slope %.2f ",
        "(pdHess %s); phi %.3f\n"),
        v, g, exp(glmmTMB::fixef(fs)$cond[[2L]]), sds[1L], sds[2L],
        as.numeric(stats::logLik(fs) - stats::logLik(fi)),
        isTRUE(fs$sdr$pdHess), stats::sigma(fs)^2))
    }
  }
  invisible(st)
}

cat("insuranceData", format(utils::packageVersion("insuranceData")),
    "| glmmTMB", if (has_tmb) format(utils::packageVersion("glmmTMB")) else "not installed", "\n")

## Show structure first so variable names can be checked.
for (nm in c("AutoClaims", "AutoBi", "WorkersComp", "dataOhlsson", "dataCar", "ClaimsLong")) {
  hdr(paste("str()", nm))
  try(utils::str(load_ds(nm)))
}

## ---- AutoClaims ------------------------------------------------------------
try({
  d <- load_ds("AutoClaims")
  d$CLASS <- factor(trimws(as.character(d$CLASS)))
  screen_dataset("AutoClaims", d, "PAID", groups = c("STATE", "CLASS"),
                 preds = c("AGE", "GENDER", "CLASS", "STATE"))
})

## ---- AutoBi ----------------------------------------------------------------
try({
  d <- load_ds("AutoBi")
  for (v in c("ATTORNEY", "CLMSEX", "MARITAL", "CLMINSUR", "SEATBELT")) d[[v]] <- factor(d[[v]])
  screen_dataset("AutoBi", d, "LOSS", groups = c("MARITAL"),
                 preds = c("CLMAGE", "ATTORNEY", "SEATBELT", "CLMSEX", "CLMINSUR"),
                 note = "No natural grouping factor; MARITAL shown only as a placeholder.")
})

## ---- WorkersComp -----------------------------------------------------------
try({
  d <- load_ds("WorkersComp")
  d$CL <- factor(d$CL)
  if ("PR" %in% names(d)) d$logPR <- log(pmax(d$PR, 1e-8))
  d$YR_c <- d$YR - mean(d$YR)
  screen_dataset("WorkersComp", d, "LOSS", groups = "CL",
                 preds = intersect(c("logPR", "YR_c"), names(d)),
                 note = "PR is probably payroll (exposure); logPR as a predictor tests that.")
})

## ---- dataOhlsson (claim cost per claim) -------------------------------------
try({
  d <- load_ds("dataOhlsson")
  d <- d[d$antskad > 0, , drop = FALSE]
  d$sev <- d$skadkost / d$antskad
  d$zon <- factor(d$zon); d$mcklass_f <- factor(d$mcklass); d$kon <- factor(d$kon)
  screen_dataset("dataOhlsson", d, "sev", groups = c("zon", "mcklass_f"),
                 preds = c("agarald", "fordald", "mcklass", "bonuskl", "kon", "zon"),
                 note = "Severity = skadkost / antskad on policies with claims.")
})

## ---- dataCar (claim cost per claim) -----------------------------------------
try({
  d <- load_ds("dataCar")
  d <- d[d$clm > 0 & d$claimcst0 > 0, , drop = FALSE]
  d$sev <- d$claimcst0 / pmax(d$numclaims, 1)
  d$area <- factor(d$area); d$veh_body <- factor(d$veh_body); d$gender <- factor(d$gender)
  screen_dataset("dataCar", d, "sev", groups = c("area", "veh_body"),
                 preds = c("veh_value", "veh_age", "agecat", "gender", "veh_body", "area"),
                 note = "Severity = claimcst0 / numclaims on policies with claims.")
})

## ---- ClaimsLong --------------------------------------------------------------
try({
  d <- load_ds("ClaimsLong")
  d <- d[d$claim > 0, , drop = FALSE]
  d$agecat_f <- factor(d$agecat); d$valuecat_f <- factor(d$valuecat)
  screen_dataset("ClaimsLong", d, "claim", groups = c("agecat_f"),
                 preds = c("valuecat", "agecat", "period"),
                 note = "Grouping by policyID (40,000) is too fine for a demo; agecat shown instead.")
})

sink()
cat("\nWritten to", log_file, "\n")
