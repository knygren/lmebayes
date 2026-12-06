# book_banning top-up, step 1 of 3: setup and main run (n = 1000).
# Run with source("data-raw/bb_1.R", echo = TRUE) and answer y at the prompt.

options(error = NULL)
library(lmebayes)

data("book_banning", package = "bayesrules")
dat <- book_banning
st_vars <- c("political_value_index", "median_income", "hs_grad_rate")
dat <- dat[complete.cases(dat[, c("removed", "explicit", "language", "violent",
                                  "state", st_vars)]), ]
dat$removed_i  <- as.integer(as.character(dat$removed)  == "1")
dat$explicit_i <- as.integer(as.character(dat$explicit) == "1")
dat$language_i <- as.integer(as.character(dat$language) == "1")
dat$violent_i  <- as.integer(as.character(dat$violent)  == "1")
st <- unique(dat[, c("state", st_vars)])
z  <- function(v) as.numeric(scale(st[[v]]))[match(dat$state, st$state)]
dat$pvi_c    <- z("political_value_index")
dat$income_c <- z("median_income")
dat$hs_c     <- z("hs_grad_rate")
dat$state    <- droplevels(factor(dat$state))

form <- removed_i ~ explicit_i + language_i + violent_i + pvi_c + income_c + hs_c +
  (1 + explicit_i + language_i + violent_i || state)
ps <- Prior_Setup_GLMM(form, data = dat, family = binomial(), pop.pwt = 0.01)

fit_bb_n <- function(n) {
  glmerb(form, data = dat, family = binomial(), pfamily_list = pfamily_list(ps),
         n = n, rwt = 0.01, rwt_lambda_max = 0.98, newton = TRUE, progbar = TRUE,
         topup = FALSE)
}

target_ess <- 1000
target_p   <- 0.95

## Smallest top-up n2 with P(combined ESS >= target) >= prob, from run 1's
## weights alone (delta method on (S1 + S2)^2 / (Q1 + Q2)).
size_topup <- function(fit1, target = 1000, prob = 0.95) {
  lw <- fit1$ridge_weights$log_weights
  w  <- exp(lw - max(lw))
  n1 <- length(w)
  S1 <- sum(w); Q1 <- sum(w^2)
  mu <- mean(w); nu <- mean(w^2)
  V  <- stats::cov(cbind(w, w^2))
  z  <- stats::qnorm(prob)
  lower <- function(n2) {
    T <- S1 + n2 * mu; U <- Q1 + n2 * nu
    g <- c(2 * T / U, -T^2 / U^2)
    T^2 / U - z * sqrt((n2 + n2^2 / n1) * drop(t(g) %*% V %*% g))
  }
  n2 <- 0L
  while (lower(n2) < target) n2 <- n2 + 1L
  list(n2 = n2, ess_mean = (S1 + n2 * mu)^2 / (Q1 + n2 * nu),
       ess_lower = lower(n2))
}

n1   <- 1000L
fit1 <- fit_bb_n(n1)
ess1 <- fit1$ridge_weights$ess
sz   <- size_topup(fit1, target = target_ess, prob = target_p)
n2   <- sz$n2
message(sprintf(paste0("run 1: ESS %.1f of %d (%.3f per draw); top-up n = %d ",
                       "for P(ESS >= %g) >= %.0f%% (expected ESS %.1f, ",
                       "%.0f%% lower bound %.1f)"),
                ess1, n1, ess1 / n1, n2, target_ess, 100 * target_p,
                sz$ess_mean, 100 * target_p, sz$ess_lower))
