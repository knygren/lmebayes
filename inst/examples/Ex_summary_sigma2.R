## summary_sigma2(): fixed per-group residual variances (lme4::sleepstudy)
##
## Reaction time versus centered days of sleep deprivation, with a random
## intercept and slope by Subject.  Instead of one pooled sigma^2, each
## subject gets a known sigma^2_j: here its residual variance from a
## reference lmer fit (as in vignette("Chapter-08", package = "lmebayes")).

data(sleepstudy, package = "lme4")
dat <- sleepstudy
dat$Days_c <- dat$Days - mean(dat$Days)

form <- Reaction ~ Days_c + (1 + Days_c || Subject)
ps   <- Prior_Setup_GLMM(form, data = dat, pop.pwt = 0.01)

## Per-subject residual variances, named by Subject level
m <- lme4::lmer(form, data = dat, REML = TRUE)
v <- tapply(residuals(m), dat$Subject, var)
round(c(min = min(v), max = max(v), ratio = max(v) / min(v)), 1)

## Every variance is known, so the draws are exact and independent
set.seed(2024)
fit <- lmerb(
  form, data = dat,
  pfamily_list     = pfamily_list(ps),
  dispersion_ranef = v,
  dispformula      = ~Subject,
  n                = 200L,
  progbar          = FALSE
)

## The fixed sigma^2_j next to the pooled lmer residual variance
s2 <- summary_sigma2(fit)
s2
head(as.data.frame(s2))
