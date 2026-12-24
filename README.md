# lmebayes

![License: GPL (>= 2)](https://img.shields.io/badge/license-GPL%20%28%3E%3D%202%29-blue.svg)

**lmebayes** fits Bayesian linear and generalized linear mixed-effects models
with a single grouping factor. Its two model functions, `lmerb()` and
`glmerb()`, take the same formulas as `lme4::lmer()` and `lme4::glmer()` and
support Gaussian, Poisson, binomial and Gamma responses.

The between-group variances are treated as known, at values calibrated from a
reference **lme4** fit. Under that assumption:

- **Gaussian models** are sampled exactly: the draws are independent and come
  from the posterior itself, with no Markov chain. This holds for a fixed
  residual variance and for a single pooled residual variance with a Gamma
  prior.
- **Generalized linear mixed models** use a two-block Gibbs sampler started at
  the joint posterior mode. Its run length is certified by explicit
  convergence bounds for a ridge-modified posterior, and Pareto smoothed
  importance weights carry the draws to the true posterior.

The sampling engines live in **glmbayesCore**; **lmebayes** provides the
formula interface, the prior workflow and the methods for fitted models.

Version 0.1.0; requires **glmbayesCore** (>= 0.6.0).

## Installation

Install from CRAN:

```r
install.packages("lmebayes")
```

This also installs the CRAN packages **lmebayes** builds on, including
**glmbayesCore** (>= 0.6.0) and **glmbayes**.

Binary packages run on the CPU. Optional OpenCL (GPU) acceleration of the
envelope construction requires installing **glmbayesCore** from source on a
system with OpenCL; see `vignette("Core-11", package = "glmbayesCore")`.

## Minimal working example

Requires the suggested package **bayesrules**.

```r
library(lmebayes)

data(big_word_club, package = "bayesrules")
dat <- big_word_club
dat$school_id <- factor(dat$school_id)
dat <- subset(dat, !is.na(score_ppvt) & !is.na(invalid_ppvt) &
                invalid_ppvt == 0L)
dat <- dat[complete.cases(dat[, c("score_ppvt", "distracted_ppvt",
                                  "free_reduced_lunch", "school_id")]), ]

## Random intercept and random distracted_ppvt slope by school
form <- score_ppvt ~ free_reduced_lunch + distracted_ppvt +
  (1 + distracted_ppvt || school_id)

## Priors calibrated from a reference lmer fit (prior weight 0.01)
ps <- Prior_Setup_GLMM(form, data = dat, pop.pwt = 0.01)

fit <- lmerb(
  form,
  data             = dat,
  pfamily_list     = pfamily_list(ps),
  dispersion_ranef = ps$group.dispersion
)

print(fit)
summary(fit)
lme4::ranef(fit)
```

With the residual variance fixed at `ps$group.dispersion`, every variance is
known, so the 1,000 default draws are exact and independent. Set
`simulate = FALSE` to get the exact posterior mean without drawing.

## Specifying a model

A fit is built in three steps, each with its own help page:

1. `model_setup()` turns the formula into the design matrices for the two
   blocks (group-level coefficients and population-level coefficients) and
   checks identifiability.
2. `Prior_Setup_GLMM()` calibrates the priors from a reference
   `lmer()`/`glmer()` fit: the between-group variances and their priors, and
   the residual variance for families that have one.
3. `pfamily_list()` turns the calibration into one `dNormal()` prior per
   random-effect coefficient, which `lmerb()` and `glmerb()` take as
   `pfamily_list`.

`lmerb()` and `glmerb()` call `model_setup()` themselves; the priors are
passed in as `pfamily_list` (step 3) and, for Gaussian models,
`dispersion_ranef`.

For the residual variance in Gaussian models, `dispersion_ranef` can be:

| Choice | Argument | Draws |
|---|---|---|
| Fixed, one value | a positive number, e.g. `ps$group.dispersion` | exact, independent |
| Sampled, one value | a `dGamma()` prior | exact, independent |
| Fixed, one value per group | a named numeric vector, with `dispformula = ~group` | exact, independent |

## Function overview

| Group | Functions |
|---|---|
| Model fitting | `lmerb()`, `glmerb()` |
| Methods for fitted models | `print()`, `summary()`, `fixef()`, `ranef()`, `coef()`, `summary_sigma2()`, `glmerb_combine()`, `glmerb_topup()` |
| Model setup | `model_setup()`, `Prior_Setup_GLMM()`, `pfamily_list()`, `dGamma_list()`, `Prior_SetupGroup()` |
| Matrix-level samplers | `rlmerb()`, `rglmerb()` |
| Convergence diagnostics | `plot_mean_convergence()`, `plot_var_convergence()` |
| Block-wise models (no pooling) | `lmbBlock()`, `glmbBlock()` |
| Utilities | `has_opencl()` |

`fixef()` and `ranef()` are the **lme4** generics. The setup functions,
matrix-level samplers and convergence plots are implemented in
**glmbayesCore** and re-exported. `glmb()`, `lmb()`, `Prior_Setup()` and the
`dNormal()` family of prior constructors are also re-exported, from
**glmbayes** and **glmbayesCore**, for the block-wise models.

## Examples and demos

Use `example()` for quick help-page examples (setup and point estimates only;
safe for `R CMD check`). Use `demo()` for full sampling workflows with stored
draws (may take minutes). After sampling, the demos print tables comparing the
**lme4** reference fit with the Bayesian posterior means of the random
effects.

For occasional sampler validation after major algorithm changes, see
[`tests/manual/README.md`](tests/manual/README.md)
(`Rscript tests/manual/run_all.R small`).

```r
## Bayesian linear mixed-effects model (no simulation)
example("lmerb")    ## big_word_club Gaussian LMM (small formula)

## Small lme4-style model with simulation (sleepstudy)
demo("Ex_14_lmerb_Sleepstudy", package = "lmebayes")

## Bayesian generalized linear mixed-effects model (no simulation)
example("glmerb")   ## airbnb_small Poisson GLMM

## Same model with simulation
demo("Ex_14_glmerb_airbnb_small", package = "lmebayes")

## Larger lmerb model
demo("Ex_12_lmerb_BigWordClub", package = "lmebayes")

## Larger glmerb model
demo("Ex_13_glmerb_Airbnb", package = "lmebayes")

## Bayes Rules book_banning (binomial GLMM; requires bayesrules)
demo("Ex_16_glmerb_book_banning", package = "lmebayes")
## Minimal Ch. 18-style: violent_i + state RE / random slope

demo("Ex_19_glmerb_book_banning_state_covariates", package = "lmebayes")
## State covariates in X_hyper for the intercept RE

demo("Ex_23_lmerb_joint_posterior_mode_four_cases", package = "lmebayes")
## Gaussian LMM: known-variance routes at lmerb() (joint mode / ICM; no Gibbs)
##   case 1 -> rLMMNormal_reg_known_vcov
##   case 3 -> rLMMindepNormalGamma_reg_known_vcov

demo("Ex_24_lmerb_dGamma_BigWordClub", package = "lmebayes")
## Gaussian LMM, random sigma^2 (dGamma dispersion_ranef); fixed Block~2 tau^2
##   -> rLMMindepNormalGamma_reg_known_vcov (Ex_23 case 3 with Gibbs)
##   TEMP: full-rank schools only (see demo header)
```

`demo(package = "lmebayes")` lists all demos.

## Vignettes

`browseVignettes("lmebayes")` lists the chapters:

- **Part 1 — Foundations:** Chapter 00 (introduction and roadmap),
  Chapter 01 (getting started), Chapter 02 (from `lm` and `glm` to mixed
  models).
- **Part 2 — Specifying a model:** Chapter 03 (the prior workflow),
  Chapter 04 (linear mixed models with `lmerb()`), Chapter 05 (reading the
  output).
- **Part 3 — Convergence and variance components:** Chapter 06
  (convergence and `tv_tol`), Chapter 08 (observation dispersion).
- **Part 4 — Generalized linear mixed models:** Chapter 09 (Poisson),
  Chapter 10 (binomial), Chapter 11 (point estimates without simulation).
- **Part 5 — Extensions and comparisons:** Chapter 12 (row-block models),
  Chapter 13 (comparison with **lme4** and **glmmTMB**).

The theory behind the samplers is in the **glmbayesCore** vignettes Core 27 to
Core 30, for example `vignette("Core-29", package = "glmbayesCore")`.

## Methodology

For Gaussian models with known variances the joint posterior is
multivariate normal, and the draws are taken from it directly. With a pooled
Gamma prior on the residual variance, the variance is drawn from its marginal
posterior and the coefficients from the normal posterior given that value.

When the exact route is not available, the two-block Gibbs sampler alternates
between the group-level coefficients and the population-level coefficients.
For Gaussian models its run length follows from the total-variation bounds of
Nygren (2020). For generalized linear mixed models it follows from explicit
convergence bounds for a ridge-modified posterior (Nygren 2026); Pareto
smoothed importance sampling (Vehtari et al. 2024) then carries the draws to
the true posterior. Group-level draws for non-Gaussian families use the
likelihood-subgradient accept-reject samplers of Nygren and Nygren (2006).

## Limitations

- One grouping factor.
- Between-group variances are treated as known; estimating them is not yet
  supported.
- A separate sampled residual variance for each group is not yet supported.
- Likelihoods must be log-concave.

## References

- Nygren, K. N. and Nygren, L. M. (2006). Likelihood subgradient densities.
  *Journal of the American Statistical Association*, 101(475), 1144–1156.
  <https://doi.org/10.1198/016214506000000357>
- Nygren, K. N. (2020). On the total variation distance between multivariate
  normal densities with applications to two-block Gibbs samplers. Working
  manuscript; results in `vignette("Core-27", package = "glmbayesCore")`.
- Nygren, K. N. (2026). Explicit convergence bounds for two-block Gibbs
  samplers in hierarchical models with log-concave likelihoods. Working paper;
  results in `vignette("Core-29", package = "glmbayesCore")`.
- Vehtari, A., Simpson, D., Gelman, A., Yao, Y. and Gabry, J. (2024). Pareto
  smoothed importance sampling. *Journal of Machine Learning Research*,
  25(72), 1–58.
- Bates, D., Mächler, M., Bolker, B. and Walker, S. (2015). Fitting linear
  mixed-effects models using lme4. *Journal of Statistical Software*, 67(1),
  1–48. <https://doi.org/10.18637/jss.v067.i01>

## For developers

Inventories of exported and internal functions are in
[inst/R_EXPORTED_AND_DOCUMENTED.md](inst/R_EXPORTED_AND_DOCUMENTED.md),
[inst/R_INTERNAL_HELPERS.md](inst/R_INTERNAL_HELPERS.md) and
[inst/R_FUNCTION_INVENTORY.md](inst/R_FUNCTION_INVENTORY.md).

## License

GPL (>= 2)
