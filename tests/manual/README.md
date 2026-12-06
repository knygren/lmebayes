# Manual validation tests

Occasional regression scripts for **major algorithm / sampler changes**. These are **not** part of `R CMD check` or `testthat`.

## Sampler settings

- **No `set.seed()`** — stochastic checks reflect real sampling variability.
- **`lmerb()` / `glmerb()` defaults** for `tv_tol` (0.01), `gap_tol` (0.0196), `mode_gap_max` (1.0). Non-Gaussian `glmerb()` fits also default to `gradient = TRUE`, `newton = TRUE` and `topup = TRUE`, so scripts on `glmerb()` defaults return more than `n` draws when the main run falls short of ESS `n`.
- Explicit args: **`n`**, **`progbar = TRUE`** only.

| Script / section | Main draws `n` | Route |
|------------------|----------------|-------|
| lmerb §1 Gaussian | 1000 | `rLMMNormal_reg_known_vcov` |
| lmerb §2 ING (same BWC model as §1) | 3000 | `rLMMNormal_reg_estimated_vcov` |
| lmerb dGamma §1 (same BWC model) | 1000 | `rLMMindepNormalGamma_reg_known_vcov` |
| lmerb dGamma §2 (same BWC + ING Block~2) | 3000 | `rLMMindepNormalGamma_reg_estimated_vcov` |
| glmerb §1 Poisson (full airbnb) | 3000 | `rGLMM_reg_known_vcov` |
| glmerb §1 Poisson (`small` → airbnb_small) | 1000 | `rGLMM_reg_known_vcov` |
| glmerb §2 ING (same airbnb) | 3000 / 1000 (`small`) | `rGLMM_reg_estimated_vcov` |
| glmerb Poisson airbnb_small, ridge distance + DIC (`rwt` 0.01 / 0.25 / 0.75) | 4000 (trailing arg sets `n`) | `rGLMM_reg_known_vcov` |
| glmerb Poisson airbnb (full, 7 fixef / 3 RE, 43 neighborhoods), ridge distance + DIC (`rwt` 0.01 / 0.25 / 0.75) | 4000 (trailing arg sets `n`) | `rGLMM_reg_known_vcov` |
| glmerb logit book_banning (all 47 states), ridge distance + DIC (`rwt` 0.01 / 0.25 / 0.75) | 500 (trailing arg sets `n`) | `rGLMM_reg_known_vcov` |
| glmerb probit / cloglog book_banning (same data, formula, prior setup), ridge distance + DIC (`rwt` 0.02 / 0.25 / 0.75) | 500 / 4000 / 4000 (trailing arg sets `n`) | `rGLMM_reg_known_vcov` |

Run from the **lmebayes package root** (reload after code changes):

```r
devtools::load_all("c:/Rpackages/glmbayesCore")   # optional, if testing dev core
devtools::load_all("c:/Rpackages/lmebayes")
setwd("c:/Rpackages/lmebayes")
source("tests/manual/test_lmerb_mer_re_validation.R")
source("tests/manual/test_lmerb_dgamma_mer_re_validation.R")
source("tests/manual/test_glmerb_mer_re_validation.R")
```

Or from PowerShell:

```powershell
cd c:\Rpackages\lmebayes
$env:GLMBAYESCORE_ROOT = "c:\Rpackages\glmbayesCore"

Rscript tests/manual/test_lmerb_mer_re_validation.R
Rscript tests/manual/test_lmerb_dgamma_mer_re_validation.R
Rscript tests/manual/test_glmerb_mer_re_validation.R small   # both sections n=1000
Rscript tests/manual/test_glmerb_mer_re_validation.R           # Poisson n=3000 + ING n=3000
Rscript tests/manual/test_glmerb_airbnb_small_dic.R            # ridge distance + DIC, rwt=0.01, n=4000
Rscript tests/manual/test_glmerb_airbnb_small_rwt025.R         # rwt=0.25: faster, TV vs 0.01
Rscript tests/manual/test_glmerb_airbnb_small_rwt075.R         # rwt=0.75: Pareto k stress
Rscript tests/manual/test_glmerb_airbnb_dic.R                  # full airbnb, richer model, rwt=0.01
Rscript tests/manual/test_glmerb_airbnb_rwt025.R               # full airbnb, rwt=0.25
Rscript tests/manual/test_glmerb_airbnb_rwt075.R               # full airbnb, rwt=0.75: Pareto k stress
Rscript tests/manual/test_glmerb_book_banning_dic.R            # logit ridge + DIC, rwt=0.01, n=500
Rscript tests/manual/test_glmerb_book_banning_rwt025.R         # logit rwt=0.25
Rscript tests/manual/test_glmerb_book_banning_rwt075.R         # logit rwt=0.75: Pareto k stress
Rscript tests/manual/test_glmerb_book_banning_probit_dic.R     # probit, rwt=0.02, n=500
Rscript tests/manual/test_glmerb_book_banning_probit_rwt025.R  # probit, rwt=0.25
Rscript tests/manual/test_glmerb_book_banning_probit_rwt075.R  # probit, rwt=0.75
Rscript tests/manual/test_glmerb_book_banning_cloglog_dic.R    # cloglog, rwt=0.02, n=500
Rscript tests/manual/test_glmerb_book_banning_cloglog_rwt025.R # cloglog, rwt=0.25
Rscript tests/manual/test_glmerb_book_banning_cloglog_rwt075.R # cloglog, rwt=0.75
Rscript tests/manual/_glmerb_combine.R                         # glmerb_topup + glmerb_combine, n = 1000 + 500
Rscript tests/manual/_glmerb_auto_topup.R                      # automatic top-up inside glmerb(), airbnb_small n = 4000, rwt = 0.2
Rscript tests/manual/_glmerb_book_banning_auto_topup.R         # automatic top-up, book_banning n = 1000 (~25 min, answer y)
Rscript tests/manual/run_all.R small
```

## Scripts

| Script | glmbayesCore routes | Notes |
|--------|---------------------|--------|
| `test_lmerb_mer_re_validation.R` | known + ING LMM | Same Big Word Club model; §2 ING Block~2 only |
| `test_lmerb_dgamma_mer_re_validation.R` | dGamma LMM + dGamma+ING | Same BWC model; dGamma σ² route only |
| `test_glmerb_mer_re_validation.R` | known + ING GLMM | Block~2 vs ICM + RE cor (Poisson airbnb) |
| `test_glmerb_airbnb_small_dic.R` | known GLMM | `rwt = 0.01`: default accuracy; asserts Pareto k < 0.7 |
| `test_glmerb_airbnb_small_rwt025.R` | known GLMM | `rwt = 0.25`: faster run, TV may sit a bit above 0.01; TV / k / elapsed reported, not asserted |
| `test_glmerb_airbnb_small_rwt075.R` | known GLMM | `rwt = 0.75`: heavy ridge where Pareto k may reach >= 0.7; the ridge warning is captured and printed, not fatal |
| `_glmerb_airbnb_small_ridge.R` | (helper) | Shared fit of `reviews ~ walk_c + rating_c + (1 + rating_c \|\| neighborhood)` at a given `rwt`: `[ridge]` message (TV, ESS, Pareto k and its reading, elapsed time), DIC vs `dpois()` recomputation, `extractAIC()` (glmerb method), summary DIC block |
| `test_glmerb_book_banning_dic.R` | known GLMM | Logit, `rwt = 0.01`: asserts Pareto k < 0.7; summary printed for all 47 states |
| `test_glmerb_book_banning_rwt025.R` | known GLMM | Logit, `rwt = 0.25`: TV / k / elapsed reported, not asserted |
| `test_glmerb_book_banning_rwt075.R` | known GLMM | Logit, `rwt = 0.75`: heavy ridge; the ridge warning is captured and printed, not fatal |
| `test_glmerb_book_banning_probit_dic.R`, `_cloglog_dic.R` | known GLMM | Probit / cloglog, `rwt = 0.02`: asserts Pareto k < 0.7; sets `lmebayesCore.mode_weights = "compare"` (ridge rate and sweep count under observed vs Fisher weights, observed weights vs ridge curvature) |
| `test_glmerb_book_banning_probit_rwt025.R`, `_cloglog_rwt025.R` | known GLMM | Probit / cloglog, `rwt = 0.25`: TV / k / elapsed reported, not asserted; mode-weights compare messages |
| `test_glmerb_book_banning_probit_rwt075.R`, `_cloglog_rwt075.R` | known GLMM | Probit / cloglog, `rwt = 0.75`: heavy ridge, warning printed, not fatal; block timing and mode-weights compare messages |
| `_glmerb_book_banning_ridge.R` | (helper) | `gradient` / `newton` arguments passed to `glmerb()` (Monte Carlo sweep count; the helper defaults both to `FALSE`, so it runs no top-up, while `glmerb()` defaults to `TRUE`); `link` argument (`"logit"` default, `"probit"`, `"cloglog"`); probit / cloglog pass `glmerControl(optimizer = "bobyqa")` to `Prior_Setup_GLMM()` and `glmerb()` because their glmer reference fits fail `checkConv` with the default optimizer. Shared fit of demo `Ex_19` model `removed_i ~ explicit_i + language_i + violent_i + pvi_c + income_c + hs_c + (1 + explicit_i + language_i + violent_i \|\| state)` (state covariates z-scored over states, predicting the random intercept only) at a given `rwt`: `[ridge]` message, DIC vs `dbinom()` recomputation, `extractAIC()`, summary DIC block, summary for every state |
| `_glmerb_combine.R` | known GLMM | airbnb_small at `rwt = 0.2`: `glmerb(topup = FALSE)` with `n` 1000, then `glmerb_topup()` with 500 more (trailing args set both) and `glmerb_combine()`: top-up reuses the certification, single-fit structure, renumbered draws, concatenated ridge gaps, recomputed DIC, rejection of mismatched fits, methods and plots |
| `_glmerb_auto_topup.R` | known GLMM | airbnb_small, `n` 4000 and `rwt = 0.2` or trailing args: default `glmerb()` tops up to ESS >= `n` and returns the pooled draws (`convergence$topup`, renumbered draws, pooled ridge weights); with `n = 500`, `topup = FALSE` and `gradient = newton = FALSE` return exactly 500 draws; a Gaussian fit on the defaults prints no `'gradient' / 'newton' ignored` message, one with `newton = TRUE` supplied does |
| `_glmerb_book_banning_auto_topup.R` | known GLMM | Book_banning model of `data-raw/bb_1.R` (logit, `rwt = 0.01` raised by `rwt_lambda_max = 0.98`) on `glmerb()` defaults, `n` 1000 or trailing arg: the ridge ESS falls short by about 6%, so the automatic top-up adds a real share of draws; reports main and pooled ESS, top-up size, TV, Pareto k and DIC, then the summary |
| `_bwc_lmerb_fixture.R` | (helper) | Shared BWC dat/form; drops rank-deficient `school_id` levels before prior setup |
| `_lmerb_dgamma_fixture.R` | (helper) | dGamma `dispersion_ranef` builder |
| `_block2_fixef_validate.R` | (helper) | Bind `lmebayes:::.validate_manual_block2_fixef` after `load_all()` |
| `_lmerb_re_validate.R` | (helper) | Bind `lmebayes:::.validate_lmerb_re` after `load_all()` |
| `_glmerb_re_validate.R` | (helper) | Bind `lmebayes:::.validate_glmerb_re` after `load_all()` |
| `test_lmerb_fixed_vector_dispersion.R` | (standalone) | Fixed per-group `dispersion_ranef` vector (`dispersion_mode = "fixed_vector"`); `lme4::sleepstudy`, no `bayesrules` needed. Covers `lmerb()`, `summary_sigma2()`, validation errors, and `glmerb(family = gaussian())` parity |

Demos under `demo/` mirror these routes (`Ex_12`/`Ex_21` Gaussian+ING; `Ex_24`/`Ex_25` dGamma) with fuller printed output.

**BWC fixture:** `_bwc_lmerb_fixture.R` subsets to algebraically **full-rank** schools (`model_setup()$re_rank`) before `Prior_Setup_GLMM`, matching `Ex_24` / `Ex_25`.

**dGamma note:** Block~1 uses center → build → dispersion build → sim; the manual dGamma script uses the **same** filtered Big Word Club rows and formula as `test_lmerb_mer_re_validation.R`.

**dGamma §1–§2 (BlockEnvelopeCentering):** chain means should match **`lmer_full`** (cor ≈ 1). **`fixef.mode` / `ranef.mode` ICM checks are skipped** (`z_icm_max = Inf`, relaxed RE ICM). **`se_ratio` uses the full `[0.85, 1.05]` band on all mapped rows** (do not pass `ing = TRUE` here — that only relaxes `null_effects` for Gaussian/glmer ING shrinkage). §2 still differs from §1 on dispersion sampling and structural checks only.

**Block~2 fixef `se_ratio`:** Gaussian §1 and glmer §1 enforce `0.85 <= post_sd/lmer_se <= 1.05` on all mapped rows. **Gaussian/glmer ING** (`ing = TRUE`) relaxes the lower bound on `null_effects` only. dGamma §1–§2 skip ICM via `z_icm_max = Inf` but keep full `se_ratio` enforcement.

## Environment

| Variable | Purpose |
|----------|---------|
| `LMEBAYES_ROOT` | Package root if not running from it |
| `GLMBAYESCORE_ROOT` | Load dev glmbayesCore before lmebayes (see `_load.R`) |
