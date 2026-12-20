# Estimated-variance mixed-model calls (backup)

These files are the mixed-model estimated-variance path that **lmebayes**
used to run: a `dIndependent_Normal_Gamma()` population prior, so the
between-group variances \(\tau^2_k\) are sampled. They are excluded from
the built package with the rest of `legacy_code/`.

**lmebayes** now fits known between-group variances only. Every
`pfamily_list` component passed to `lmerb()`, `glmerb()`, `rlmerb()`, or
`rglmerb()` must be `dNormal()`. Residual dispersion may still be fixed or
`dGamma()`. Fixed-effect `lmb()` / `glmb()` calls that use
`dIndependent_Normal_Gamma()` stay in the package.

The copies here are the sources as they stood before that change, including
the mixed files whose estimated-variance sections were later removed from
the live tree.

## Restore

1. Put the engine back in **lmebayes** (`lmerb()`, `glmerb()`, `rlmerb()`,
   `rglmerb()`, and `glmerb_topup()`), or point those calls at a package
   that still fits estimated variances.
2. Copy a demo back to `demo/` and add its line to `demo/00Index`.
3. Copy `vignettes/Chapter-07.Rmd` back to `vignettes/`, and restore the
   Chapter 07 entries in `vignettes/Chapter-00.Rmd` and
   `R/lmebayes-package.R`.
4. Copy the manual tests, the `testthat` file, and the `data-raw` scripts
   back to the matching folders. The copies under `tests/` and
   `vignettes/Chapter-03.Rmd` are the versions that still contain the
   estimated-variance sections.

Fixed-effect scripts that mention `dIndependent_Normal_Gamma()` were left
in place and are not in this folder.
