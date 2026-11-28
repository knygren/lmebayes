## Group-major groups block (block 1) of the C++ two-block sweep.
##
## The default C++ sweep draws block 1 with groups in the outer loop and all
## chains in the inner loop (glmbayesCore rNormalGLMGroupChains). The old
## chain-major loop is kept behind group_major = FALSE. This script checks,
## on airbnb_small with the ridge attached:
##   1. group_check = TRUE: every group's mode and envelope, for every chain
##      and sweep, equals rNormalGLM's (the call stops on a difference);
##   2. use_mode = TRUE: group-major and chain-major sweeps agree exactly;
##   3. random draws: from the same start, the cross-chain distribution of b
##      and the population coefficients after n_sweeps agrees between the two
##      (chains are independent, so each chain's final state is one iid draw);
##   4. time per sweep for both (block 2 is the same code in both, so the
##      difference is block 1).
##
## Model: reviews ~ walk_c + rating_c + (1 + rating_c || neighborhood),
## Poisson, as in check_ridge_part2_poisson.R. No set.seed().
##
##   Rscript C:/Rpackages/lmebayes/data-raw/check_group_major_block1.R
##   Rscript C:/Rpackages/lmebayes/data-raw/check_group_major_block1.R 0.75 200 30

args <- commandArgs(trailingOnly = TRUE)
rwt <- if (length(args) >= 1L) as.numeric(args[1L]) else 0.75
n_chains <- if (length(args) >= 2L) as.integer(args[2L]) else 200L
n_sweeps <- if (length(args) >= 3L) as.integer(args[3L]) else 30L
n_chains_check <- 4L
n_sweeps_check <- 2L

suppressPackageStartupMessages(library(pkgload))
pkgload::load_all("C:/Rpackages/lmebayesCore", quiet = TRUE)
ns <- asNamespace("lmebayesCore")
get_ns <- function(name) get(name, envir = ns)

if (!requireNamespace("bayesrules", quietly = TRUE)) {
  stop("This script requires the 'bayesrules' package.", call. = FALSE)
}

data(airbnb_small, package = "bayesrules")
dat <- airbnb_small
dat$rating_c <- dat$rating - mean(dat$rating, na.rm = TRUE)
dat$walk_c <- dat$walk_score - mean(dat$walk_score, na.rm = TRUE)
dat <- dat[stats::complete.cases(dat[, c(
  "reviews", "rating_c", "walk_c", "neighborhood"
)]), ]
dat$neighborhood <- droplevels(factor(dat$neighborhood))
form <- reviews ~ walk_c + rating_c + (1 + rating_c || neighborhood)

design <- lmebayesCore::model_setup(form, data = dat, family = poisson())
ps <- lmebayesCore::Prior_Setup_GLMM(form, data = dat, family = poisson(),
                                     pop.pwt = 0.01)
pf <- lmebayesCore::pfamily_list(ps)
re <- design$groupef.names
gl <- levels(design$group)
block1_prior <- list(ddef = TRUE, P = get_ns(".rLMM_P_from_pfamily_list")(pf, re))

icm <- get_ns(".two_block_icm_at_start")(
  design = design, prior_list = block1_prior, pfamily_list = pf,
  re_names = re, family = poisson(), tol = 1e-10, maxit = 200L
)
map <- get_ns(".two_block_index_map")(design, re, gl, icm$start)
spec <- get_ns(".two_block_spec")(design, block1_prior, pf, poisson(), re, map)
b_ref <- as.matrix(icm$b_start)
if (!is.null(rownames(b_ref))) b_ref <- b_ref[gl, , drop = FALSE]
if (!is.null(colnames(b_ref))) b_ref <- b_ref[, re, drop = FALSE]
spec <- get_ns(".two_block_ridge_attach")(spec, b_ref, rwt, re, gl)

init <- function(n) {
  get_ns(".two_block_init")(n, icm$start, icm$b_start, spec, design, re, gl)
}
sweep <- function(state, m, use_mode, group_major, group_check = FALSE) {
  get_ns(".two_block_sweep_cpp")(
    spec, state$b, state$fixef, state$iters, state$iters_ranef,
    m, use_mode, FALSE, "", rwt,
    group_major = group_major, group_check = group_check
  )
}
gap <- function(a, b) max(abs(as.numeric(a) - as.numeric(b)))
results <- list()

cat(sprintf("airbnb_small Poisson, %d groups, rwt = %g, ridge = %s\n",
            length(gl), rwt, isTRUE(spec$ridge)))

## --- 1. split check against rNormalGLM ---------------------------------------
cat(sprintf("\n1. group_check = TRUE, %d chains, %d sweeps, random draws\n",
            n_chains_check, n_sweeps_check))
ok_check <- tryCatch({
  sweep(init(n_chains_check), n_sweeps_check, FALSE, TRUE, group_check = TRUE)
  TRUE
}, error = function(e) {
  cat("   ", conditionMessage(e), "\n")
  FALSE
})
cat(sprintf("   mode and envelope equal rNormalGLM for every group and chain: %s\n",
            ok_check))
results[["split check"]] <- ok_check

## --- 2. use_mode: group-major vs chain-major, exact ----------------------------
cat(sprintf("\n2. use_mode = TRUE, %d chains, 3 sweeps: group-major vs chain-major\n",
            n_chains_check))
st0 <- init(n_chains_check)
sw_g <- sweep(st0, 3L, TRUE, TRUE)
sw_c <- sweep(st0, 3L, TRUE, FALSE)
gaps <- c(
  b = gap(sw_g$b, sw_c$b),
  fixef = max(vapply(seq_along(re), function(k) {
    gap(sw_g$fixef[[k]], sw_c$fixef[[k]])
  }, numeric(1))),
  iters = gap(sw_g$iters, sw_c$iters),
  sweep_mean = gap(sw_g$sweep_mean, sw_c$sweep_mean)
)
for (nm in names(gaps)) {
  cat(sprintf("   %-11s max |group - chain| = %.3g %s\n", nm, gaps[[nm]],
              if (gaps[[nm]] == 0) "exact" else "DIFFERS"))
}
results[["use_mode exact"]] <- all(gaps == 0)

## --- 3. random draws: cross-chain distribution after n_sweeps ------------------
cat(sprintf("\n3. Random draws, %d chains, %d sweeps from the same start\n",
            n_chains, n_sweeps))
st1 <- init(n_chains)
t_g <- system.time(sw_g <- sweep(st1, n_sweeps, FALSE, TRUE))[["elapsed"]]
t_c <- system.time(sw_c <- sweep(st1, n_sweeps, FALSE, FALSE))[["elapsed"]]

## n_chains x n_coords: b (J x p_re per chain), then fixef components.
flatten <- function(sw) {
  J <- dim(sw$b)[1L]
  p_re <- dim(sw$b)[2L]
  bm <- t(matrix(sw$b, nrow = J * p_re))
  colnames(bm) <- paste0("b[", rep(gl, p_re), ", ", rep(re, each = J), "]")
  fm <- do.call(cbind, lapply(seq_along(re), function(k) {
    f <- sw$fixef[[k]]
    colnames(f) <- paste0(re[k], ":", seq_len(ncol(f)))
    f
  }))
  cbind(bm, fm)
}
xg <- flatten(sw_g)
xc <- flatten(sw_c)
n <- nrow(xg)
z_mean <- (colMeans(xg) - colMeans(xc)) /
  sqrt(apply(xg, 2, stats::var) / n + apply(xc, 2, stats::var) / n)
var_ratio <- apply(xg, 2, stats::var) / apply(xc, 2, stats::var)
z_var <- log(var_ratio) / sqrt(4 / (n - 1))
ks_p <- vapply(seq_len(ncol(xg)), function(a) {
  suppressWarnings(stats::ks.test(xg[, a], xc[, a])$p.value)
}, numeric(1))
tab <- data.frame(
  coord = colnames(xg), mean_group = colMeans(xg), mean_chain = colMeans(xc),
  z_mean = z_mean, var_ratio = var_ratio, z_var = z_var, ks_p = ks_p,
  row.names = NULL, stringsAsFactors = FALSE
)
print(tab, digits = 3, row.names = FALSE)
z_all <- c(z_mean, z_var)
n_big <- sum(abs(z_all) > 3)
ks_min_bonf <- min(1, min(ks_p) * length(ks_p))
cat(sprintf(paste0(
  "   %d z-scores: max |z| = %.2f, |z| > 3: %d (about %.2f expected by chance)\n",
  "   KS: min p = %.3g, Bonferroni-adjusted = %.3g\n"),
  length(z_all), max(abs(z_all)), n_big, length(z_all) * 2 * stats::pnorm(-3),
  min(ks_p), ks_min_bonf))
cat(sprintf("   mean block-1 candidates per group draw: group %.3f, chain %.3f\n",
            mean(sw_g$iters_ranef) / n_sweeps, mean(sw_c$iters_ranef) / n_sweeps))
results[["posterior agreement"]] <- n_big <= 2L && ks_min_bonf > 0.01

## --- 4. timing --------------------------------------------------------------
cat(sprintf("\n4. Time per sweep, %d chains (block 2 identical in both)\n",
            n_chains))
cat(sprintf("   group-major %.3f s, chain-major %.3f s, ratio %.2f\n",
            t_g / n_sweeps, t_c / n_sweeps, t_g / t_c))

cat("\nSummary\n")
for (nm in names(results)) {
  cat(sprintf("  %-22s %s\n", nm, if (isTRUE(results[[nm]])) "OK" else "FAIL"))
}
