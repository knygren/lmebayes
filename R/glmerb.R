#' Bayesian generalized linear mixed-effects model fit
#'
#' Draft entry point for \pkg{lmebayes} GLMM models with a \code{glmer}-like
#' interface, analogous to \code{\link{lmerb}} for Gaussian responses and to
#' \code{\link{glmb}} for fixed-effects GLMs.
#'
#' It takes the same arguments as \code{\link{lmerb}} plus \code{family}.
#' With \code{family = gaussian()} it fits the same model as
#' \code{\link{lmerb}}, differing only in that the embedded reference fit
#' comes from \code{\link[lme4]{glmer}} rather than \code{\link[lme4]{lmer}}.
#'
#' @details
#' \strong{The model being estimated.}
#' For group \eqn{j = 1, \dots, J} with link \eqn{g},
#' \deqn{y_j \mid \beta_j \sim \mathrm{family}\big(g^{-1}(D_j \beta_j)\big),
#'       \qquad \beta_j \mid \gamma, \Psi \sim N(\mathcal{W}_j \gamma,\; \Psi),}
#' where \eqn{\gamma} collects the level-2 fixed effects, \eqn{\Psi} is
#' diagonal with entries \eqn{\tau^2_k} (one per random-effect coefficient),
#' and \eqn{\mathcal{W}_j} is built by \code{\link{model_setup}} from the
#' level-2 predictors.  As in \code{\link{lmerb}}, only a single grouping
#' factor and uncorrelated (\code{||}) random-effect terms are supported.
#' Common effects (fixed effects without a matching random effect; see
#' \code{\link{lmerb}}) are supported for \code{family = gaussian()} only.
#' Marginalizing recovers the usual \code{\link[lme4]{glmer}} form with
#' \eqn{X_j = D_j \mathcal{W}_j}, \eqn{Z_j = D_j}, and mean-zero random
#' effects \eqn{b_j = \beta_j - \mathcal{W}_j \gamma}.
#'
#' Supported families are \code{gaussian()}, \code{poisson()},
#' \code{binomial()} (logit, probit and cloglog links), and
#' \code{Gamma(link = "log")}.  What they have in common is a
#' \emph{log-concave} likelihood, which is the condition the envelope
#' accept-reject sampler requires (Nygren and Nygren 2006).  \code{Gamma()}
#' defaults to the inverse link, so give \code{link = "log"} explicitly.
#'
#' Because the link is applied within groups, \eqn{\beta_j} and
#' \eqn{\gamma} live on the link scale --- log rates for \code{poisson()},
#' log-odds for \code{binomial()} --- so any summary on the response scale
#' must apply the inverse link to the draws rather than to their averages.
#'
#' \strong{What the priors decide.}
#' \code{pfamily_list} carries one component per random-effect coefficient.
#' Every component must be \code{dNormal()}, which holds the between-group
#' variance \eqn{\tau^2_k} at the supplied value.  \code{dispersion_ranef} is the
#' observation-level dispersion: the residual variance for \code{gaussian()},
#' and the fixed dispersion \eqn{\phi} for \code{Gamma()} (variance
#' \eqn{\phi\mu^2}, shape \eqn{1/\phi}); it must be \code{NULL} for
#' \code{poisson()} and \code{binomial()}, which have no free dispersion
#' parameter.  Both are normally built from one
#' \code{\link{Prior_Setup_GLMM}} object, as \code{pfamily_list(ps)} and
#' \code{ps$group.dispersion}.
#'
#' \strong{The glmmTMB reference fit.}
#' For every family here (binomial with any link, Poisson, Gamma) the
#' classical reference fit is \pkg{glmmTMB}, not \pkg{lme4}.
#' \code{\link{Prior_Setup_GLMM}} calibrates the priors from it, and
#' \code{glmerb()} stores the same reference as \code{fit$glmmTMB}
#' (alongside \code{fit$glmer}, kept for comparison); \code{print()},
#' \code{summary()}, \code{fixef(type = "mer")} and the comparison helpers
#' report against it.  For canonical links (logit, Poisson log) the two
#' packages give the same fit.  For probit and cloglog \code{glmmTMB}
#' reaches a higher Laplace log-likelihood and converges more reliably, where
#' \code{glmer()}'s default optimizer can stop short; a \code{glmer()}
#' convergence problem is then reported as a message, not a warning.  For
#' \code{Gamma()}, \code{glmer()} reports a moment-type dispersion that it
#' does not use in its own conditional modes (they are those of
#' \eqn{\phi = 1}), while \code{glmmTMB} estimates \eqn{\phi} by maximum
#' likelihood and uses it consistently; \code{\link{Prior_Setup_GLMM}}
#' returns that \eqn{\phi} as \code{group.dispersion}.  See
#' \code{demo("Ex_29_glmerb_gamma_motorcycle", package = "lmebayes")}.
#'
#' \strong{What the returned draws are.}
#' As in \code{\link{lmerb}}, \code{glmerb} runs \code{n} independent
#' replicate chains and stores one draw from each, taken at that chain's
#' final sweep.  The draws are therefore mutually independent --- an iid
#' sample, not an autocorrelated trace --- so ordinary Monte Carlo standard
#' errors apply and there is nothing to thin or diagnose for
#' autocorrelation.
#'
#' The accompanying guarantee is weaker here than for a Gaussian response,
#' and the difference matters.  With \code{family = gaussian()} and fixed
#' variances the posterior is exactly normal and the sweep count is
#' certified.  A Poisson or binomial posterior is not normal, so the same
#' calibration is applied at local curvature near the posterior mode.  The
#' resulting \code{m_convergence} is a well-motivated sweep \emph{budget}
#' rather than a proof, and \code{tv_tol} should be read that way.
#' Tightening it is cheap: cost grows only logarithmically in
#' \eqn{1/}\code{tv_tol}.
#'
#' The same fact --- that the mode of a skewed posterior is not its mean ---
#' is why a short \strong{pilot stage} runs first.  Its cross-chain average
#' gives the main chains a better starting point than the mode does, which
#' shortens the main stage.  Pilot draws are diagnostic only and are never
#' part of the returned sample.  \code{gap_tol} and \code{mode_gap_max} are
#' legacy controls used when \code{tv_tol} is \code{NULL}.
#'
#' \strong{Point estimates (simulate = FALSE).}
#' \code{simulate = FALSE} returns the joint posterior \emph{mode} by
#' iterated conditional modes (the exact Gaussian mean when
#' \code{family = gaussian()}), at fixed variance-component plug-ins.  No
#' sweeps run and no RNG is consumed, so the result is deterministic ---
#' useful while iterating on model specification.
#'
#' @inheritParams lmerb
#' @param family A \code{\link[stats]{family}} object describing the response
#'   distribution and link. Defaults to \code{gaussian()}.
#' @param dispersion_ranef Observation-level measurement dispersion, treated
#'   as known during sampling.  For families with a dispersion parameter
#'   (e.g. \code{gaussian()}): a positive scalar, a single pooled
#'   \code{dGamma()}, or (with \code{dispformula = ~<group_name>}) a named
#'   numeric vector of positive, fixed per-group values (names must match the
#'   random-effects grouping factor's levels exactly). A
#'   \code{dGamma_list(...)} is rejected with an error: drawing a separate
#'   random \eqn{\sigma^2_j} per group needs a two-block Gibbs sampler for
#'   which no convergence bound is available yet.  Must be \code{NULL} (default) for \code{poisson()} and
#'   \code{binomial()}.  For \code{Gamma()}: the fixed dispersion \eqn{\phi}
#'   as a single positive number, normally \code{ps$group.dispersion} from
#'   \code{\link{Prior_Setup_GLMM}} (the \code{glmmTMB} maximum-likelihood
#'   estimate).  Typically \code{Prior_Setup_GLMM(...)$group.dispersion}.
#'   Which shapes are accepted depends on \code{dispformula} (see below). The
#'   fixed numeric vector shape currently only takes effect for
#'   \code{family = gaussian()} (shared code path with \code{\link{lmerb}});
#'   for \code{Gamma()} only a single fixed value is supported.  Quasi
#'   families are not supported (\code{glmer()} does not fit them).
#' @param dispformula One-sided formula selecting the measurement-dispersion
#'   structure: \code{~1} (default, pooled) requires \code{dispersion_ranef}
#'   to be a fixed scalar, \code{NULL}, or a single (pooled) \code{dGamma()};
#'   \code{~<group_name>}, matching the random-effects grouping factor
#'   exactly, requires \code{dispersion_ranef} to be a named numeric vector,
#'   and errors for families without a dispersion parameter. Neither choice
#'   fits an extra reference model: with a fixed numeric vector the
#'   per-group dispersion is directly user-supplied, not a prior to
#'   calibrate. \code{glmer} is always
#'   the plain \code{\link[lme4]{glmer}} fit regardless of \code{dispformula}.
#' @param gap_tol Legacy mode--mean gap tolerance. When \code{tv_tol} is
#'   \code{NULL}, the number of pilot chains is derived as
#'   \code{ceiling((qnorm(0.975) / gap_tol)^2)} (default \code{gap_tol = 0.0196}
#'   gives \code{n_pilot = 10000}). When \code{tv_tol} is set (default),
#'   \code{n_pilot} is instead chosen by
#'   \code{two_block_optimize_pilot_cost()} in \pkg{glmbayesCore} to minimize total
#'   inner-sweep cost. Set \code{NULL} to skip the pilot unless \code{tv_tol}
#'   is set. Ignored for \code{gaussian()}.
#' @param tv_tol Total variation tolerance per stored draw, in (0, 1)
#'   (default \code{0.01}).  For \code{family = gaussian()} the joint
#'   posterior is exactly multivariate normal and the number of inner Gibbs
#'   sweeps per stored draw is calibrated exactly as in \code{\link{lmerb}}
#'   (Nygren 2020, Theorem 3).  For non-Gaussian families the same
#'   calibration is applied to the \emph{local-Gaussian approximation of the
#'   posterior at its mode}: per-observation likelihood precisions are
#'   evaluated at the ICM posterior mode
#'   (\code{two_block_mode_weights()} in \pkg{glmbayesCore}) and fed to
#'   \code{\link[glmbayesCore]{two_block_rate_from_pfamily_list}}.  The derived sweep count is
#'   then the \emph{minimum} number of iterations required to converge to
#'   that hypothetical multivariate normal approximation -- a lower bound
#'   for the true (non-normal) posterior, not a guarantee.
#' @param rwt Ridge weight in \code{(0, 1]}, default \code{0.01}. Passed to
#'   \code{\link{rglmerb}}. The value stored on the returned
#'   object is the weight used: for a non-Gaussian family it is raised above
#'   this value when \code{lambda*_ridge} at it exceeds \code{rwt_lambda_max},
#'   up to option \code{glmbayesCore.rwt_max} (default \code{0.5}). It sets
#'   the main-stage sweep count. The likelihood draw is unchanged.
#' @param rwt_lambda_max Cap on \code{lambda*_ridge} in \code{(0, 1)}.
#'   \code{NULL} (default) reads option \code{glmbayesCore.rwt_lambda_max}
#'   (default \code{0.99}). Setting the matching option to \code{NULL}
#'   turns the raise off. A number overrides the option for this call.
#'   \code{NA} keeps the supplied \code{rwt}. Ignored for a Gaussian family
#'   and when \code{simulate = FALSE}.
#' @param gradient,newton,mc_alpha,mc_target_pct Monte Carlo certificate
#'   for the non-Gaussian main-stage sweep count, passed to
#'   \code{\link{rglmerb}}. \code{gradient = TRUE} runs the
#'   possibly shorter count certified as \code{TV <= tv_tol} with
#'   confidence \code{1 - mc_alpha}; \code{newton = TRUE} (the default)
#'   implies it and first takes one Newton step from the joint posterior
#'   mode. With \code{gradient = FALSE} and \code{newton = FALSE} the count
#'   is the certified a priori bound, which is safe but can be long for
#'   large models. \code{mc_target_pct} (default \code{0.01}) plans the
#'   Monte Carlo size; \code{NULL} uses a fixed size. Ignored for
#'   \code{gaussian()} and when \code{simulate = FALSE}.
#' @param topup Logical (default \code{TRUE}). With \code{newton = TRUE},
#'   a non-Gaussian family and \code{dNormal} population priors, the main
#'   run is followed by the smallest further run, from the same certified
#'   start and sweep count, for which the ESS of the ridge importance
#'   weights of all draws reaches \code{n} with probability 0.95 (see
#'   \code{\link{glmerb_topup}}), and the two are pooled as by
#'   \code{\link{glmerb_combine}}, with the DIC computed from all draws.
#'   Skipped when the main run already reaches that ESS. \code{FALSE}
#'   returns the \code{n} main-run draws.
#' @param mode_gap_max Maximum per-coordinate mode--mean gap (in posterior
#'   standard deviation units) used to calibrate pilot inner sweeps
#'   (default \code{1.0}).  Applies only to non-Gaussian families
#'   when \code{gap_tol} is not \code{NULL}.  The pilot chains start at the ICM mode, which is at
#'   Mahalanobis distance \eqn{D_{\max} = \sqrt{p}\,\times\,\texttt{mode\_gap\_max}}
#'   from the posterior mean (assuming \code{mode_gap_max} SDs per coordinate
#'   across \eqn{p} fixed-effect dimensions).  The number of pilot sweeps is
#'   the smallest \eqn{l} satisfying
#'   \eqn{\mathrm{erf}_1(0.5\,\lambda^{*l}\,D_{\max}/\sqrt{2}) \le
#'   \texttt{tv\_tol}} (Nygren 2020, Theorem 3 mean-shift term), floored at
#'   \code{m_min}.  Set \code{mode_gap_max = NULL} to fall back to the
#'   Theorem~3 minimum sweep count.  Ignored for
#'   \code{family = gaussian()}.
#' @param weights Optional prior weights, as in \code{glmer()} and
#'   \code{glm()}: the number of trials for \code{binomial()} with a
#'   proportion response, likelihood weights for \code{poisson()}, and
#'   precision weights for \code{Gamma()} (observation \eqn{i} has shape
#'   \eqn{w_i/\phi}). Positive; a vector or a column of \code{data}. Used in
#'   every Block 1 likelihood and in the curvature behind the convergence
#'   certificates. For \code{gaussian()} see \code{\link{lmerb}}.
#' @param offset Optional offset on the linear-predictor scale (for example
#'   \code{log(exposure)} for \code{poisson()}), a vector or a column of
#'   \code{data}; \code{offset()} terms in the formula are also used.
#' @param weight_type How \code{weights} are read: \code{"precision"}
#'   (default, as in \code{glm()}) or \code{"frequency"} (observation
#'   \eqn{i} counts as \eqn{w_i} identical rows). For \code{binomial()} and
#'   \code{poisson()} the two give the same likelihood. For \code{Gamma()}
#'   the coefficient posterior at a given \eqn{\phi} is the same too; the
#'   type changes the \code{glmmTMB} reference \eqn{\phi} (build the prior
#'   with \code{Prior_Setup_GLMM(..., weight_type = )} using the same value)
#'   and the DIC. Passed to \code{\link[glmbayesCore]{model_setup}}.
#' @param REML Logical (default \code{TRUE}). For \code{family = gaussian()}
#'   (identity link), whether the reference fits estimate the variance
#'   components by REML rather than maximum likelihood: the
#'   \code{\link[lme4]{lmer}} reference fit and, with a per-group
#'   \code{dispformula}, the \code{glmmTMB} dispersion fit. As in
#'   \code{\link{lmerb}}. Other families always use maximum likelihood
#'   (\code{glmer} and \code{glmmTMB} have no REML criterion for them).
#'   Affects only the reference fits and what is calibrated from them.
#' @param control Optional \code{\link[lme4]{glmerControl}} settings passed to
#'   the reference \code{\link[lme4]{glmer}} fit. Defaults to \code{NULL}
#'   (lme4 defaults). When \code{family = gaussian()}, lme4's \code{glmer}
#'   shortcut to \code{lmer} does not accept an explicit \code{glmerControl};
#'   leave \code{control = NULL} or pass \code{\link[lme4]{lmerControl}}.
#' @param progbar Logical. When \code{TRUE}, show text progress bars during
#'   pilot and main replicate sampling inside \code{\link{rglmerb}}. Default
#'   \code{FALSE}.
#' @param sim_method Sampling engine: \code{"DEFAULT"} or
#'   \code{"TWO_BLOCK_GIBBS"}. Only changes behavior for
#'   \code{family = gaussian()} with fixed \code{dispersion_ranef} (a scalar
#'   or a named per-group vector) \strong{and} all-\code{dNormal()}
#'   \code{pfamily_list} components (known variance components) -- see
#'   \code{\link{lmerb}}'s \code{sim_method} for details. Non-Gaussian
#'   families and sampled residual dispersion use the two-block Gibbs
#'   engine, so both values behave identically there.
#' @return Object of class \code{"glmerb"}: same \code{fixef.*} structure as
#'   \code{"lmerb"}, including \code{sigma2} and \code{sigma2.mean} for
#'   \code{family = gaussian()} (see \code{\link{lmerb}}) and, for a
#'   Gaussian model with common effects, \code{commonef},
#'   \code{commonef.mode} and \code{commonef.means}, with additional
#'   \code{family}, \code{glmer} (reference
#'   \code{\link[lme4]{glmer}} fit, always the plain pooled-dispersion fit
#'   regardless of \code{dispformula}), \code{glmmTMB} (the
#'   \code{\link[glmmTMB]{glmmTMB}} reference fit, used as the reference by
#'   \code{print()}, \code{summary()} and \code{fixef(type = "mer")};
#'   \code{NULL} only if that fit failed, in which case \code{glmer} is the
#'   reference),
#'   \code{dispformula} (as supplied),
#'   \code{dispersion_fit} (\code{NULL} unless \code{dispformula} requests
#'   per-group dispersion, in which case the diagnostic-only
#'   \code{\link[glmmTMB]{glmmTMB}} fit), \code{fixef.init} (main-chain start from
#'   pilot colMeans when a pilot runs; \code{NULL} when no pilot runs),
#'   \code{pilot_chisq} (Hotelling chi-squared test of
#'   pilot mean vs ICM mode), \code{gap_tol}, \code{mode_gap_max}, and
#'   \code{rwt} (the ridge weight used, which for a non-Gaussian family is
#'   the supplied weight raised when \code{lambda*_ridge} would exceed
#'   \code{rwt_lambda_max}; it sets the main-stage sweep count
#'   and is not applied to the likelihood), \code{rwt_requested} (the weight
#'   supplied to the call), \code{ridge_weights} (importance weights from
#'   the ridged draws to the \code{rwt = 0} posterior, one per draw, with
#'   the gap \code{h}, raw and normalized weights, Pareto-smoothed
#'   \code{psis_log_weights} and the \code{tv}, \code{ess} and \code{k_hat}
#'   diagnostics; \code{NULL} when no ridge term is used; see
#'   \code{\link{rglmerb}}), \code{gradient}, \code{newton},
#'   \code{mc_alpha} and \code{mc_target_pct} (the Monte Carlo certificate
#'   arguments as used; \code{gradient} is \code{TRUE} when \code{newton}
#'   is). When a top-up ran (see \code{topup}), the draws, means,
#'   \code{ridge_weights} and DIC cover the pooled draws and
#'   \code{convergence$topup} records \code{n_main}, \code{n_topup},
#'   \code{target_ess}, \code{prob}, \code{ess_main} and \code{ess_pooled}.
#'   For a non-Gaussian family with draws,
#'   also \code{Dbar}, \code{Dthetabar}, \code{pD} and \code{DIC}: the DIC of
#'   the joint posterior, with deviance \eqn{-2 \log p(y \mid b)} (the
#'   likelihood depends on the population effects and variances only through
#'   the group effects \eqn{b}). \code{Dbar} is its mean over the draws,
#'   \code{Dthetabar} its value at the posterior means of \eqn{b},
#'   \code{pD = Dbar - Dthetabar} and \code{DIC = pD + Dbar}, as for
#'   \code{\link{glmb}}. When \code{ridge_weights} is present the
#'   mean and the posterior means are importance-weighted with the
#'   Pareto-smoothed weights, so the DIC targets the \code{rwt = 0}
#'   posterior rather than the ridged draws; otherwise they are plain
#'   averages over the draws. \code{summary(fit, ridge_weights = "none")}
#'   reports the unweighted DIC of the ridged draws. Compare DIC only across
#'   fits to the same response.
#' @references
#' \insertRef{Bates2015}{lmebayes}
#'
#' \insertRef{Nygren2006}{lmebayes}
#'
#' \insertRef{Nygren2026}{lmebayes}
#'
#' \insertRef{Nygren2020}{lmebayes}
#'
#' \insertRef{JonesHobert2001}{lmebayes}
#'
#' \insertRef{VehtariEtAl2024}{lmebayes}
#'
#' @seealso
#'   Setup: \code{\link{model_setup}}, \code{\link{Prior_Setup_GLMM}}.
#'   Methods: \code{\link{summary.lmerb}}, \code{\link{fixef.lmerb}},
#'   \code{\link{ranef.lmerb}}, \code{\link{coef.lmerb}}, \code{\link{print_groupef}}.
#'   More draws: \code{\link{glmerb_topup}}, \code{\link{glmerb_combine}}.
#'   Convergence: \code{\link{plot_mean_convergence}}, \code{\link{plot_var_convergence}}.
#'   Related fitters: \code{\link{rglmerb}} (matrix interface), \code{\link{lmerb}}
#'   (Gaussian), \code{\link{glmb}} (no random effects).
#'
#'   Demos: \code{demo("Ex_14_glmerb_airbnb_small", package = "lmebayes")} (full
#'   sampling workflow), \code{demo("Ex_25_glmerb_convergence_plots", package = "lmebayes")},
#'   \code{demo("Ex_26_glmerb_topup_combine", package = "lmebayes")}.
#' @param digits Number of significant digits to use when printing.
#' @example inst/examples/Ex_glmerb.R
#' @title Fitting Bayesian generalized linear mixed-effects models
#' @family modelfuns
#' @aliases glmerb print.glmerb
#' @export
glmerb <- function(
    formula,
    data = NULL,
    family = gaussian(),
    pfamily_list,
    dispersion_ranef = NULL,
    dispformula = ~1,
    n = 1000L,
    gap_tol = 0.0196,
    mode_gap_max = 1.0,
    tv_tol = 0.01,
    rwt = 0.01,
    rwt_lambda_max = NULL,
    simulate = TRUE,
    REML = TRUE,
    control = NULL,
    start = NULL,
    verbose = 0L,
    subset,
    weights,
    na.action,
    offset,
    contrasts = NULL,
    devFunOnly = FALSE,
    fixef = NULL,
    progbar = FALSE,
    sim_method = "DEFAULT",
    gradient = TRUE,
    newton = TRUE,
    mc_alpha = 0.05,
    mc_target_pct = 0.01,
    topup = TRUE,
    weight_type = "precision",
    ...
) {
  cl <- match.call()
  if (missing(formula) || !inherits(formula, "formula")) {
    stop("'formula' must be a formula.", call. = FALSE)
  }
  if (is.null(data) || !is.data.frame(data)) {
    stop("'data' must be a data frame.", call. = FALSE)
  }
  ## As in lmer() / glmer(): subset, weights and offset are looked up in
  ## 'data' first, then in the caller's environment, and passed on as values.
  if (!missing(subset)) {
    subset <- glmbayesCore:::.lmebayes_eval_frame_arg(cl$subset, data, parent.frame())
  }
  if (!missing(weights)) {
    weights <- glmbayesCore:::.lmebayes_eval_frame_arg(cl$weights, data, parent.frame())
  }
  if (!missing(offset)) {
    offset <- glmbayesCore:::.lmebayes_eval_frame_arg(cl$offset, data, parent.frame())
  }
  if (missing(family) || is.null(family)) {
    family <- gaussian()
  }
  if (!inherits(family, "family")) {
    stop("'family' must be a family object.", call. = FALSE)
  }
  if (missing(pfamily_list) || is.null(pfamily_list)) {
    stop(
      "'pfamily_list' is required. Build it with ",
      "pfamily_list(Prior_Setup_GLMM(...)) and pass the result to glmerb().",
      call. = FALSE
    )
  }
  .lmebayes_require_dnormal(pfamily_list, "glmerb")

  if (length(n) > 1L) n <- length(n)
  n <- as.integer(n[1L])
  if (n < 1L) {
    stop("'n' must be at least 1.", call. = FALSE)
  }
  if (!is.null(mode_gap_max)) {
    if (!is.numeric(mode_gap_max) || length(mode_gap_max) != 1L ||
        !is.finite(mode_gap_max) || mode_gap_max <= 0) {
      stop("'mode_gap_max' must be NULL or a single positive finite number.",
           call. = FALSE)
    }
  }
  if (!is.numeric(tv_tol) || length(tv_tol) != 1L ||
      !is.finite(tv_tol) || tv_tol <= 0 || tv_tol >= 1) {
    stop("'tv_tol' must be a single value in (0, 1).", call. = FALSE)
  }
  sim_method <- glmbayesCore:::.rLMM_validate_sim_method(sim_method, fn_name = "glmerb")
  setup_args <- list(
    formula = formula,
    data = data,
    family = family,
    fit_mer = FALSE,
    weight_type = weight_type
  )
  ## Observation-level arguments, shared by the design and the glmer /
  ## glmmTMB reference fits below, so all of them use the same rows,
  ## weights, offset and contrasts (as in lmerb()). They used to reach only
  ## the reference fits, so the design, and the gate below, never saw them.
  mer_optional_args <- glmbayesCore:::.lmebayes_mer_optional_args(
    start = start,
    subset = subset,
    weights = weights,
    na.action = na.action,
    offset = offset,
    contrasts = contrasts
  )
  setup_args <- c(
    setup_args,
    mer_optional_args[setdiff(names(mer_optional_args), "start")]
  )

  design <- do.call(model_setup, c(setup_args, list(...)))
  if (!inherits(design, "model_setup")) {
    stop("model_setup() must return a model_setup object.", call. = FALSE)
  }
  ## Prior weights and an offset (binomial trials, exposures, Gamma
  ## likelihood weights; read as in glm()) are used by the non-Gaussian
  ## samplers on every route. For family = gaussian() rglmerb() applies
  ## lmerb()'s route-specific check.

  ## Dispersion mode only (for dispformula / glmmTMB). Full prior unpacking
  ## lives inside rglmerb().
  gd <- glmbayesCore:::.lmebayes_dispprior_list_as_group_dispersion(
    dispersion_ranef
  )
  disp_mode <- glmbayesCore:::.lmebayes_resolve_group_dispersion(
    group.dispersion = gd,
    family           = family,
    design           = design,
    fn_name          = "glmerb"
  )$mode

  dispformula_kind <- .lmebayes_validate_dispformula(
    dispformula = dispformula,
    group_name  = design$group_name,
    family      = family,
    disp_mode   = disp_mode
  )

  dispersion_fit <- NULL
  if (identical(disp_mode, "gamma_list")) {
    ## dGamma_list(Prior_Setup_GLMM(..., dispformula = dispformula))
    ## already carries its glmmTMB reference fit forward as an attribute;
    ## reuse it instead of re-fitting glmmTMB here. A "fixed_vector"
    ## dispersion_ranef is a directly user-supplied constant, not a prior to
    ## calibrate, so it never needs a glmmTMB reference fit.
    dispersion_fit <- attr(dispersion_ranef, "group.dispersion.fit")
    if (is.null(dispersion_fit)) {
      dispersion_fit <- .lmebayes_fit_glmmtmb_dispersion(
        formula           = formula,
        data              = data,
        family            = family,
        dispformula       = dispformula,
        REML              = REML,
        mer_optional_args = mer_optional_args,
        weight_type       = glmbayesCore:::.lmebayes_design_weight_type(design)
      )
    }
  }

  glmer_args <- c(
    list(
      formula = formula,
      data = data,
      family = family,
      verbose = verbose
    ),
    if (!is.null(control)) list(control = control),
    mer_optional_args,
    list(...)
  )
  ## Same handling as the reference fit in glmbayesCore::model_setup(): a fit
  ## that ends with a convergence warning is refitted once from its own
  ## estimates, and lme4's warning is shown only if the restart fails too.
  glmer_once <- function(start_override = NULL) {
    a <- glmer_args
    if (!is.null(start_override)) {
      a$start <- start_override
      ## glmer's default optimizer ends with Nelder-Mead, which tends to stop
      ## short again; restart with bobyqa unless the user chose the control.
      if (is.null(control) && !identical(family$family, "gaussian")) {
        a$control <- lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
      }
    }
    ## lme4 deprecates glmer(family = gaussian()) with the identity link as a
    ## shortcut to lmer(): call lmer() directly, with the same arguments
    ## (lme4's shortcut drops 'family' and calls lmer() the same way).
    if (identical(family$family, "gaussian") && identical(family$link, "identity")) {
      a$family <- NULL
      a$REML <- REML
      return(do.call(lme4::lmer, a))
    }
    do.call(lme4::glmer, a)
  }
  conv_warnings <- character()
  glmer_fit <- withCallingHandlers(
    glmer_once(),
    warning = function(w) {
      if (grepl("converge", conditionMessage(w), ignore.case = TRUE)) {
        conv_warnings <<- c(conv_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    }
  )
  glmer_fit <- glmbayesCore:::.lmebayes_mer_restart_if_unconverged(
    glmer_fit, glmer_once, label = "glmer reference fit"
  )
  glmer_unconverged <- length(conv_warnings) > 0L &&
    is.null(attr(glmer_fit, "lmebayes_restart"))

  ## glmmTMB reference fit (binomial, poisson, Gamma), as in
  ## glmbayesCore::Prior_Setup_GLMM(): the same fit as glmer for canonical
  ## links, a better-converged one for probit/cloglog, and for Gamma a
  ## maximum-likelihood dispersion used consistently (glmer's moment-type
  ## value is not used in its own conditional modes).  Stored as
  ## fit$glmmTMB, which print(), summary(), fixef(type = "mer") and the
  ## comparison helpers use as the reference when present (fit$glmer is kept
  ## for comparison).
  glmmTMB_fit <- NULL
  tmb_clean   <- FALSE
  if (family$family %in% glmbayesCore:::.lmebayes_glmmtmb_reference_families()) {
    ## Same rows, weights and offset as the design and the glmer fit
    ## ('subset' used to be dropped here, so with a subset the glmmTMB
    ## reference was fitted to all rows). lme4's 'start' does not apply to
    ## glmmTMB.
    tmb_args <- mer_optional_args[setdiff(names(mer_optional_args), "start")]
    glmmTMB_fit <- tryCatch(
      do.call(
        glmbayesCore:::.lmebayes_fit_glmmtmb_reference,
        c(list(formula = formula, data = data, family = family,
               dispformula = ~1, REML = FALSE,
               ## glmmTMB's own weights are frequency weights; under the
               ## default precision weights the helper rewrites them (Gamma).
               weight_type = glmbayesCore:::.lmebayes_design_weight_type(design)),
          tmb_args)
      ),
      error = function(e) {
        warning("glmmTMB reference fit failed (", conditionMessage(e),
                "); the glmer fit is used as the reference.", call. = FALSE)
        NULL
      }
    )
    if (!is.null(glmmTMB_fit)) {
      tmb_issues <- glmbayesCore:::.lmebayes_glmmtmb_convergence_issues(
        glmmTMB_fit, "glmmTMB reference fit"
      )
      if (length(tmb_issues)) {
        warning(paste(tmb_issues, collapse = "; "), call. = FALSE)
      } else {
        tmb_clean <- TRUE
      }
    }
  }

  ## glmer's own convergence warnings (after the restart): only a message
  ## when a clean glmmTMB fit is the reference, a warning otherwise.
  if (glmer_unconverged) {
    if (tmb_clean) {
      message(
        "The glmer comparison fit (fit$glmer) did not converge cleanly (",
        paste(unique(conv_warnings), collapse = "; "),
        "); the glmmTMB reference fit (fit$glmmTMB) is used.",
        appendLF = TRUE
      )
    } else {
      for (msg in unique(conv_warnings)) warning(msg, call. = FALSE)
    }
  }

  sampler_args <- list(
    n              = n,
    design         = design,
    pfamily_list   = pfamily_list,
    family         = family,
    dispprior_list = dispersion_ranef,
    gap_tol        = gap_tol,
    tv_tol         = tv_tol,
    rwt            = rwt,
    rwt_lambda_max = rwt_lambda_max,
    mode_gap_max   = mode_gap_max,
    collect_block1 = TRUE,
    verbose        = TRUE,
    progbar        = progbar,
    sim_method     = sim_method,
    simulate       = simulate,
    mc_alpha       = mc_alpha,
    mc_target_pct  = mc_target_pct,
    topup          = topup
  )
  ## rglmerb() treats unsupplied gradient/newton as defaults (no "ignored"
  ## messages, off for estimated variance components).
  if (!missing(gradient)) sampler_args$gradient <- gradient
  if (!missing(newton)) sampler_args$newton <- newton
  sampler <- do.call(rglmerb, sampler_args)

  .glmerb_build_fit(
    cl             = cl,
    formula        = formula,
    family         = family,
    glmer_fit      = glmer_fit,
    glmmTMB_fit    = glmmTMB_fit,
    dispformula    = dispformula,
    dispersion_fit = dispersion_fit,
    design         = design,
    sampler        = sampler,
    gap_tol        = gap_tol,
    mode_gap_max   = mode_gap_max,
    simulate       = simulate
  )
}

#' Assemble a glmerb fit from the rglmerb sampler output
#'
#' Shared by \code{glmerb()} and \code{glmerb_topup()}; also stores the
#' importance-weighted DIC of the draws.
#' @return Object of class \code{"glmerb"}.
#' @keywords internal
#' @noRd
.glmerb_build_fit <- function(cl, formula, family, glmer_fit, dispformula,
                              dispersion_fit, design, sampler, gap_tol,
                              mode_gap_max, simulate, glmmTMB_fit = NULL) {
  prior <- sampler$prior
  run_pilot <- !is.null(sampler$pilot$n) && sampler$pilot$n > 0L

  out <- list(
    call                  = cl,
    formula               = formula,
    family                = family,
    glmer                 = glmer_fit,
    glmmTMB               = glmmTMB_fit,
    dispformula           = dispformula,
    dispersion_fit        = dispersion_fit,
    prior                 = prior,
    model_setup           = design,
    popef.mode            = sampler$popef.mode,
    popef.init            = if (!isTRUE(simulate) || run_pilot) {
      sampler$popef.init
    } else {
      NULL
    },
    groupef.mode          = sampler$groupef.mode,
    popef.means           = sampler$popef.means,
    popef                 = sampler$popef,
    ## Common effects (Gaussian; design$X_common): draws, exact posterior
    ## mean and draw mean. [[ ]]: $ would partial-match commonef.mode.
    commonef              = sampler[["commonef"]],
    commonef.mode         = sampler$commonef.mode,
    commonef.means        = sampler$commonef.means,
    groupef               = sampler$groupef,
    popef.dispersion      = sampler$popef.dispersion,
    popef.dispersion.mean = sampler$popef.dispersion.mean,
    popef.iters           = sampler$popef.iters,
    popef.iters.mean      = sampler$popef.iters.mean,
    groupef.iters         = sampler$groupef.iters,
    groupef.iters.mean    = sampler$groupef.iters.mean,
    group.dispersion      = sampler$group.dispersion,
    group.dispersion.mean = sampler$group.dispersion.mean,
    group.dispersion.iters = sampler$group.dispersion.iters,
    group.dispersion.iters.mean = sampler$group.dispersion.iters.mean,
    draw_engine           = if (!is.null(sampler$convergence_info)) {
      sampler$convergence_info$draw_engine
    } else {
      NULL
    },
    sim_method_used       = if (!is.null(sampler$convergence_info)) {
      sampler$convergence_info$sim_method_used
    } else {
      NULL
    },
    m_convergence         = sampler$m_convergence,
    pilot                 = sampler$pilot,
    gap_tol               = gap_tol,
    mode_gap_max          = mode_gap_max,
    rwt                   = sampler$rwt,
    rwt_requested         = sampler$rwt_requested,
    ridge_weights         = sampler$ridge_weights,
    gradient              = sampler$gradient,
    newton                = sampler$newton,
    mc_alpha              = sampler$mc_alpha,
    mc_target_pct         = sampler$mc_target_pct,
    convergence           = sampler$convergence,
    sweep_history         = list(
      pilot = if (run_pilot) sampler$pilot$draws$sweep_history else NULL,
      main  = sampler$sweep_history
    )
  )
  if (!isTRUE(simulate)) {
    out$joint_mode <- sampler$joint_mode
    out$tau2.mode <- sampler$tau2.mode
    out$group.dispersion.mode <- sampler$group.dispersion.mode
  }
  rw  <- glmbayesCore:::.lmebayes_resolve_ridge_weights(out, "psis")
  dic <- .glmerb_dic(out, w = rw$w)
  if (!is.null(dic)) {
    out[names(dic)] <- dic
  }
  structure(out, class = c("glmerb", "list"))
}

#' DIC from the joint posterior draws of a glmerb fit
#'
#' The likelihood depends on the population effects and variances only
#' through the group effects, so the deviance is \code{2 * f1} summed over
#' groups, with \code{f1} the family negative log-likelihood from
#' \code{glmbfamfunc}. \code{Dbar} averages it over each group's draws and
#' \code{Dthetabar} evaluates it at each group's posterior mean, as in
#' \code{DIC_Info}. \code{f1} is called with \code{b = 1} on the stacked
#' linear predictor, since a matrix \code{b} is not aligned with \code{y}.
#' With importance weights \code{w} (one per draw, summing to one), \code{Dbar}
#' is the weighted mean of the per-draw deviance and \code{Dthetabar} uses the
#' weighted group means.
#' @param fit A \code{glmerb} output list (class not required).
#' @param w Optional normalized importance weights, indexed by \code{draw}.
#' @return \code{list(pD, Dbar, Dthetabar, DIC)}, or \code{NULL} without
#'   draws or for \code{family = gaussian()}.
#' @keywords internal
#' @noRd
.glmerb_dic <- function(fit, w = NULL) {
  draws <- fit$groupef
  if (is.null(draws) || identical(fit$family$family, "gaussian")) {
    return(NULL)
  }
  design <- fit$model_setup
  re_names <- design$groupef.names
  grp_col <- design$group_name
  D <- as.matrix(design$D)[, re_names, drop = FALSE]
  y <- as.numeric(design$y)
  n_obs <- length(y)
  alpha <- if (is.null(design$offset)) numeric(n_obs) else as.numeric(design$offset)
  wt <- if (is.null(design$weights)) rep(1, n_obs) else as.numeric(design$weights)
  if (identical(fit$family$family, "Gamma")) {
    disp <- fit$prior$group.dispersion
    if (is.null(disp)) disp <- 1
    if (length(disp) != 1L) {
      stop("DIC for Gamma needs a single fixed groups dispersion.", call. = FALSE)
    }
    wt <- wt / as.numeric(disp)
  }
  f1 <- glmbayesCore::glmbfamfunc(fit$family)$f1
  g_obs <- as.character(design$group)
  g_draw <- as.character(draws[[grp_col]])
  Dbar <- 0
  Dthetabar <- 0
  for (lev in unique(g_obs)) {
    r <- which(g_obs == lev)
    B <- t(as.matrix(draws[g_draw == lev, re_names, drop = FALSE]))
    m <- ncol(B)
    if (m == 0L) {
      stop("No draws for group '", lev, "'.", call. = FALSE)
    }
    Dr <- D[r, , drop = FALSE]
    eta <- Dr %*% B
    if (is.null(w)) {
      Dbar <- Dbar + 2 * f1(b = 1, y = rep(y[r], m), x = matrix(as.vector(eta)),
                            alpha = rep(alpha[r], m), wt = rep(wt[r], m)) / m
      eta_bar <- Dr %*% rowMeans(B)
    } else {
      wg <- w[as.integer(draws$draw[g_draw == lev])]
      dev_i <- vapply(seq_len(m), function(i) {
        2 * f1(b = 1, y = y[r], x = eta[, i, drop = FALSE],
               alpha = alpha[r], wt = wt[r])
      }, numeric(1))
      Dbar <- Dbar + sum(wg * dev_i)
      eta_bar <- Dr %*% (B %*% wg)
    }
    Dthetabar <- Dthetabar + 2 * f1(b = 1, y = y[r], x = eta_bar,
                                    alpha = alpha[r], wt = wt[r])
  }
  ## Frequency weights (Gamma): each observation counts w_i times in the
  ## log-likelihood. The difference from the precision form above is a
  ## function of (w, phi, y) only, so with a fixed phi it is one constant on
  ## the full data: it shifts Dbar and Dthetabar alike and leaves pD as is.
  ## Binomial and Poisson likelihoods are the same under both types.
  if (identical(glmbayesCore:::.lmebayes_design_weight_type(design), "frequency")) {
    corr <- glmbayesCore:::.glmbayes_frequency_ll_correction(fit$family)
    if (!is.null(corr)) {
      w_obs <- if (is.null(design$weights)) rep(1, n_obs) else as.numeric(design$weights)
      phi <- if (identical(fit$family$family, "Gamma")) as.numeric(fit$prior$group.dispersion) else 1
      shift <- 2 * corr(y, w_obs, rep(phi, n_obs))
      Dbar <- Dbar + shift
      Dthetabar <- Dthetabar + shift
    }
  }
  pD <- Dbar - Dthetabar
  list(pD = pD, Dbar = Dbar, Dthetabar = Dthetabar, DIC = pD + Dbar)
}

#' @rdname glmerb
#' @method extractAIC glmerb
#' @param fit A \code{glmerb} object.
#' @return For \code{extractAIC.glmerb()} (and \code{extractDIC()}): named
#'   numeric vector \code{c(pD, DIC)} as stored on the fit (importance-weighted
#'   to the \code{rwt = 0} posterior when \code{ridge_weights} is present), or
#'   \code{NULL} when the fit has no DIC (\code{simulate = FALSE} or
#'   \code{family = gaussian()}).
#' @importFrom stats extractAIC
#' @export
extractAIC.glmerb <- function(fit, ...) {
  c(pD = fit$pD, DIC = fit$DIC)
}

#' Print posterior estimates by RE component for a glmerb / lmerb fit
#'
#' Displays a side-by-side table of the lmer/glmer MLE reference, posterior
#' mode or ICM mean (\code{fixef.mode}), and posterior mean (\code{fixef.means})
#' for every (RE-component, parameter) pair.  When \code{x} is a bare
#' \code{fixef.means} list rather than a full fit object, only the posterior
#' mean column is shown.
#'
#' For \code{lmerb} objects the reference column is labelled \code{"lmer"} and
#' the \code{fixef.mode} column is labelled \code{"ICM.mean"} (the Gaussian
#' posterior mean and mode coincide exactly).  For \code{glmerb} objects the
#' reference column is labelled \code{"glmer"} and the \code{fixef.mode} column
#' is labelled \code{"post.mode"}.
#'
#' @param x A \code{glmerb} or \code{lmerb} object, or a bare \code{fixef.means}
#'   list.
#' @param digits Number of decimal places for numeric columns.
#' @param ... Ignored.
#' @return \code{x} invisibly.
#' @keywords internal
print_coef_means <- function(x, digits = 4L, ...) {
  is_fit    <- inherits(x, c("glmerb", "lmerb"))
  is_lmerb  <- inherits(x, "lmerb")
  cm        <- if (is_fit) .lmerb_popef_means(x) else x
  if (is.null(cm)) {
    cat("popef.means: NULL (simulation not yet run)\n")
    return(invisible(x))
  }

  rows <- do.call(rbind, lapply(names(cm), function(k) {
    v <- cm[[k]]
    data.frame(component = k, parameter = names(v),
               post_mean = unname(v), stringsAsFactors = FALSE)
  }))

  # Reference MLE column: glmer for glmerb, lmer for lmerb.
  ## Reference fit: glmmTMB for Gamma models (see glmerb()), else lmer/glmer.
  mer_fit   <- if (is_fit) .lmerb_reference_fit(x) else NULL
  has_mer   <- !is.null(mer_fit)
  mer_label <- if (is_fit) .lmerb_reference_label(x) else "glmer"

  if (has_mer) {
    mer_v <- glmbayesCore:::.lmebayes_reference_fixef(mer_fit)
    # Map (component, parameter) -> fixef name using the same convention as
    # fe_name_for() in Prior_Setup_GLMM:
    #   (Intercept) component, col X  -> fixef["X"]
    #   component K, (Intercept) col  -> fixef["K"]
    #   component K, col X            -> fixef["X:K"] or fixef["K:X"]
    rows[[mer_label]] <- mapply(function(k, col) {
      nm <- if (k == "(Intercept)") {
        col
      } else if (col == "(Intercept)") {
        k
      } else {
        cand <- c(paste0(col, ":", k), paste0(k, ":", col))
        hit  <- cand[cand %in% names(mer_v)]
        if (length(hit)) hit[1L] else NA_character_
      }
      if (!is.na(nm) && nm %in% names(mer_v)) unname(mer_v[nm]) else NA_real_
    }, rows$component, rows$parameter)
  }

  # fixef.mode column: "ICM.mean" for lmerb (exact posterior mean), "post.mode"
  # for glmerb (posterior mode from ICM optimisation).
  popef_mode <- if (is_fit) .lmerb_popef_mode(x) else NULL
  has_mode   <- !is.null(popef_mode)
  mode_label <- if (is_lmerb) "ICM.mean" else "post.mode"
  if (has_mode) {
    rows[[mode_label]] <- unlist(lapply(names(popef_mode), function(k) {
      unname(popef_mode[[k]])
    }))
  }

  w_c <- max(nchar(rows$component), nchar("RE component"))
  w_p <- max(nchar(rows$parameter),  nchar("parameter"))
  w_v <- digits + 4L

  cols <- character(0)
  if (has_mer)  cols <- c(cols, mer_label)
  if (has_mode) cols <- c(cols, mode_label)
  cols <- c(cols, "post.mean")
  n_val <- length(cols)

  # Pre-format numeric values so the outer sprintf only ever sees %s.
  num_fmt <- sprintf("%%%d.%df", w_v, digits)   # e.g. "%8.4f"
  val_hdr <- paste(formatC(cols, width = w_v, flag = " "), collapse = "  ")
  val_sep <- paste(rep(strrep("-", w_v), n_val), collapse = "  ")

  cat(sprintf("  %-*s  %-*s  %s\n", w_c, "RE component", w_p, "parameter", val_hdr))
  cat(sprintf("  %-*s  %-*s  %s\n", w_c, strrep("-", w_c), w_p, strrep("-", w_p), val_sep))
  for (i in seq_len(nrow(rows))) {
    vals <- character(0L)
    if (has_mer)  vals <- c(vals, sprintf(num_fmt, rows[[mer_label]][i]))
    if (has_mode) vals <- c(vals, sprintf(num_fmt, rows[[mode_label]][i]))
    vals <- c(vals, sprintf(num_fmt, rows$post_mean[i]))
    cat(sprintf("  %-*s  %-*s  %s\n",
                w_c, rows$component[i],
                w_p, rows$parameter[i],
                paste(vals, collapse = "  ")))
  }
  invisible(x)
}

#' @rdname glmerb
#' @method print glmerb
#' @param x Object of class \code{"glmerb"}.
#' @param sweep_history If \code{TRUE}, print stored Block~2 sweep history
#'   (see \code{$sweep_history}) after the usual summary.
#' @param sweep_history_stage Which stage to print when \code{sweep_history =
#'   TRUE}: \code{"main"}, \code{"pilot"}, or \code{"both"}.
#' @param max_sweeps Passed to \code{print()} on sweep-history objects; limits
#'   how many inner sweeps are shown.
#' @export
print.glmerb <- function(
    x,
    digits = max(3L, getOption("digits") - 3L),
    sweep_history = FALSE,
    sweep_history_stage = c("main", "pilot", "both"),
    max_sweeps = Inf,
    ...
) {

  re_names <- x$model_setup$groupef.names
  grp      <- x$model_setup$group_name
  n_obs    <- length(x$model_setup$y)
  n_grp    <- nlevels(x$model_setup$group)
  popef_draws <- if (!is.null(x$popef)) x$popef else x$fixef
  popef_mode  <- .lmerb_popef_mode(x)
  popef_means <- .lmerb_popef_means(x)
  simulated <- !is.null(.lmerb_groupef_draws(x))
  fam      <- if (!is.null(x$family)) x$family$family else "gaussian"

  cat("Call:\n  ")
  cat(paste(deparse(x$call), sep = "\n", collapse = "\n"))
  cat("\n\n")

  if (simulated) {
    n_draws <- nrow(popef_draws[[re_names[1L]]])
    cat(sprintf(
      "Bayesian generalized linear mixed model  [%s; %d draws, %s]\n",
      fam, n_draws, .lmerb_engine_label(x$sim_method_used)))
  } else {
    cat(sprintf(
      "Bayesian generalized linear mixed model  [%s; ICM only]\n", fam))
  }
  cat("Formula:", deparse1(x$formula), "\n\n")

  any_non_normal <- isTRUE(x$any_non_normal) || isTRUE(x$prior$any_non_normal)
  ref_fit   <- .lmerb_reference_fit(x)
  ref_label <- .lmerb_reference_label(x)
  if (any_non_normal) {
    cat(sprintf("Random effects (%s reference; tau^2 sampled for non-dNormal components):\n",
                ref_label))
  } else {
    cat(sprintf("Random effects (%s reference fit; tau^2 used: see Block 2 dispersion table):\n",
                ref_label))
  }
  print(VarCorr(ref_fit), comp = "Std.Dev.", digits = digits)
  cat(sprintf("Number of obs: %d,  groups: %s, %d\n\n", n_obs, grp, n_grp))
  disp_mean <- if (!is.null(x$popef.dispersion.mean)) {
    x$popef.dispersion.mean
  } else {
    x$fixef.dispersion.mean
  }
  if (any_non_normal && !is.null(disp_mean)) {
    cat("Posterior mean tau^2_k: ",
        paste(sprintf("%s = %.4g", names(disp_mean), disp_mean),
              collapse = ", "),
        "\n\n", sep = "")
  }

  mode_col <- if (any_non_normal) {
    cat("--- Block 2 hyperparameters (gamma at lmer tau^2 plug-in; MCMC means when simulated) ---\n\n")
    "gamma @ lmer tau2"
  } else if (identical(fam, "gaussian")) {
    cat("--- Posterior means (ICM exact, under fixed variance components) ---\n\n")
    "popef.mode"
  } else {
    cat("--- Block 2 hyperparameters (ICM posterior mode; MCMC means when simulated) ---\n\n")
    "ICM mode"
  }

  rows <- do.call(rbind, lapply(re_names, function(k) {
    nms <- names(popef_mode[[k]])
    data.frame(
      re  = k,
      par = nms,
      mode = unname(popef_mode[[k]]),
      stringsAsFactors = FALSE
    )
  }))
  ## Common effects (Gaussian; same for every group) as component "(common)".
  ce_par <- names(x$commonef.mode)
  if (length(ce_par)) {
    rows <- rbind(rows, data.frame(
      re   = "(common)",
      par  = ce_par,
      mode = unname(x$commonef.mode),
      stringsAsFactors = FALSE
    ))
  }

  w_re  <- max(nchar(rows$re),  nchar("RE component"))
  w_par <- max(nchar(rows$par), nchar("parameter"))

  if (!simulated) {
    cat(sprintf("  %-*s  %-*s  %12s\n",
                w_re, "RE component", w_par, "parameter", mode_col))
    cat(sprintf("  %s  %s  %s\n",
                strrep("-", w_re), strrep("-", w_par), strrep("-", 12L)))
    for (i in seq_len(nrow(rows))) {
      cat(sprintf("  %-*s  %-*s  %12.*f\n",
                  w_re, rows$re[i], w_par, rows$par[i],
                  digits, rows$mode[i]))
    }
    cat("\n")
  } else {
    rows$means <- c(
      unlist(lapply(re_names, function(k) unname(popef_means[[k]]))),
      if (length(ce_par)) unname(x$commonef.means[ce_par])
    )
    rows$sd    <- c(
      unlist(lapply(re_names, function(k) {
        apply(popef_draws[[k]], 2L, sd)
      })),
      if (length(ce_par)) unname(apply(x[["commonef"]][, ce_par, drop = FALSE], 2L, sd))
    )

    cat(sprintf("  %-*s  %-*s  %12s  %12s  %10s\n",
                w_re, "RE component", w_par, "parameter",
                mode_col, "popef.means", "draws SD"))
    cat(sprintf("  %s  %s  %s  %s  %s\n",
                strrep("-", w_re), strrep("-", w_par),
                strrep("-", 12L), strrep("-", 12L), strrep("-", 10L)))
    for (i in seq_len(nrow(rows))) {
      cat(sprintf("  %-*s  %-*s  %12.*f  %12.*f  %10.*f\n",
                  w_re, rows$re[i], w_par, rows$par[i],
                  digits, rows$mode[i],
                  digits, rows$means[i],
                  digits, rows$sd[i]))
    }
    cat("\n")
  }

  if (isTRUE(sweep_history) && !is.null(x$sweep_history)) {
    stage <- match.arg(sweep_history_stage)
    stages <- switch(
      stage,
      main = "main",
      pilot = "pilot",
      both = c("pilot", "main")
    )
    for (st in stages) {
      hist <- x$sweep_history[[st]]
      if (!is.null(hist)) {
        print(hist, max_sweeps = max_sweeps, digits = digits, ...)
      }
    }
  }

  invisible(x)
}
