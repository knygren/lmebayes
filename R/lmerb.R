#' Bayesian linear mixed-effects model fit
#'
#' Fits a Bayesian linear mixed model from an \code{lmer}-style formula,
#' returning posterior draws. It is the mixed-model counterpart of
#' \code{\link{lmb}} for fixed-effects models.
#'
#' \code{lmerb} builds the design with \code{\link{model_setup}}, embeds the
#' companion \code{\link[lme4]{lmer}} fit for reference, and passes both to
#' the \pkg{glmbayesCore} sampler. Priors are supplied as
#' \code{pfamily_list} (population level) and \code{dispersion_ranef}
#' (residual variance), normally built from one
#' \code{\link{Prior_Setup_GLMM}} object.
#'
#' @details
#' ## The model being estimated
#'
#' For group \eqn{j = 1, \dots, J}, \code{lmerb} estimates
#' \deqn{y_j \mid \beta_j, \sigma^2 \sim N(D_j \beta_j,\; \sigma^2 I_{n_j})
#'   \qquad \textrm{(within group)}}
#' \deqn{\beta_j \mid \gamma, \Psi \sim N(\mathcal{W}_j \gamma,\; \Psi)
#'   \qquad \textrm{(across groups)}}
#'
#' The second line is the model for how groups differ: each group's own
#' coefficient vector \eqn{\beta_j} varies around a population expectation
#' \eqn{\mathcal{W}_j\gamma}, and \eqn{\Psi} measures how widely. This is a
#' \emph{centered} parameterization --- the full coefficient \eqn{\beta_j}
#' enters the likelihood, not a mean-zero deviation --- so \code{coef()} on
#' the fit reports \eqn{\beta_j} directly and \code{ranef()} reports the
#' deviation \eqn{\beta_j - \mathcal{W}_j\gamma} that \pkg{lme4} calls
#' \eqn{b_j}. Marginalizing recovers the usual \pkg{lme4} model, with
#' \eqn{\gamma} playing the role of the fixed effects.
#'
#' \eqn{\Psi} is diagonal because \code{formula} may only contain
#' uncorrelated (\code{||}) random-effect terms and a single grouping
#' factor; there is no random-effect correlation to estimate. See
#' \code{vignette("Chapter-02", package = "lmebayes")} for the formula rules.
#'
#' A fixed effect without a matching random effect (a covariate without a
#' random slope, or the intercept and group-level terms when there is no
#' random intercept) is a \emph{common effect}: one coefficient
#' \eqn{\alpha} shared by every group, entering the first line as
#' \eqn{X_j\alpha + D_j\beta_j}. Its prior is the \code{.commonef} element
#' of \code{pfamily_list(Prior_Setup_GLMM(...))}; it is drawn exactly,
#' jointly with \eqn{\gamma}. The two-block route
#' (\code{sim_method = "TWO_BLOCK_GIBBS"}) does not support common effects.
#'
#' ## What the priors decide
#'
#' The two prior arguments declare the between-group variances and the
#' residual variance.
#'
#' \describe{
#'   \item{\code{pfamily_list}}{One component per random-effect coefficient.
#'     Every component must be \code{dNormal()}, which fixes the
#'     between-group variance \eqn{\tau^2_k} at the supplied value.}
#'   \item{\code{dispersion_ranef}}{The residual variance \eqn{\sigma^2}:
#'     a fixed scalar, a pooled \code{dGamma()} prior to estimate one
#'     common value, or a named vector of fixed per-group values.
#'     \code{dispformula} must agree with the shape supplied. A
#'     \code{dGamma_list()} prior, which would estimate a separate
#'     \eqn{\sigma^2_j} per group, is not accepted: no convergence bound is
#'     available yet for that sampler.}
#' }
#'
#' When every variance is fixed, the posterior is exactly multivariate
#' normal and the draws are exact. A pooled \code{dGamma()} residual
#' prior with every population component \code{dNormal} is also sampled
#' exactly: \eqn{\sigma^2} is drawn from its marginal posterior and the
#' coefficients are drawn from the Gaussian posterior at that
#' \eqn{\sigma^2}. Estimated between-group variances and a separate random
#' residual variance per group are not supported. With fixed variances,
#' \code{sim_method = "TWO_BLOCK_GIBBS"} runs the two-block Gibbs sampler
#' instead of exact draws; its draws are approximate in the sense described
#' next.
#'
#' ## What the returned draws are
#'
#' On the iterative routes, \code{lmerb} does not return one long chain.
#' It runs \code{n} \strong{independent replicate chains} and keeps
#' \strong{one draw from each}, taken at that chain's final sweep. Two
#' things follow:
#'
#' \enumerate{
#'   \item \strong{The draws are mutually independent.} They form an iid
#'     sample, so ordinary Monte Carlo standard errors apply. Nothing needs
#'     thinning, there is no effective sample size to compute, and trace
#'     plots or \eqn{\hat{R}}{R-hat} on the returned draws are not
#'     meaningful.
#'   \item \strong{Each draw comes from a distribution deliberately made
#'     close to the posterior.} The sweep count is not a burn-in guess: it
#'     is calibrated before sampling so that the distribution reached at the
#'     final sweep is within \code{tv_tol} of the exact posterior in total
#'     variation. The resulting \code{m_convergence} is reported on the fit.
#' }
#'
#' \code{n} and \code{tv_tol} therefore control different errors --- Monte
#' Carlo noise and per-draw bias --- and can be set independently. To
#' certify all \code{n} draws jointly at level \eqn{\alpha}, pass
#' \code{tv_tol = alpha / n}; cost grows only logarithmically in
#' \eqn{1/}\code{tv_tol}, so this usually adds a few sweeps.
#'
#' The calibration itself, and what to do if a warning reports slow
#' convergence, are covered in
#' \code{vignette("Chapter-06", package = "lmebayes")}.
#'
#' @references
#' \insertRef{Bates2015}{lmebayes}
#'
#' \insertRef{Nygren2020}{lmebayes}
#'
#' \insertRef{JonesHobert2001}{lmebayes}
#'
#' \insertRef{LindleySmith1972}{lmebayes}
#'
#' @param formula Mixed-model formula (single grouping factor; same constraints
#'   as \code{\link{model_setup}}).
#' @param data Data frame containing all variables in \code{formula}.
#' @param pfamily_list Required named list of
#'   \code{\link{pfamily}} objects, one per random-effect
#'   coefficient (names must match the random-effect coefficient names, any
#'   order).  Supplies the Block~2 hyperpriors (\code{mu}, \code{Sigma}) and
#'   the Block~1 random-effect variances \eqn{\tau^2_k}.  Every component
#'   must be \code{dNormal()}: \eqn{\tau^2_k} (the pfamily
#'   \code{dispersion}) is treated as known and Block~2 makes conjugate
#'   \eqn{\gamma_k} draws.  Typically built with
#'   \code{\link[glmbayesCore:pfamily_list.Prior_Setup_GLMM]{pfamily_list}} from a
#'   \code{\link{Prior_Setup_GLMM}} object.
#' @param dispersion_ranef Observation-level measurement dispersion
#'   \eqn{\sigma^2} for Block~1.  One of: a positive scalar (treated as
#'   known; typically \code{Prior_Setup_GLMM(...)$dispersion_ranef}), a
#'   single \code{\link{dGamma}()} \code{pfamily} (pooled
#'   \eqn{\sigma^2} across groups), or a named numeric vector of positive,
#'   fixed per-group values (names must match the random-effects grouping
#'   factor's levels exactly; each group's \eqn{\sigma^2_j} is then treated
#'   as known, like the pooled scalar case but allowed to vary by group).
#'   Which of these shapes is accepted depends on \code{dispformula} (see
#'   below). A named list of \code{dGamma()} objects from
#'   \code{\link[glmbayesCore:dGamma_list.Prior_Setup_GLMM]{dGamma_list}()}
#'   is rejected with an error: drawing a separate random
#'   \eqn{\sigma^2_j} per group needs a two-block Gibbs sampler for which no
#'   convergence bound is available yet.
#' @param dispformula One-sided formula selecting the measurement-dispersion
#'   structure: \code{~1} (default, pooled) requires \code{dispersion_ranef}
#'   to be a fixed scalar or a single (pooled) \code{dGamma()};
#'   \code{~<group_name>}, matching the random-effects grouping factor
#'   exactly, requires \code{dispersion_ranef} to be a named numeric vector
#'   (one fixed value per group level). Any other formula is an error.
#'   Neither choice fits an extra reference model here: with a fixed numeric
#'   vector the per-group dispersion is directly user-supplied, not a prior
#'   to calibrate. \code{lmer} is always the plain
#'   \code{\link[lme4]{lmer}} fit regardless of \code{dispformula}; the
#'   sampler route (pooled vs. per-group) already follows from
#'   \code{dispersion_ranef}'s shape alone.
#' @param n Number of iid draws per group (default \code{1000L}, as in \code{\link{lmb}}).
#' @param tv_tol Total variation tolerance per stored draw, in (0, 1)
#'   (default \code{0.01}, the conventional threshold of the honest-burn-in
#'   literature; Jones and Hobert 2001).  The number of inner Gibbs sweeps
#'   per stored draw is derived so that each draw is within \code{tv_tol} of
#'   the exact joint posterior in total variation (Nygren 2020, Theorem 3;
#'   see Details).  To certify the whole \code{n}-draw sample at level
#'   \eqn{\alpha} pass \code{tv_tol = alpha / n}; the cost grows only
#'   logarithmically in \code{1/tv_tol}.
#' @param gap_tol Legacy mode--mean gap tolerance. Ignored when every
#'   population component is \code{dNormal()}.
#' @param mode_gap_max Pilot inner-sweep calibration. Ignored when every
#'   population component is \code{dNormal()}.
#' @param REML Logical; passed to \code{\link{model_setup}}.
#' @param control \code{\link[lme4]{lmerControl}} settings; passed to \code{model_setup}.
#' @param start Optional starting values; passed to \code{model_setup}.
#' @param verbose Verbosity flag; passed to \code{model_setup}.
#' @param subset Optional subset, as in \code{lmer()}; passed to
#'   \code{model_setup}.  Like \code{weights} and \code{offset}, it may refer
#'   to columns of \code{data}: names are looked up in \code{data} first,
#'   then in the calling environment, as \code{lmer()} does.
#' @param weights Optional prior weights, as in \code{lmer()} (observation
#'   \eqn{i} has variance \eqn{\sigma^2 / w_i}); a vector or a column of
#'   \code{data}.  Passed to \code{model_setup}.
#' @param na.action Missing-data handler; passed to \code{model_setup}.
#' @param offset Optional offset, as in \code{lmer()}; a vector or a column
#'   of \code{data}.  Passed to \code{model_setup}.
#' @param contrasts Optional contrasts; passed to \code{model_setup}.
#' @param weight_type How prior \code{weights} are read: \code{"precision"}
#'   (default; observation \eqn{i} has residual variance \eqn{\sigma^2 / w_i},
#'   as in \code{lmer()}) or \code{"frequency"} (observation \eqn{i} counts
#'   as \eqn{w_i} identical rows, as on the replicated data; the reference fit
#'   is then \code{glmmTMB} with \code{weights = w}, stored as
#'   \code{fit$glmmTMB}).
#'   Passed to \code{\link[glmbayesCore]{model_setup}}; build the prior with
#'   \code{Prior_Setup_GLMM(..., weight_type = )} using the same value.
#' @param devFunOnly If \code{TRUE}, return deviance function only; passed to \code{model_setup}.
#' @param simulate Logical (default \code{TRUE}). Passed through to
#'   \code{\link[glmbayesCore]{rlmerb}}. When \code{TRUE} the two-block Gibbs
#'   sampler is run for \code{n} iterations and posterior draws are stored.
#'   When \code{FALSE}, \code{rlmerb} returns fixed-VC plug-in point estimates
#'   only (exact joint Gaussian posterior mean). Simulation-only fields
#'   (\code{groupef}, \code{popef.means}, \code{popef}) are \code{NULL} when
#'   \code{simulate = FALSE}.
#' @param fixef Optional named list of hyper-parameter vectors (Block 2 state).
#'   When \code{NULL} (default), iter-0 means are taken from the
#'   \code{pfamily_list} prior means.
#' @param diag_sweeps Diagnostic flag passed to \code{\link{rlmerb}}.
#'   Default \code{FALSE}.
#' @param progbar Logical. Show text progress bars during sampling (passed to
#'   \code{\link{rlmerb}}). Default \code{NULL}: \code{FALSE} when
#'   \code{diag_sweeps = TRUE}, otherwise \code{TRUE}.
#' @param sim_method Sampling engine: \code{"DEFAULT"} or
#'   \code{"TWO_BLOCK_GIBBS"}. Only changes behavior when
#'   \code{dispersion_ranef} is fixed (a scalar or a named per-group vector)
#'   \strong{and} every \code{pfamily_list} component is \code{dNormal()}
#'   (known variance components) -- the joint posterior is then exactly
#'   multivariate normal, and \code{"DEFAULT"} draws directly, iid, from that
#'   closed form (no Gibbs sweeps, no burn-in, no autocorrelation between
#'   draws); \code{"TWO_BLOCK_GIBBS"} forces the two-block Gibbs sampler
#'   described above instead. Per-group residual dispersion uses the
#'   two-block Gibbs engine, so both values behave identically there.
#'   Pooled \code{dGamma()} residual dispersion with known between-group
#'   variances uses the independent marginal sampler. See
#'   \code{\link[glmbayesCore]{rLMMNormal_reg_known_vcov}}.
#' @param ... Reserved for future use.
#' @return Object of class \code{"lmerb"}: a list with the following
#'   components (parallel to \code{\link{glmb}} and \code{\link{lmb}}).
#'
#'   Every draw slot holds one row per replicate chain, taken at that
#'   chain's final sweep, so the rows are mutually independent and can be
#'   averaged directly. Accessors \code{fixef()}, \code{ranef()},
#'   \code{coef()} and \code{summary()} are usually more convenient than
#'   reaching into these fields; see
#'   \code{vignette("Chapter-05", package = "lmebayes")}.
#'   \describe{
#'     \item{\code{call}}{The matched call.}
#'     \item{\code{formula}}{The formula supplied.}
#'     \item{\code{lmer}}{\code{\link[lme4]{lmer}} fit from
#'       \code{model_setup} (full \code{formula}), embedded as a sub-object —
#'       analogous to \code{glmb$glm} and \code{lmb$lm}.  Use
#'       \code{coef(fit$lmer)} for per-group classical coefficients.  Always
#'       the plain pooled-dispersion \code{lmer} fit, regardless of
#'       \code{dispformula}.}
#'     \item{\code{dispformula}}{The \code{dispformula} supplied.}
#'     \item{\code{dispersion_fit}}{\code{NULL} when \code{dispformula = ~1};
#'       otherwise the diagnostic-only \code{\link[glmmTMB]{glmmTMB}} fit with
#'       per-group residual dispersion (\code{dispformula}). Identical to
#'       \code{glmmTMB} below; kept for backward compatibility.}
#'     \item{\code{glmmTMB}}{Same value as \code{dispersion_fit} (an alias):
#'       \code{NULL} when \code{dispformula = ~1}, otherwise the
#'       \code{\link[glmmTMB]{glmmTMB}} per-group-dispersion reference fit.
#'       Prefer this field name in new code; downstream consumers that need
#'       a per-group-dispersion-aware reference fit (e.g.\
#'       \code{summary.lmerb()}) use \code{glmmTMB} when non-\code{NULL} and
#'       fall back to \code{lmer} otherwise.}
#'     \item{\code{prior}}{Normalized prior container: \code{pfamily_list}
#'       (as supplied, reordered to the RE coefficient names),
#'       \code{dispersion_ranef}, the reconstructed \code{Sigma_ranef}, and
#'       the per-component \code{prior_list} (\code{mu_fixef},
#'       \code{Sigma_fixef}, \code{dispersion_fixef}) — analogous to
#'       \code{glmb$Prior}.}
#'     \item{\code{model_setup}}{The \code{\link{model_setup}} object built
#'       inside \code{lmerb} from \code{formula} and \code{data}.}
#'     \item{\code{popef.mode}}{Named list of exact posterior mode (= mean,
#'       since the joint posterior is Gaussian) vectors for the level-2 fixed
#'       effects \eqn{\gamma_k}, computed by
#'       \code{lmerb_posterior_mean()} in \pkg{glmbayesCore} (ICM).}
#'     \item{\code{groupef.mode}}{\eqn{J \times p_{\mathrm{re}}} numeric matrix
#'       of exact posterior mode random effects from ICM.  Rows are group
#'       levels (\code{levels(design$group)}); columns are
#'       \code{design$re_coef_names}.}
#'     \item{\code{popef}}{Named list of \eqn{n \times q_k} matrices of
#'       population draws \eqn{\gamma_k}, one per random-effect coefficient.
#'       \code{NULL} when \code{simulate = FALSE}.}
#'     \item{\code{popef.means}}{Named list of posterior mean vectors, the
#'       column means of \code{popef}.  \code{NULL} when
#'       \code{simulate = FALSE}.}
#'     \item{\code{Dbar}, \code{Dthetabar}, \code{pD}, \code{DIC}}{With
#'       draws: the DIC from the observation-level deviance
#'       \eqn{-2 \log p(y \mid \beta_j, \alpha, \sigma^2)} summed over
#'       observations (the full Gaussian log density, with prior weights and
#'       offset). \code{Dbar} is its mean over the draws, \code{Dthetabar}
#'       its value at the posterior means of the group effects, the common
#'       effects and a sampled \eqn{\sigma^2}, \code{pD = Dbar - Dthetabar}
#'       and \code{DIC = pD + Dbar}. The deviance is the one of
#'       \code{\link{lmb}}, so DIC values of pooled, hierarchical and
#'       per-group fits to the same data can be compared.}
#'     \item{\code{commonef}, \code{commonef.mode},
#'       \code{commonef.means}}{Common effects (only when the model has
#'       them): the \eqn{n \times p_\alpha} matrix of draws (\code{NULL}
#'       when \code{simulate = FALSE}), the exact posterior mean (at
#'       \eqn{\sigma^2}'s plug-in under a pooled \code{dGamma()}), and the
#'       mean of the draws.}
#'     \item{\code{groupef}}{\code{data.frame} with \code{n * J} rows:
#'       \code{draw}, the grouping-factor column, and one column per RE
#'       variable.  These are full group coefficients \eqn{\beta_j},
#'       comparable to \code{lme4::coef()}, not mean-zero deviations.
#'       Average over \code{draw} within each group for posterior
#'       means (see Examples).  \code{NULL} when \code{simulate = FALSE}.}
#'     \item{\code{popef.dispersion}}{\eqn{n \times p_{\mathrm{re}}} matrix of
#'       the between-group variances \eqn{\tau^2_k} at each stored draw.
#'       Each column is constant at the known \code{dNormal} value.
#'       \code{NULL} when \code{simulate = FALSE}.}
#'     \item{\code{popef.dispersion.mean}}{Named vector of posterior means of
#'       \eqn{\tau^2_k} (\code{colMeans(fixef.dispersion)}).  \code{NULL} when
#'       \code{simulate = FALSE}.}
#'     \item{\code{group.dispersion}}{Observation-level residual variance \eqn{\sigma^2}:
#'       a scalar when \code{dispersion_ranef} is fixed, a length-\code{n} vector
#'       of draws when \code{dispersion_ranef} is \code{dGamma()};
#'       \code{NULL} when not applicable.  When \code{simulate = FALSE}, the
#'       prior plug-in scalar (\code{prior$dispersion_ranef}) is returned for
#'       Gaussian models.}
#'     \item{\code{group.dispersion.mean}}{Posterior mean of \eqn{\sigma^2}; equals
#'       \code{group.dispersion} when fixed.  \code{NULL} when \code{group.dispersion} is
#'       \code{NULL}.}
#'     \item{\code{draw_engine}}{Name of the Block~1 sampling engine used
#'       (e.g. \code{"rGLMM_sweep_ing_block1_ind"}). \code{NULL} when
#'       \code{simulate = FALSE}.}
#'     \item{\code{fixef.iters}}{\eqn{n \times p_{\mathrm{re}}} matrix of the
#'       total number of Block~2 candidates generated per stored draw,
#'       summed over the \code{m_convergence} inner sweeps.
#'       \code{dNormal} components count exactly one conjugate draw per
#'       sweep.  \code{NULL} when \code{simulate = FALSE}.}
#'     \item{\code{fixef.iters.mean}}{Named vector of average candidates per
#'       accepted Block~2 draw
#'       (\code{colMeans(fixef.iters)/m_convergence}; equals 1 for
#'       \code{dNormal} components).
#'       \code{NULL} when \code{simulate = FALSE}.}
#'     \item{\code{fixef.mu}}{Numeric matrix \code{p_re x J} of Block 1 prior
#'       means at the final Gibbs state (from
#'       \code{build_mu_all()} in \pkg{glmbayesCore}).}
#'     \item{\code{convergence}}{List describing the sweep-count calibration:
#'       \code{method} (\code{"exact"}, \code{"exact_iid"} when
#'       \code{sim_method_used = "DEFAULT"}, or \code{"local_gaussian_mode"}
#'       for non-Gaussian \code{\link{glmerb}}), \code{tv_tol},
#'       \code{lambda_star}, \code{eigenvalues}, \code{m_min} (derived
#'       minimum sweeps), and \code{m_convergence} (sweeps actually used).
#'       \code{NULL} when \code{simulate = FALSE}.}
#'     \item{\code{sim_method_used}}{\code{"DEFAULT"} (exact iid draws) or
#'       \code{"TWO_BLOCK_GIBBS"} (two-block Gibbs sweeps), whichever engine
#'       actually ran. \code{NULL} when \code{simulate = FALSE}.}
#'   }
#' @example inst/examples/Ex_lmerb.R
#' @seealso
#'   Setup: \code{\link{model_setup}}, \code{\link{Prior_Setup_GLMM}}.
#'   Methods: \code{\link{summary.lmerb}}, \code{\link{fixef.lmerb}},
#'   \code{\link{ranef.lmerb}}, \code{\link{coef.lmerb}}, \code{\link{summary_sigma2}},
#'   \code{\link{print_groupef}}.
#'   Related fitters: \code{\link{rlmerb}} (matrix interface), \code{\link{glmerb}}
#'   (non-Gaussian), \code{\link{lmb}} and \code{\link{glmb}} (no random effects).
#'   Samplers underneath: \code{\link[glmbayesCore]{rLMMNormal_reg}},
#'   \code{\link[glmbayesCore]{rNormal_reg_group}}.
#' @param digits Number of significant digits to use when printing.
#' @title Fitting Bayesian linear mixed-effects models
#' @family modelfuns
#' @aliases lmerb print.lmerb
#' @export
lmerb <- function(
    formula,
    data = NULL,
    pfamily_list,
    dispersion_ranef,
    dispformula = ~1,
    n = 1000L,
    tv_tol = 0.01,
    gap_tol = 0.0196,
    mode_gap_max = 1.0,
    diag_sweeps = FALSE,
    progbar = NULL,
    sim_method = "DEFAULT",
    simulate = TRUE,
    REML = TRUE,
    control = lme4::lmerControl(),
    start = NULL,
    verbose = 0L,
    subset,
    weights,
    na.action,
    offset,
    contrasts = NULL,
    devFunOnly = FALSE,
    fixef = NULL,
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
  if (missing(pfamily_list) || is.null(pfamily_list)) {
    stop(
      "'pfamily_list' is required. Build it with ",
      "pfamily_list(Prior_Setup_GLMM(...)) and pass the result to lmerb().",
      call. = FALSE
    )
  }
  .lmebayes_require_dnormal(pfamily_list, "lmerb")
  if (missing(dispersion_ranef)) {
    stop(
      "'dispersion_ranef' is required for lmerb(). Typically ",
      "Prior_Setup_GLMM(...)$group.dispersion.",
      call. = FALSE
    )
  }

  if (length(n) > 1L) n <- length(n)
  n <- as.integer(n[1L])
  if (n < 1L) {
    stop("'n' must be at least 1.", call. = FALSE)
  }
  if (!is.numeric(tv_tol) || length(tv_tol) != 1L ||
      !is.finite(tv_tol) || tv_tol <= 0 || tv_tol >= 1) {
    stop("'tv_tol' must be a single value in (0, 1).", call. = FALSE)
  }
  if (!is.null(mode_gap_max)) {
    if (!is.numeric(mode_gap_max) || length(mode_gap_max) != 1L ||
        !is.finite(mode_gap_max) || mode_gap_max <= 0) {
      stop("'mode_gap_max' must be NULL or a single positive finite number.",
           call. = FALSE)
    }
  }
  sim_method <- glmbayesCore:::.rLMM_validate_sim_method(sim_method, fn_name = "lmerb")

  setup_args <- list(
    formula = formula,
    data = data,
    REML = REML,
    control = control,
    verbose = verbose,
    devFunOnly = devFunOnly,
    dispformula = dispformula,
    weight_type = weight_type
  )
  if (!missing(start) && !is.null(start)) {
    setup_args$start <- start
  }
  if (!missing(subset)) {
    setup_args$subset <- subset
  }
  if (!missing(weights)) {
    setup_args$weights <- weights
  }
  if (!missing(na.action)) {
    setup_args$na.action <- na.action
  }
  if (!missing(offset)) {
    setup_args$offset <- offset
  }
  if (!missing(contrasts)) {
    setup_args$contrasts <- contrasts
  }

  design <- do.call(model_setup, c(setup_args, list(...)))
  if (!inherits(design, "model_setup")) {
    stop("model_setup() must return a model_setup object.", call. = FALSE)
  }
  ## Dispersion mode only (for dispformula / glmmTMB). Full prior unpacking
  ## lives inside rlmerb().
  gd <- glmbayesCore:::.lmebayes_dispprior_list_as_group_dispersion(
    dispersion_ranef
  )
  disp_mode <- glmbayesCore:::.lmebayes_resolve_group_dispersion(
    group.dispersion = gd,
    family           = gaussian(),
    design           = design,
    fn_name          = "lmerb"
  )$mode

  ## Prior weights and an offset are used with a fixed sigma^2 (exact or
  ## two-block route) and with a pooled dGamma() sigma^2. Stop now, before
  ## any further reference fits, for other dispersion settings (rlmerb()
  ## checks again).
  glmbayesCore:::.lmebayes_gate_weights_offset_gaussian(
    design,
    route_ok = disp_mode %in%
      glmbayesCore:::.lmebayes_weights_offset_gaussian_modes(),
    where    = "lmerb()"
  )

  dispformula_kind <- .lmebayes_validate_dispformula(
    dispformula = dispformula,
    group_name  = design$group_name,
    family      = gaussian(),
    disp_mode   = disp_mode
  )
  dispersion_fit <- NULL
  if (identical(disp_mode, "gamma_list")) {
    ## dGamma_list(Prior_Setup_GLMM(..., dispformula = dispformula))
    ## already carries its glmmTMB reference fit forward as an attribute;
    ## reuse it instead of re-fitting glmmTMB here. Failing that, the
    ## model_setup() call above already fit and stored the same reference
    ## (design$glmmTMB_fit) whenever dispformula requests per-group
    ## dispersion, so only fit a third copy if both are unavailable. A
    ## "fixed_vector" dispersion_ranef is a directly user-supplied constant,
    ## not a prior to calibrate, so it never needs a glmmTMB reference fit.
    dispersion_fit <- attr(dispersion_ranef, "group.dispersion.fit")
    if (is.null(dispersion_fit)) {
      dispersion_fit <- design$glmmTMB_fit
    }
    if (is.null(dispersion_fit)) {
      dispersion_fit <- .lmebayes_fit_glmmtmb_dispersion(
        formula           = formula,
        data              = data,
        family            = gaussian(),
        dispformula       = dispformula,
        REML              = REML,
        mer_optional_args = glmbayesCore:::.lmebayes_mer_optional_args(
          start     = start,
          subset    = subset,
          weights   = weights,
          na.action = na.action,
          offset    = offset,
          contrasts = contrasts
        ),
        weight_type       = glmbayesCore:::.lmebayes_design_weight_type(design)
      )
    }
  }

  lmer_fit <- design$lmer

  sampler <- glmbayesCore::rlmerb(
    n              = n,
    design         = design,
    pfamily_list   = pfamily_list,
    dispprior_list = dispersion_ranef,
    tv_tol         = tv_tol,
    progbar        = progbar,
    verbose        = TRUE,
    gap_tol        = gap_tol,
    mode_gap_max   = mode_gap_max,
    diag_sweeps    = diag_sweeps,
    sim_method     = sim_method,
    simulate       = simulate
  )

  prior <- sampler$prior
  convergence_info <- sampler$convergence
  m_convergence    <- sampler$m_convergence
  run_pilot <- !is.null(sampler$pilot$n) && sampler$pilot$n > 0L

  out <- list(
    call                  = cl,
    formula               = formula,
    lmer                  = lmer_fit,
    ## Per-group dispersion, or frequency weights (lmer() reads weights as
    ## precision weights): the glmmTMB reference from model_setup().
    glmmTMB               = if (!is.null(dispersion_fit)) dispersion_fit else design$glmmTMB_fit,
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
    ## Common effects (coefficients shared by every group; design$X_common):
    ## draws, exact posterior mean, and mean of the draws. NULL without them.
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
    m_convergence         = m_convergence,
    pilot                 = sampler$pilot,
    gap_tol               = if (isTRUE(prior$any_non_normal)) gap_tol else NULL,
    mode_gap_max          = if (isTRUE(prior$any_non_normal)) mode_gap_max else NULL,
    convergence           = convergence_info,
    sweep_history         = list(
      pilot = if (run_pilot && !is.null(sampler$pilot$draws$sweep_history)) {
        sampler$pilot$draws$sweep_history
      } else {
        NULL
      },
      main = sampler$sweep_history
    )
  )
  if (!isTRUE(simulate)) {
    out$joint_mode <- sampler$joint_mode
    out$tau2.mode <- sampler$tau2.mode
    out$group.dispersion.mode <- sampler$group.dispersion.mode
  } else if (!is.null(sampler$group.dispersion.mode)) {
    ## Pooled dGamma() sigma^2: mode of its marginal posterior density.
    out$group.dispersion.mode <- sampler$group.dispersion.mode
  }
  ## Observation-level (conditional) DIC of the draws, as glmerb() and
  ## lmb() / glmb() compute it (glmbayesCore .lmebayes_hier_dic()).
  dic <- .glmerb_dic(out)
  if (!is.null(dic)) {
    out[names(dic)] <- dic
  }
  structure(out, class = c("lmerb", "list"))
}

#' @rdname lmerb
#' @method extractAIC lmerb
#' @param fit An \code{lmerb} object.
#' @param scale,k Ignored (present for consistency with
#'   \code{\link[stats]{extractAIC}}).
#' @return For \code{extractAIC.lmerb()} (and \code{extractDIC()}): named
#'   numeric vector \code{c(pD, DIC)} as stored on the fit, or \code{NULL}
#'   when the fit has no draws (\code{simulate = FALSE}).
#' @importFrom stats extractAIC
#' @export
extractAIC.lmerb <- function(fit, scale = 0, k = 2, ...) {
  if (is.null(fit$DIC)) return(NULL)
  c(pD = fit$pD, DIC = fit$DIC)
}

#' @rdname lmerb
#' @method print lmerb
#' @param x Object of class \code{"lmerb"}.
#' @param sweep_history If \code{TRUE}, print stored Block~2 sweep history
#'   (see \code{$sweep_history}) after the usual summary: one combined table
#'   per stage with mode plus all inner sweeps.
#' @param sweep_history_stage Which stage to print when \code{sweep_history =
#'   TRUE}: \code{"main"}, \code{"pilot"}, or \code{"both"}.
#' @param max_sweeps Passed to \code{print()} on sweep-history objects; limits
#'   how many inner sweeps are shown per stage.
#' @param components Optional RE components passed to sweep-history \code{print()}.
#' @param covariate Optional covariate names passed to sweep-history \code{print()}.
#' @export
print.lmerb <- function(
    x,
    digits = max(3L, getOption("digits") - 3L),
    sweep_history = FALSE,
    sweep_history_stage = c("main", "pilot", "both"),
    max_sweeps = Inf,
    components = NULL,
    covariate = NULL,
    ...
) {

  re_names <- x$model_setup$groupef.names
  grp      <- x$model_setup$group_name
  n_obs    <- length(x$model_setup$y)
  n_grp    <- nlevels(x$model_setup$group)
  simulated <- !is.null(x$groupef)

  # --- Call ---
  cat("Call:\n  ")
  cat(paste(deparse(x$call), sep = "\n", collapse = "\n"))
  cat("\n\n")

  # --- Header line ---
  if (simulated) {
    n_draws <- nrow(x$popef[[re_names[1L]]])
    cat(sprintf(
      "Bayesian linear mixed model  [%d draws, %s]\n",
      n_draws, .lmerb_engine_label(x$sim_method_used)))
  } else {
    cat("Bayesian linear mixed model  [ICM only; use simulate = TRUE for draws]\n")
  }
  cat("Formula:", deparse1(x$formula), "\n\n")

  # --- Variance components ---
  any_non_normal <- isTRUE(x$any_non_normal) || isTRUE(x$prior$any_non_normal)
  ref_lbl <- if (!is.null(x$glmmTMB)) "glmmTMB" else "lmer"
  if (any_non_normal) {
    cat(sprintf("Random effects (%s reference; tau^2 sampled for non-dNormal components):\n", ref_lbl))
  } else {
    cat(sprintf("Random effects (%s reference fit; tau^2 used: see Block 2 dispersion table):\n", ref_lbl))
  }
  vc_fit <- if (!is.null(x$glmmTMB)) x$glmmTMB else x$lmer
  print(VarCorr(vc_fit), comp = "Std.Dev.", digits = digits)
  cat(sprintf("Number of obs: %d,  groups: %s, %d\n\n", n_obs, grp, n_grp))
  if (any_non_normal && !is.null(x$popef.dispersion.mean)) {
    cat("Posterior mean tau^2_k: ",
        paste(sprintf("%s = %.4g", names(x$popef.dispersion.mean),
                      x$popef.dispersion.mean),
              collapse = ", "),
        "\n\n", sep = "")
  }

  # --- Block 2 hyperparameter reference (ICM) vs MCMC means when simulated ---
  mode_col <- if (any_non_normal) {
    cat("--- Block 2 hyperparameters (gamma at lmer tau^2 plug-in; MCMC means when simulated) ---\n\n")
    "gamma @ lmer tau2"
  } else {
    cat("--- Posterior means (ICM exact, under fixed variance components) ---\n\n")
    "fixef.mode"
  }

  rows <- do.call(rbind, lapply(re_names, function(k) {
    nms <- names(x$popef.mode[[k]])
    data.frame(
      re  = k,
      par = nms,
      mode = unname(x$popef.mode[[k]]),
      stringsAsFactors = FALSE
    )
  }))

  ## Common effects (same for every group) follow as rows of component
  ## "(common)".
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
      unlist(lapply(re_names, function(k) unname(x$popef.means[[k]]))),
      if (length(ce_par)) unname(x$commonef.means[ce_par])
    )
    rows$sd    <- c(
      unlist(lapply(re_names, function(k) {
        apply(x$popef[[k]], 2L, sd)
      })),
      if (length(ce_par)) unname(apply(x[["commonef"]][, ce_par, drop = FALSE], 2L, sd))
    )

    cat(sprintf("  %-*s  %-*s  %12s  %12s  %10s\n",
                w_re, "RE component", w_par, "parameter",
                mode_col, "fixef.means", "draws SD"))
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

  if (!is.null(x$DIC)) {
    cat(sprintf("DIC: %.2f  (pD = %.2f, observation-level deviance)\n\n",
                x$DIC, x$pD))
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
        print(
          hist,
          max_sweeps = max_sweeps,
          components = components,
          covariate  = covariate,
          digits     = digits,
          ...
        )
      }
    }
  }

  invisible(x)
}
