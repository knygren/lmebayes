#' @aliases lmebayes
#'
#' @title lmebayes: Bayesian linear and generalized linear mixed-effects models
#'
#' @description
#' Posterior sampling for Bayesian linear and generalized linear mixed-effects
#' models with known between-group variances, following \pkg{lme4} notation.
#' Gaussian models are sampled exactly by default; generalized linear mixed
#' models use a two-block Gibbs sampler whose run length is certified for a
#' ridge-modified posterior, with importance weights carrying the draws to
#' the true posterior. Builds on \pkg{glmbayes} for iid GLM
#' sampling within blocks.
#'
#' The samplers themselves are provided by \pkg{glmbayesCore}: likelihood
#' subgradient accept-reject sampling \insertCite{Nygren2006}{lmebayes}, two-block
#' Gibbs run lengths from explicit total-variation bounds
#' \insertCite{Nygren2020,Nygren2026}{lmebayes}, and Pareto smoothed importance
#' sampling \insertCite{VehtariEtAl2024}{lmebayes}. The formula interface, the
#' reference fits and the \code{fixef()}, \code{ranef()} and \code{coef()} methods
#' are modelled on \pkg{lme4} \insertCite{Bates2015}{lmebayes}, and parts of that
#' code are adapted from \pkg{lme4}.
#'
#' @details
#' Row-block interfaces include \code{\link{lmbBlock}} and \code{\link{glmbBlock}};
#' mixed-model setup from \pkg{lme4} formulas via \code{\link{model_setup}}.
#' Lower-level simulation uses \code{\link[glmbayesCore]{simfunction}} and envelope
#' utilities from \pkg{glmbayesCore}.
#'
#' See the package README at \url{https://github.com/knygren/lmebayes} for examples.
#'
#' @section Vignette index:
#' The vignettes are a curriculum, meant to be read roughly in order. Each
#' assumes the previous ones.
#' \describe{
#'   \item{\code{vignette("Chapter-00")}}{Roadmap: what the package does and
#'     which chapter answers which question.}
#'   \item{\code{vignette("Chapter-01")}}{Getting started: one model end to
#'     end on \code{lme4::sleepstudy}.}
#'   \item{\code{vignette("Chapter-02")}}{From \code{lm}/\code{glm} to mixed
#'     models: pooling, the centered parameterization, and the model-class
#'     restrictions.}
#'   \item{\code{vignette("Chapter-03")}}{The prior workflow:
#'     \code{model_setup}, \code{Prior_Setup_GLMM}, \code{pfamily_list}.}
#'   \item{\code{vignette("Chapter-04")}}{Linear mixed models with
#'     group-level covariates and cross-level moderation.}
#'   \item{\code{vignette("Chapter-05")}}{Reading the output: every accessor
#'     and container.}
#'   \item{\code{vignette("Chapter-06")}}{Convergence and \code{tv_tol}.}
#'   \item{\code{vignette("Chapter-08")}}{Observation dispersion, including
#'     per-group \eqn{\sigma^2_j}.}
#'   \item{\code{vignette("Chapter-09")}}{Poisson GLMMs.}
#'   \item{\code{vignette("Chapter-10")}}{Binomial GLMMs.}
#'   \item{\code{vignette("Chapter-11")}}{Point estimates without
#'     simulation.}
#'   \item{\code{vignette("Chapter-12")}}{Row-block models.}
#'   \item{\code{vignette("Chapter-13")}}{Comparison with \pkg{lme4} and
#'     \pkg{glmmTMB}.}
#' }
#' Engine internals, derivations and convergence theory are documented in
#' the \pkg{glmbayesCore} vignettes Core 20 to Core 30; the iid GLM stack
#' underneath is documented in \pkg{glmbayes}.
#'
#' @section OpenCL startup checks:
#' In interactive sessions, attaching the package with \code{library(lmebayes)}
#' may emit a short \code{\link{packageStartupMessage}}
#' when \code{has_opencl()} is \code{FALSE} (typical for CRAN binaries) but a
#' GPU or OpenCL stack appears available on the host. \pkg{lmebayes} has no
#' compiled code; OpenCL modelling paths require \pkg{glmbayesCore} to be
#' installed from source with OpenCL, and \code{has_opencl()} reports whether
#' that build succeeded.
#' Set \code{options(glmbayes.quiet_opencl_startup = TRUE)} to suppress attach
#' notes (recommended for CI and \command{R CMD check}).
#'
#' @example inst/examples/Ex_lmebayes-package.R
#'
#' @seealso
#' Mixed models: \code{\link{lmerb}}, \code{\link{glmerb}}, with setup via
#' \code{\link{model_setup}} and \code{\link{Prior_Setup_GLMM}}, and results via
#' \code{\link{summary.lmerb}}; matrix interfaces \code{\link{rlmerb}} and
#' \code{\link{rglmerb}}.
#' Row-block fits: \code{\link{lmbBlock}}, \code{\link{glmbBlock}}, with
#' \code{\link{Prior_SetupGroup}} and \code{\link{pfamily_list}}.
#' Fixed-effects-only models: \code{\link{lmb}}, \code{\link{glmb}}, with priors from
#' \code{\link{Prior_Setup}} and \code{\link{pfamily}}; \code{\link{rlmb}} and
#' \code{\link{rglmb}} for iid posterior draws.
#' GPU support: \code{\link{has_opencl}}.
#'
#' Useful links:
#' \itemize{
#'   \item GitHub: \url{https://github.com/knygren/lmebayes}
#' }
#'
#' @references
#' \insertAllCited{}
#'
#' @author
#' Kjell Nygren
#'
#' @import stats
#' @importFrom MASS mvrnorm
#' @importFrom Rdpack reprompt
#' @importFrom utils flush.console
#' @importFrom glmbayes glmb.covratio glmb.dffits glmb.influence.measures
#' @importFrom glmbayes extractDIC
#' @importFrom glmbayesCore multi_prior_setup
"_PACKAGE"

if (getRversion() >= "2.15.1") {
  utils::globalVariables("yint", package = "lmebayes", add = FALSE)
}
