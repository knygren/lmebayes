#' GPU and OpenCL diagnostics
#'
#' @description
#' \pkg{lmebayes} has no compiled code; all OpenCL work happens in
#' \pkg{glmbayesCore}. It reuses host utilities from \pkg{opencltools}.
#'
#' @section Package-specific (\pkg{lmebayes}):
#' \itemize{
#'   \item \code{\link{has_opencl}()} --- \code{TRUE} if the installed
#'     \pkg{glmbayesCore} was compiled with OpenCL.
#' }
#'
#' @section Host / runtime (\pkg{opencltools}):
#' \itemize{
#'   \item \code{\link[opencltools:gpu_diagnostics]{diagnose_glmbayes}()}
#'   \item \code{\link[opencltools:gpu_diagnostics]{detect_environment_and_gpus}()}
#'   \item \code{\link[opencltools:gpu_diagnostics]{detect_compute_runtimes}()}
#'   \item \code{\link[opencltools:gpu_diagnostics]{verify_opencl_runtime}()}
#'   \item \code{\link[opencltools:gpu_diagnostics]{check_runtime_env}()}
#'   \item \code{\link[opencltools:load_kernel_source]{load_kernel_source}()},
#'     \code{\link[opencltools:load_kernel_source]{load_kernel_library}()}
#' }
#'
#' @section Modelling with OpenCL (\pkg{glmbayesCore}):
#' Envelope and GLM sampling with \code{use_opencl = TRUE} run in
#' \pkg{glmbayesCore}; see \code{vignette("Core-11", package = "glmbayesCore")}.
#'
#' @keywords internal
#' @name gpu_diagnostics
NULL
