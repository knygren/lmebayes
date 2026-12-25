#' Checking OpenCL support
#'
#' @description
#' Returns whether the installed \pkg{glmbayesCore}, which does all of the
#' GPU work for \pkg{lmebayes}, was built with OpenCL support. \pkg{lmebayes}
#' itself has no compiled code. Equivalent to
#' \code{\link[glmbayesCore]{glmbayesCore_has_opencl}()}.
#'
#' Binary packages are built without OpenCL. To enable it, install
#' \pkg{glmbayesCore} from source on a system with OpenCL; see
#' \code{vignette("Core-11", package = "glmbayesCore")}. For workstation
#' diagnostics (drivers, PATH, ICD), use
#' \code{\link[opencltools:gpu_diagnostics]{diagnose_glmbayes}()} from
#' \pkg{opencltools}.
#'
#' @return Logical scalar.
#' @example inst/examples/Ex_has_opencl.R
#' @export
#' @seealso \code{\link[glmbayesCore]{glmbayesCore_has_opencl}},
#'   \code{\link[glmbayesCore]{diagnose_glmbayes}}
has_opencl <- function() {
  isTRUE(glmbayesCore::glmbayesCore_has_opencl())
}
