## Re-export symbols from glmbayesCore (priors, calibration, row-block setup).
## Each keeps a full help page inherited from glmbayesCore, so help(Prior_Setup)
## opens it directly when only lmebayes is attached.  The examples are
## lmebayes copies of the glmbayesCore ones where those call functions
## lmebayes does not export (rGamma_reg(), with glmbayesCore::).

#' @inherit glmbayesCore::Prior_Setup title description details params return seealso references
#' @example inst/examples/Ex_Prior_Setup.R
#' @export
Prior_Setup <- glmbayesCore::Prior_Setup

#' @inherit glmbayesCore::pfamily title description details params return seealso references
#' @param ... Additional arguments for methods.
#' @example inst/examples/Ex_pfamily.R
#' @aliases dNormal dNormal_Gamma dIndependent_Normal_Gamma dGamma dBeta
#' @export
pfamily <- glmbayesCore::pfamily

#' @rdname pfamily
#' @export
dNormal <- glmbayesCore::dNormal

#' @rdname pfamily
#' @export
dNormal_Gamma <- glmbayesCore::dNormal_Gamma

#' @rdname pfamily
#' @export
dIndependent_Normal_Gamma <- glmbayesCore::dIndependent_Normal_Gamma

#' @rdname pfamily
#' @export
dGamma <- glmbayesCore::dGamma

#' @rdname pfamily
#' @export
dBeta <- glmbayesCore::dBeta

#' @inherit glmbayesCore::rglmb title description details params return seealso references examples
#' @export
rglmb <- glmbayesCore::rglmb

#' @inherit glmbayesCore::rlmb title description details params return seealso references examples
#' @export
rlmb <- glmbayesCore::rlmb

#' @inherit glmbayesCore::Prior_SetupGroup title description details params return seealso examples
#' @family mixedsetup
#' @export
Prior_SetupGroup <- glmbayesCore::Prior_SetupGroup

#' @inherit glmbayesCore::pfamily_list title description details params return seealso examples
#' @family mixedsetup
#' @export
pfamily_list <- glmbayesCore::pfamily_list
