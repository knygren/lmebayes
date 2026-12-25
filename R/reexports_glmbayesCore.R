## Re-export symbols from glmbayesCore (priors, calibration, row-block setup).
## Prior_Setup() and the pfamily constructors are documented on the standard
## re-export page; the mixed-model setup functions keep full inherited pages.

#' @importFrom glmbayesCore Prior_Setup
#' @export
glmbayesCore::Prior_Setup

#' @importFrom glmbayesCore dNormal
#' @export
glmbayesCore::dNormal

#' @importFrom glmbayesCore dNormal_Gamma
#' @export
glmbayesCore::dNormal_Gamma

#' @importFrom glmbayesCore dIndependent_Normal_Gamma
#' @export
glmbayesCore::dIndependent_Normal_Gamma

#' @importFrom glmbayesCore dGamma
#' @export
glmbayesCore::dGamma

#' @inherit glmbayesCore::Prior_SetupGroup title description details params return seealso examples
#' @family mixedsetup
#' @export
Prior_SetupGroup <- glmbayesCore::Prior_SetupGroup

#' @inherit glmbayesCore::pfamily_list title description details params return seealso examples
#' @family mixedsetup
#' @export
pfamily_list <- glmbayesCore::pfamily_list
