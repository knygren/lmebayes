# GLM demos and examples moved out of lmebayes (2026-12-24)

These files were in lmebayes but are not about mixed models, and nothing in
lmebayes used them.

## demo/

The 13 GLM demos (Ex_01 to Ex_11, Ex_A1, Ex_A2) are copies of the glmbayes
demos of the same names, where they are maintained. Differences from the
glmbayes copies at the time of the move:

- Ex_06_Carinsca, Ex_07_MultiReg, Ex_09_BikeSharingPoisson: the lmebayes
  copies load the dataset with `data(..., package = "glmbayes")`, because the
  datasets were removed from lmebayes.
- Ex_11_Cars: the lmebayes copy used `pwt = 0.001`; glmbayes uses the default
  `pwt = 0.01`.

Ex_07_Schools, Ex_09_BikeSharingPoisson and Ex_A1_Methods are also demos in
glmbayesCore. `demo/00Index` here holds their former index lines.

## inst/examples/

Example files from before the samplers moved into glmbayesCore; no help page
in lmebayes used them.

- Ex_EnvelopeOpt, Ex_EnvelopeSort, Ex_Gamma_ct, Ex_glmbfamfunc: identical to
  the glmbayesCore files.
- Ex_rNormal_reg_group, Ex_rNormalGLM_reg_group: differ from the glmbayesCore
  files. The Poisson one builds its prior with `Prior_Setup()` on the Dobson
  (1990) data, where glmbayesCore's uses a hand-written prior; a candidate to
  carry over to glmbayesCore.
