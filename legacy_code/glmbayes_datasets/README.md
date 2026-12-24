Datasets AMI, BikeSharing, Boston_centered, carinsca and Cleveland, with their
roxygen docs and examples, moved out of lmebayes on 2026-12-24. They duplicate
the datasets shipped by glmbayes (identical files, also in glmbayes 0.9.75 on
CRAN). The lmebayes demos that used them now load them with
data(..., package = "glmbayes").
