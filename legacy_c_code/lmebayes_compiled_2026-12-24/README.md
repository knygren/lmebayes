Compiled-code layer removed from lmebayes on 2026-12-24.

lmebayes no longer has compiled code. The only remaining C++ export was
has_opencl_cpp_export(), which reported whether lmebayes itself was built
with OpenCL; lmebayes has no GPU code, so has_opencl() now reports
glmbayesCore::glmbayesCore_has_opencl() instead.

Moved here: src/, configure, configure.win, cleanup and the autoconf
scaffolding (aclocal.m4, autoconf-archive/, config.h, config.h.in, compile,
install-sh, missing, tools/), inst/cl/ (unused OpenCL sources), and
R/RcppExports.R, R/rcpp_wrappers.R, R/internal_rcppparallel.R.
