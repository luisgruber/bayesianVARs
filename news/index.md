# Changelog

## bayesianVARs (development version)

- new feature: possibility of including trend and seasonal dummy
  variables in
  [`bvar()`](https://luisgruber.github.io/bayesianVARs/reference/bvar.md).
- new feature:
  [`update_bvar()`](https://luisgruber.github.io/bayesianVARs/reference/update_bvar.md)
  updates MCMC-chain from existing `bayesianVARs_bvar`-object.
- new feature: `bvar(..., prior_phi)` with
  `prior_phi <- specify_prior_phi(..., stable=TRUE)` samples from the
  posterior under a prior restricted to the ‘stable’ parameter space.
- new feature: possibility of estimating a VAR(0) (VAR with zero lags)
  and of specifying 0 factors for the factor error specification.
- improved robustness of sampling algorithms, especially the sampling
  from the full conditional multivariate normal posterior of the
  coefficients (smarter inversion of precision)
  - for the rare case that the algorithm still fails,
    `bvar(..., abs_floor)` can be increased to prevent numerical issues
    if heave shrinkage is enforced.
- new tests
- improved error handling; among other things replaced Rf_error() with
  Rcpp::stop().
- some restructuring of underlying cpp code

## bayesianVARs 0.1.8

CRAN release: 2026-02-19

- fixed CRAN check (memory access) issues. Thanks to Brian Ripley for
  pointing them out.

## bayesianVARs 0.1.7

- fixed CRAN check issues. Thanks to Brian Ripley for pointing them out.

## bayesianVARs 0.1.6

CRAN release: 2026-01-28

- Welcome Stefan Haan as contributor to the package!
- bayesianVARs now features impulse response functions via irf(). Thanks
  to Stefan for taking care of this!
- bvar() now formally can estimate ‘huge’ VARs in combination with a
  factor specification on the errors by setting ‘expert_huge=TRUE’.
- Underlying ‘cpp’ functions of bvar(), predict() and vcov() now return
  Rcpp objects instead of arma objects. Efficiency gains only measurable
  in huge dimensions!
- new additional unit tests (bayesianVARs/test/testthat)
- internal restructuring of specify_prior_phi() and
  specify_prior_sigma(), for users of bayesianVARs nothing changes
- Updated references in DESCRIPTION, vignette and function
  documentations.

## bayesianVARs 0.1.5

CRAN release: 2024-11-13

- Bug fix which makes estimation possible of a VAR with factor
  stochastic volatility structure on the errors with the restriction
  that the loadings matrix has zeros above the diagonal. Thanks to
  Stefan Haan for reporting the bug.

## bayesianVARs 0.1.4

CRAN release: 2024-09-06

- For consistency with other functions, from now on prior_intercept in
  bvar() specifies standard deviations instead of variances.
- Bug fix concerning ‘additional check’ valgrind. Seems to pass the
  check now. Thanks to Brian Ripley for reporting the bug.

## bayesianVARs 0.1.3

CRAN release: 2024-06-25

- bugfix concerning VAR with factor structure on errors with
  homoscedastic factors.

## bayesianVARs 0.1.2

CRAN release: 2024-01-20

- Added minimum version to factorstochvol in the Imports field of the
  DESCRIPTION file in order to avoid unnecessary building errors. Thanks
  to Sergey Fedorov for pointing this out.
- vcov.bayesianVARs_bvar method now can be specified for specific
  time-points.
- bugfix in cpp function which constructs variance-covariance matrices.
  If a Cholesky structure for the errors had been specified, exported
  functions such as vcov, predict and fitted were affected.

## bayesianVARs 0.1.1

CRAN release: 2024-01-17

- Fixed clang-UBSAN issue.
- Fixed undefined figure references in vignette.

## bayesianVARs 0.1.0

CRAN release: 2024-01-13

- Initial CRAN submission.
