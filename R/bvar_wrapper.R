#'Markov Chain Monte Carlo Sampling for Bayesian Vectorautoregressions
#'
#'\code{bvar} simulates from the joint posterior distribution of the parameters
#'and latent variables and returns the posterior draws.
#'
#'The VAR(p) model is of the following form: \eqn{ \boldsymbol{y}^\prime_t = \boldsymbol{\iota}^\prime +
#'\boldsymbol{x}^\prime_t\boldsymbol{\Phi} + \boldsymbol{\epsilon}^\prime_t}, where
#'\eqn{\boldsymbol{y}_t} is a \eqn{M}-dimensional vector of dependent variables
#'and \eqn{\boldsymbol{\epsilon}_t} is the error term of the same dimension.
#'\eqn{\boldsymbol{x}_t} is a \eqn{K=pM}-dimensional vector containing
#'lagged/past values of the dependent variables \eqn{\boldsymbol{y}_{t-l}} for
#'\eqn{l=1,\dots,p} and \eqn{\boldsymbol{\iota}} is a constant term (intercept)
#'of dimension \eqn{M\times 1}. The reduced-form coefficient matrix
#'\eqn{\boldsymbol{\Phi}} is of dimension \eqn{K \times M}.
#'
#'\code{bvar} offers two different specifications for the errors: The user can
#'choose between a factor stochastic volatility structure or a cholesky
#'stochastic volatility structure. In both cases the disturbances
#'\eqn{\boldsymbol{\epsilon}_t} are assumed to follow a \eqn{M}-dimensional
#'multivariate normal distribution with zero mean and variance-covariance matrix
#'\eqn{\boldsymbol{\Sigma}_t}. In case of the
#'cholesky specification \eqn{\boldsymbol{\Sigma}_t = \boldsymbol{U}^{\prime -1} \boldsymbol{D}_t
#'\boldsymbol{U}^{-1}}, where \eqn{\boldsymbol{U}^{-1}} is upper unitriangular (with ones on
#'the diagonal). The diagonal matrix \eqn{\boldsymbol{D}_t} depends upon latent
#'log-variances, i.e. \eqn{\boldsymbol{D}_t=diag(exp(h_{1t}),\dots,
#'exp(h_{Mt})}. The log-variances follow a priori independent autoregressive
#'processes \eqn{h_{it}\sim N(\mu_i + \phi_i(h_{i,t-1}-\mu_i),\sigma_i^2)} for
#'\eqn{i=1,\dots,M}. In case of the factor structure,
#'\eqn{\boldsymbol{\Sigma}_t = \boldsymbol{\Lambda} \boldsymbol{V}_t \boldsymbol{\Lambda}^\prime +
#'\boldsymbol{G}_t}. The diagonal matrices \eqn{\boldsymbol{V}_t} and
#'\eqn{\boldsymbol{G}_t} depend upon latent log-variances, i.e.
#'\eqn{\boldsymbol{G}_t=diag(exp(h_{1t}),\dots, exp(h_{Mt})} and
#'\eqn{\boldsymbol{V}_t=diag(exp(h_{M+1,t}),\dots, exp(h_{M+r,t})}. The
#'log-variances
#'follow a priori independent autoregressive processes \eqn{h_{it}\sim N(\mu_i +
#'\phi_i(h_{i,t-1}-\mu_i),\sigma_i^2)} for \eqn{i=1,\dots,M} and
#'\eqn{h_{M+j,t}\sim N(\phi_ih_{M+j,t-1},\sigma_{M+j}^2)} for \eqn{j=1,\dots,r}.
#'
#'@param data Data matrix (can be a time series object). Each of \eqn{M} columns
#'  is assumed to contain a single time-series of length \eqn{T}.
#'@param lags Integer indicating the order of the VAR, i.e. the number of lags
#'  of the dependent variables included as predictors.
#'@param draws single integer indicating the number of draws after the burnin
#'@param burnin single integer indicating the number of draws discarded as
#'  burnin
#'@param thin single integer. Every \eqn{thin}th draw will be stored. Default is
#'  \code{thin=1L}.
#'@param prior_intercept Either \code{prior_intercept=FALSE} and no constant
#'  term (intercept) will be included. Or a numeric vector of length \eqn{M}
#'  indicating the (fixed) prior standard deviations on the constant term. A
#'  single number will be recycled accordingly. Default is
#'  \code{prior_intercept=10}.
#'@param prior_trend Either \code{prior_trend=FALSE} and no trend term will be
#'  included. Or a numeric vector of length \eqn{M} indicating the (fixed) prior
#'  standard deviations on the trend term. A single number will be recycled
#'  accordingly. Default is \code{prior_trend=FALSE}.
#'@param season single integer greater than 1 indicating the frequency when
#'  seasonal dummy variables are included .
#'@param prior_season Either \code{prior_season=FALSE} and no seasonal dummy
#'  variables will be included. Or a matrix of dimension
#'  `c(season-prior_intercept>0,M)` indicating the (fixed) prior standard
#'  deviations on the seasonal terms. A single number will be recycled
#'  accordingly. Default is \code{prior_season=FALSE}.
#'@param prior_phi \code{bayesianVARs_prior_phi} object specifying prior for the
#'  reduced form VAR coefficients. Best use constructor
#'  \code{\link{specify_prior_phi}}.
#'@param prior_sigma \code{bayesianVARs_prior_sigma} object specifying prior for
#'  the variance-covariance matrix of the VAR. Best use constructor
#'  \code{\link{specify_prior_sigma}}.
#'@param sv_keep String equal to \code{"all"} or \code{"last"}. In case of
#'  \code{sv_keep = "last"}, the default, only draws for the very last
#'  log-variance \eqn{h_T} are stored.
#'@param expert_huge logical value indicating whether to use a specific
#'  algorithm for huge VARs. Only possible if a factor structure for the errors
#'  is specified. See section MCMC algorithm below for more details.
#'@param abs_floor single numeric greater or equal to zero indicating the
#'  threshold to that certain parameter draws, e.g. the VAR coefficients, with
#'  magnitude below are raised to (preserving the sign if possible). Exact zeros
#'  are raised to `abs_floor`. This can prevent numerical issues if heavy
#'  shrinkage is enforced.
#'@param quiet logical value indicating whether information about the progress
#'  during sampling should be displayed during sampling (default is
#'  \code{TRUE}).
#'@param startvals `bayesianVARs_startvals` object. Best use constructor
#'  [get_startvals()].
#'
#'@section MCMC algorithm: To sample efficiently the reduced-form VAR
#'  coefficients assuming a **factor structure for the errors**, the equation
#'  per equation algorithm in Kastner & Huber (2020) is implemented. The factor
#'  structure has the advantage that an algorithm for sampling from
#'  high-dimensional Gaussian distributions can be exploited by setting
#'  `expert_huge = TRUE`. However, this speeds up computations only if \eqn{K >
#'  T}, i.e. the number of coefficients per equations exceeds the number of
#'  observations. All parameters and latent variables associated with the
#'  factor-structure are sampled using package
#'  \code{\link[factorstochvol]{factorstochvol-package}}'s function `update_fsv`
#'  callable on the C-level only.
#'
#'  To sample efficiently the reduced-form VAR coefficients, assuming a
#'  **cholesky-structure for the errors**, the corrected triangular algorithm in
#'  Carriero et al. (2021) is implemented. The SV parameters and latent
#'  variables are sampled using package \code{\link[stochvol]{stochvol}}'s
#'  \code{\link[stochvol]{update_fast_sv}} function. The precision parameters,
#'  i.e. the free off-diagonal elements in \eqn{\boldsymbol{U}}, can be sampled
#'  using Bayesian linear regression methods, see Cogley and Sargent (2005).
#'
#'@references  Gruber, L. and Kastner, G. (2025). Forecasting macroeconomic data
#'  with Bayesian VARs: Sparse or dense? It depends! \emph{International Journal
#'  of Forecasting}. \doi{10.1016/j.ijforecast.2025.02.001}.
#'
#'@references  Kastner, G. and Huber, F. Sparse (2020). Bayesian vector
#'  autoregressions in huge dimensions. \emph{Journal of Forecasting}.
#'  \bold{39}, 1142--1165, \doi{10.1002/for.2680}.
#'
#'@references Kastner, G. (2019). Sparse Bayesian Time-Varying Covariance
#'  Estimation in Many Dimensions \emph{Journal of Econometrics}, \bold{210}(1),
#'  98--115, \doi{10.1016/j.jeconom.2018.11.007}.
#'
#'@references Carriero, A. and Chan, J. and  Clark, T. E. and Marcellino, M.
#'  (2021). Corrigendum to “Large Bayesian vector autoregressions with
#'  stochastic volatility and non-conjugate priors” \[J. Econometrics 212 (1)
#'  (2019) 137–154\]. \emph{Journal of Econometrics},
#'  \doi{10.1016/j.jeconom.2021.11.010}.
#'
#'@references Cogley, S. and Sargent, T. (2005). Drifts and volatilities:
#'  monetary policies and outcomes in the post WWII US. \emph{Review of Economic
#'  Dynamics}, \bold{8}, 262--302, \doi{10.1016/j.red.2004.10.009}.
#'
#'@references Hosszejni, D. and Kastner, G. (2021). Modeling Univariate and
#'  Multivariate Stochastic Volatility in R with stochvol and factorstochvol.
#'  \emph{Journal of Statistical Software}, \emph{100}, 1–-34.
#'  \doi{10.18637/jss.v100.i12}.
#'
#'@seealso
#'* Helpers for prior configuration: [specify_prior_phi()], [specify_prior_sigma()].
#'* Plotting: [`plot.bayesianVARs_bvar()`].
#'* Extractors: [`coef.bayesianVARs_bvar()`], [`vcov.bayesianVARs_bvar()`].
#'* 'stable' bvar: [stable_bvar()].
#'* summary method: [`summary.bayesianVARs_bvar()`].
#'* predict method: [`predict.bayesianVARs_bvar()`].
#'* fitted method: [`fitted.bayesianVARs_bvar()`].
#'
#'@return An object of type `bayesianVARs_bvar`, a list containing the following
#'  objects:
#'* `PHI`: A `bayesianVARs_coef` object, an array, containing the posterior draws
#'  of the VAR coefficients (including the intercept).
#'* `U`: A `bayesianVARs_draws` object, a matrix, containing the posterior draws
#'  of the contemporaneous coefficients (if cholesky decomposition for sigma is
#'  specified).
#'* `logvar`: A `bayesianVARs_draws` object containing the log-variance draws.
#'* `sv_para`: A `baysesianVARs_draws` object containing the posterior draws of
#'  the stochastic volatility related parameters.
#'* `phi_hyperparameter`: A matrix containing the posterior draws of the
#'  hyperparameters of the conditional normal prior on the VAR coefficients.
#'* `u_hyperparameter`: A matrix containing the posterior draws of the
#'  hyperparameters of the conditional normal prior on U (if cholesky
#'  decomposition for sigma is specified).
#'* `bench`: `proc_time` object containing the run time of the sampler.
#'* `V_prior`: An array containing the posterior draws of the variances of the
#'  conditional normal prior on the VAR coefficients.
#'* `facload`: A `bayesianVARs_draws` object, an array, containing draws from the
#'  posterior distribution of the factor loadings matrix (if factor
#'  decomposition for sigma is specified).
#'* `fac`: A `bayesianVARs_draws` object, an array, containing factor draws from
#'  the posterior distribution (if factor decomposition for sigma is specified).
#'* `Y`: Matrix containing the dependent variables used for estimation.
#'* `X` matrix containing the lagged values of the dependent variables, i.e.
#'  the covariates.
#'* `lags`: Integer indicating the lag order of the VAR.
#'* `intercept`: Logical indicating whether a constant term is included.
#'* `heteroscedastic` logical indicating whether heteroscedasticity is assumed.
#'* `Yraw`: Matrix containing the dependent variables, including the initial
#'  'lags' observations.
#'* `Traw`: Integer indicating the total number of observations.
#'* `sigma_type`: Character specifying the decomposition of the
#'  variance-covariance matrix.
#'* `datamat`: Matrix containing both 'Y' and 'X'.
#'* `config`: List containing information on configuration parameters.
#'@export
#'
#'@examples
#' # Access a subset of the usmacro_growth dataset
#' data <- usmacro_growth[,c("GDPC1", "CPIAUCSL", "FEDFUNDS")]
#'
#' # Estimate a model
#' mod <- bvar(data, sv_keep = "all", quiet = TRUE)
#'
#' # Plot
#' plot(mod)
#'
#' # Summary
#' summary(mod)
#'
bvar <- function(data,
                 lags=1L,
                 draws=1000L,
                 burnin=1000L,
                 thin = 1L,
                 prior_intercept = 10,
                 prior_trend = FALSE,
                 season = NULL,
                 prior_season = FALSE,
                 prior_phi = specify_prior_phi(data = data, lags = lags, prior = "HS"),
                 prior_sigma = specify_prior_sigma(data = data, type = "factor", quiet = TRUE),
                 sv_keep = "last",
                 expert_huge = FALSE,
                 abs_floor = 1e-100,
                 quiet=FALSE,
                 startvals = get_startvals(prior_phi, prior_sigma, 
                                           prior_intercept, 
                                           prior_trend,
                                           ifelse(!is.null(season) & 
                                                    is.numeric(prior_season), 
                                                  season, 0),
                                           data)
                      ){


# Data preliminaries ------------------------------------------------------

  # M: number of variables,
  # Tobs: number of observations used for estimation,
  # K: number of covariates per equation (without intercepts!!!),
  # n: number of VAR coefficients (without intercepts!!!),
  # Y: data without first lags observations,
  # X: lagged values of data

  thin <- as.integer(thin)
  if(thin<1) stop("Argument 'thin' must be an integer greater than 0!")
  draws <- as.integer(draws)
  burnin <- as.integer(burnin)
  if(!sv_keep%in%c("last", "all")){
    stop("Argument 'sv_keep' must be one of 'last' or 'all'.")
  }

  lags <- as.integer(lags)
  M <- ncol(data)
  K <- lags*M
  Traw <- nrow(data)
  Y_tmp <- as.matrix(data)
  if (any(is.na(Y_tmp))){
    stop("NAs in data.")
  }
  if (ncol(Y_tmp) < 2) {
    stop("The matrix 'data' should contain at least two variables.")
  }
  if (is.null(colnames(Y_tmp))) {
    colnames(Y_tmp) <- paste("y", 1:ncol(Y_tmp), sep = "")
    warning(paste("No column names supplied in data, using:",
                  paste(colnames(Y_tmp), collapse = ", "), ", instead."))
  }
  colnames(Y_tmp) <- make.names(colnames(Y_tmp))
  # embed: get lagged values
  X <- embed(Y_tmp, dimension = lags + 1)[, -(1:M)]
  if(lags > 0L){
    colnames(X) <- paste0(colnames(Y_tmp), ".l", sort(rep(1:lags,M)))
  }
  
  if(is.logical(prior_intercept)){
    if(any(prior_intercept == TRUE)){
      stop(paste0("Argument 'prior_intercept' must be one of 'FALSE', a single numeric greater than 0, or a vector of length M."))
    }
    intercept <- FALSE
    priorIntercept <- vector("numeric")
  }else{
    if(any(prior_intercept<0)){
      stop("'prior_intercept' can be either 'FALSE' or must be strictly positive!")
    }
    # prior_intercept <- prior_intercept^2 # transform to variances
    priorIntercept <- prior_intercept^2 # cpp expects variances
    if(length(prior_intercept)==1L){
      priorIntercept <- rep(priorIntercept, M)
    }else if(length(prior_intercept)==M){
      priorIntercept <- priorIntercept
    }else{
      stop(paste0("Argument 'prior_intercept' must be one of 'FALSE', a single numeric greater than 0, or a vector of length ", M, "."))
    }
    
    intercept <- TRUE
  }
  
  if(is.numeric(prior_intercept)){
    if(any(prior_intercept>0)){
      X <- cbind(X,1)
      colnames(X)[ncol(X)] <- c("intercept")
    }
  }
  
  if(is.logical(prior_trend)){
    if(any(prior_trend == TRUE)){
      stop(paste0("Argument 'prior_trend' must be one of 'FALSE', a single numeric greater than 0, or a vector of length M."))
    }
    trend <- FALSE
    priorTrend <- vector("numeric")
  }else{
    if(any(prior_trend<0)){
      stop("'prior_trend' can be either 'FALSE' or must be strictly positive!")
    }
    # prior_intercept <- prior_intercept^2 # transform to variances
    priorTrend <- prior_trend^2 # cpp expects variances
    if(length(prior_trend)==1L){
      priorTrend <- rep(priorTrend, M)
    }else if(length(prior_trend)==M){
      priorTrend <- priorTrend
    }else{
      stop(paste0("Argument 'prior_trend' must be one of 'FALSE', a single numeric greater than 0, or a vector of length ", M, "."))
    }
    
    trend <- TRUE
  }
  
  if(is.numeric(prior_trend)){
    X <- cbind(X,(lags+1):Traw)
    colnames(X)[ncol(X)] <- c("trend")
  }
  
  if(is.logical(prior_season)){
    if(any(prior_season == TRUE)){
      stop(paste0("Argument 'prior_season' must be one of 'FALSE', a single numeric greater than 0, or a vector of length M."))
    }
    isSeason <- FALSE
    priorSeason <- matrix(0, 1L, 1L)
    season <- 0L
  }else{
    if(any(prior_season<0)){
      stop("'prior_season' can be either 'FALSE' or must be strictly positive!")
    }
    if(is.null(season)){
      stop("'prior_season' specified, but no 'season' supplied!")
    } else {
      if(length(season)!=1) {
        stop("'if(!is.null(season)', 'season' must be a single integer!")
      }
      season <- as.integer(season)
      if(season<1L) {
        stop("if specified, 'season' must be greater equal than 1.")
      }
      dummies <- diag(season)
      dummies <- dummies[rep_len(1:season, nrow(X)),,drop=FALSE]
      if(intercept){
        dummies <- dummies[,-season, drop=FALSE]
      }
      if(ncol(dummies)>=1L){
        colnames(dummies) <- paste0("s", 1:ncol(dummies))  
      }
      X <- cbind(X, dummies)
    }
    priorSeason <- prior_season^2 # cpp expects variances
    if(length(prior_season)==1L){
      priorSeason <- matrix(priorSeason, season - intercept, M)
    }else if(is.matrix(prior_season)){
      if(dim(prior_season) != c(as.integer(season - intercept), M)) {
        stop("'prior_season' has wrong dimensions!")
      }
      priorSeason <- prior_season
    }else{
      stop(paste0("Argument 'prior_season' must be one of 'FALSE', a single numeric greater than 0, or a matrix of dim c(", season-intercept,",", M, ")."))
    }
    isSeason <- TRUE
  }
  
  Y <- if(lags > 0L) Y_tmp[-c(1:lags), ] else Y_tmp

  Tobs <- Traw - lags
  n <- K*M

# Input checks ------------------------------------------------------------

  # if(!inherits(prior_phi, "bayesianVARs_prior_phi")){
  #   stop("Argument 'prior_phi' must be of class 'bayesianVARs_prior_phi'. Please use helper function 'specify_prior_phi()'!")
  # }
  prior_phi <- validate_baysesianVARs_prior_phi(prior_phi)
  if(prior_phi[["general_settings"]][["M"]] != M) stop(paste0("Object 'prior_phi' is specified for ", prior_phi[["general_settings"]][["M"]], "time series. 'data', however, consists of ", M, "time series!"))
  if(prior_phi[["general_settings"]][["lags"]] != lags) stop("Lag-length 'lags' does not coincide with lag-length specified in object 'prior_phi'!")

  # if(!inherits(prior_sigma, "bayesianVARs_prior_sigma")){
  #   stop("Argument 'prior_sigma' must be of class 'bayesianVARs_prior_sigma'. Please use helper function 'specify_prior_sigma()'!")
  # }
  prior_sigma <- validate_baysesianVARs_prior_sigma(prior_sigma)
  if(prior_sigma[["general_settings"]][["M"]] != M){
    stop(paste0("'prior_sigma' is specified for ", prior_sigma[["general_settings"]][["M"]], " timeseries. 'data', however, consits of ",M," timeseries!"))
  }
  if(!inherits(startvals, "bayesianVARs_startvals")){
    stop("Argument 'startvals' must be of class 'bayesianVARs_startvals'. Please use helper function 'get_startvals()'!")
  }
  
  startvals <- validate_bayesianVARs_startvals(startvals)
  
  if(expert_huge & prior_sigma[["prior_sigma_cpp"]][["type"]] != "factor" & !quiet){
    cat("'expert_huge=TRUE' ignored. This setting is only available for a factor specification for the errors. See '?specify_prior_sigma'.\n")
  }
  
  if(!expert_huge & prior_sigma[["prior_sigma_cpp"]][["type"]] == "factor" & (K+(prior_intercept>0))>= (1.2*Tobs) & !quiet) {
    cat("Consider setting 'expert_huge=TRUE', because number of covariates per equation is larger that number of observations!\n")
  }
  
  if(length(abs_floor)!=1) {
    stop("'abs_floor' must be a single numeric greater or equal to 0!")
  } else {
    if(!is.numeric(abs_floor) | abs_floor < 0) {
      stop("'abs_floor' must be a single numeric greater or equal to 0!")
    }
  }

# prior_intercept ---------------------------------------------------------

  # if(is.logical(prior_intercept)){
  #   if(any(prior_intercept == TRUE)){
  #     stop(paste0("Argument 'prior_intercept' must be one of 'FALSE', a single numeric greater than 0, or a vector of length M."))
  #   }
  #   intercept <- FALSE
  #   priorIntercept <- vector("numeric")
  # }else{
  #   # prior_intercept <- prior_intercept^2 # transform to variances
  #   priorIntercept <- prior_intercept^2 # cpp expects variances
  #   if(length(prior_intercept)==1L){
  #     priorIntercept <- rep(priorIntercept, M)
  #   }else if(length(prior_intercept)==M){
  #     priorIntercept <- priorIntercept
  #   }else{
  #     stop(paste0("Argument 'prior_intercept' must be one of 'FALSE', a single numeric greater than 0, or a vector of length ", M, "."))
  #   }
  # 
  #   intercept <- TRUE
  # }
  PHI0 <- matrix(0, K+intercept+trend+isSeason*(season-intercept), M) # prior mean of intercept is 0
  if(lags>0L){
    PHI0[1:K,] <- prior_phi[["general_settings"]][["PHI0"]] 
  }
# return(list(intercept=intercept, trend=trend, isSeason = isSeason, priorIntercept = priorIntercept,
#             priorTrend = priorTrend, priorSeason = priorSeason, season = season, PHI0 = PHI0))

# prior_phi adjustments for empirical priors ------------------------------

  #? move computations (in case of SSVS_semiautomatic) to specify_prior_phi(): no, because specify_prior_phi() is independent of prior_intercept
  if(prior_phi[["prior_phi_cpp"]][["prior"]] == "SSVS" & prior_phi[["general_settings"]][["SSVS_semiautomatic"]]){
    # Note: if startvals are provided and if(!prior_phi[["general_settings"]][["SSVS_semiautomatic"]]) then
    # the following computations are redundant

    # Posterior mean of a flat conjugate Normal inverse Wishart prior
    # exists even when OLS estimate does not exist (in situations where Tobs < K)
    # N(0, 10^3) on PHI, and invWish(I, M+2) on Sigma
    XX <- crossprod(X)
    K_plus <- ncol(X)
    if(K_plus > 0L){
      V_post_flat <- chol2inv(chol(diag(1/rep(10^3, K_plus), nrow = K_plus) + XX))
    }
    PHI_flat <- if(K_plus > 0L) {
      V_post_flat %*% (diag(1/rep(10^3, K_plus), nrow = K_plus)%*%PHI0 + crossprod(X,Y))
    } else {
      matrix(0, 0, M)
    }
    S_post <- diag(M) + crossprod(Y - X%*%PHI_flat) + crossprod((PHI_flat - PHI0),
      diag(1/rep(10^3, K_plus), nrow = K_plus) )%*% (PHI_flat - PHI0)
    Sigma_flat <- (S_post)/(M +2 + Tobs - M - 1)

    # standard errors of flat phi posterior estimates, except those of deterministic terms
    sigma_phi <- matrix(sqrt( rep(diag(Sigma_flat), each = K) * rep(diag(V_post_flat[1:K, 1:K]), M)), K, M)
    if(length(sigma_phi)!=lags*M^2){
      stop(paste0(length(sigma_phi), " length(sigma_phi)!= lags*M^2"))
    }
    # scale tau
    prior_phi[["prior_phi_cpp"]][["SSVS_tau0"]] <- prior_phi[["general_settings"]][["SSVS_c0"]]*sigma_phi
    prior_phi[["prior_phi_cpp"]][["SSVS_tau1"]] <- prior_phi[["general_settings"]][["SSVS_c1"]]*sigma_phi
    prior_phi <- validate_baysesianVARs_prior_phi(prior_phi)
  }
  if(prior_phi[["prior_phi_cpp"]][["prior"]] == "HMP"){
    sigma_sq <- MP_sigma_sq(data, 6)
    # prepare prior variances down to lambdas
    prior_phi[["prior_phi_cpp"]][["V_i_prep"]] <- MP_V_prior_prep(sigma_sq, K, M, FALSE) # FALSE, because prior on intercept is always treated independently!
    prior_phi <- validate_baysesianVARs_prior_phi(prior_phi)
  }

  if(!quiet){
    cat("Calling MCMC sampler for a ", prior_sigma[["prior_sigma_cpp"]][["type"]],
        "-VAR(",lags,") for ",M, " series of length ", Traw, ".\n", sep = "")
    flush.console()
  }

  bench <- system.time(res <- bvar_cpp(Y,
                                       X,
                                       M,
                                       Tobs,
                                       K,
                                       draws,
                                       burnin,
                                       thin,
                                       sv_keep,
                                       intercept,
                                       priorIntercept,
                                       trend,
                                       priorTrend,
                                       isSeason,
                                       season,
                                       priorSeason,
                                       PHI0,
                                       prior_phi[["prior_phi_cpp"]],
                                       prior_sigma[["prior_sigma_cpp"]],
                                       startvals,
                                       !quiet,
                                       expert_huge,
                                       abs_floor
  ))

  res[["bench"]] <- bench
  dimnames(res[["PHI"]])[1] <- list(colnames(X))
  dimnames(res[["PHI"]])[2] <- list(colnames(Y))

  res[["fac"]] <- aperm(res[["fac"]], c(2,1,3))
  res[["Y"]] <- Y
  res[["X"]] <- X
  res[["Yraw"]] <- Y_tmp
  res[["Traw"]] <- Traw
  res[["datamat"]] <- data.frame(cbind(Y, X))
  res[["config"]] <- list(draws = draws, burnin = burnin, thin = thin,
                          sv_keep = sv_keep, prior_phi = prior_phi,
                          prior_sigma = prior_sigma, prior_intercept = prior_intercept,
                          prior_trend = prior_trend, season = season, 
                          prior_season = prior_season,
                          lags = lags, expert_huge = expert_huge, abs_floor = abs_floor)
  class(res[["PHI"]]) <- c("bayesianVARs_coef", "bayesianVARs_draws")
  class(res[["U"]]) <- "bayesianVARs_draws"
  class(res[["facload"]]) <- "bayesianVARs_draws"
  class(res[["fac"]]) <- "bayesianVARs_draws"
  class(res[["logvar"]]) <- "bayesianVARs_draws"
  res[["phi_para"]] <- lapply(res[["phi_para"]], function (x) {
    class(x) <- "bayesianVARs_draws"
    x
  })
  res[["sigma_para"]][["U"]] <- lapply(res[["sigma_para"]][["U"]], function (x) {
    class(x) <- "bayesianVARs_draws"
    x
  })
  res[["sigma_para"]][["facload"]] <- lapply(res[["sigma_para"]][["facload"]], function (x) {
    class(x) <- "bayesianVARs_draws"
    x
  })
  class(res[["sigma_para"]][["sv_para"]]) <- "bayesianVARs_draws"
  class(res[["lastdraw"]]) <- c("bayesianVARs_lastdraw", "bayesianVARs_startvals")
  class(res) <- "bayesianVARs_bvar"
  if(prior_phi[["prior_phi_cpp"]][["stable"]]){
    class(res) <- c(oldClass(res), "bayesianVARs_bvar_stable")
  }
  res
}

#' Update MCMC-chain obtained via bvar()
#'
#' `update_bvar()` simulates from the joint posterior distribution of the
#' parameters and latent variables using the latest state of an existing
#' `bayesianVARs_bvar` object obtained via [bvar()] as starting values and
#' returns the posterior draws.
#'
#' @param object `bayesianVARs_bvar` object obtained via [bvar()].
#' @param draws single integer indicating the number of draws.
#' @param quiet logical value indicating whether information about the progress
#'   during sampling should be displayed during sampling.
#'
#' @returns An object of type 'bayesianVARs_bvar', see [bvar()].
#' @export
#'
#' @examples
#' # Access a subset of the usmacro_growth dataset
#' data <- usmacro_growth[,c("GDPC1", "CPIAUCSL", "FEDFUNDS")]
#'
#' # Estimate a model
#' mod <- bvar(data, draws = 10L, burnin = 0L, quiet = TRUE)
#' 
#' # Update model
#' mod_new <- update_bvar(mod, draws = 10L, quiet = TRUE)
#' 
update_bvar <- function(object, draws = 1000L, quiet = FALSE) {
  if(!inherits(object, "bayesianVARs_bvar")){
    stop("'object' must be of type 'bayesianVARs_bvar', see '?bvar()'!")
  }
  data <- object[["Yraw"]]
  p <- object[["config"]][["lags"]]
  thin <- object[["config"]][["thin"]]
  prior_intercept <- object[["config"]][["prior_intercept"]]
  prior_trend <- object[["config"]][["prior_trend"]]
  season <- object[["config"]][["season"]]
  prior_season <- object[["config"]][["prior_season"]]
  prior_phi <- object[["config"]][["prior_phi"]]
  prior_sigma <- object[["config"]][["prior_sigma"]]
  sv_keep <- object[["config"]][["sv_keep"]]
  expert_huge <- object[["config"]][["expert_huge"]]
  abs_floor <- object[["config"]][["abs_floor"]]
  res <- bvar(data = data, lags = p, draws = draws, burnin = 0L, thin = thin,
              prior_intercept = prior_intercept, prior_trend = prior_trend,
              season = season, prior_season = prior_season, prior_phi = prior_phi,
              prior_sigma = prior_sigma, sv_keep = sv_keep, expert_huge = expert_huge,
              abs_floor = abs_floor, quiet = quiet, startvals = object[["lastdraw"]])
  res
}

#' Extract or Replace Parts of a bayesianVARs_draws object
#'
#' Extract or replace parts of a `bayesianVARs_draws` object.
#'
#' @param x An object of type `bayesianVARs_draws`.
#' @param i indices
#' @param j indices
#' @param ... further indices
#'
#' @return An object of type `bayesianVARs_draws`.
#' @export
#'
#' @examples
#' # Access a subset of the usmacro_growth dataset
#' data <- usmacro_growth[,c("GDPC1", "CPIAUCSL", "FEDFUNDS")]
#'
#' # Estimate a model
#' mod <- bvar(data, sv_keep = "all", quiet = TRUE)
#'
#' # Extract coefficients, which are of class bayesianVARs_draws
#' phi <- coef(mod)
#' phi[1,1,1]
`[.bayesianVARs_draws` <- function(x, i, j, ...){
  structure(NextMethod(), class = "bayesianVARs_draws")
}

#' Extract or Replace Parts of a bayesianVARs_coef object
#'
#' Extract or replace parts of a `bayesianVARs_coef` object.
#'
#' @param x An object of type `bayesianVARs_coef`.
#' @param i indices
#' @param j indices
#' @param ... further indices
#'
#' @return An object of type `bayesianVARs_coef`.
#' @export
#'
#' @examples
#' # Access a subset of the usmacro_growth dataset
#' data <- usmacro_growth[,c("GDPC1", "CPIAUCSL", "FEDFUNDS")]
#'
#' # Estimate a model
#' mod <- bvar(data, sv_keep = "all", quiet = TRUE)
#'
#' # Extract coefficients, which are of class bayesianVARs_coef
#' phi <- coef(mod)
#' phi[1,1,1]
`[.bayesianVARs_coef` <- function(x, i, j, ...){
  structure(NextMethod(), class = c("bayesianVARs_coef", "bayesianVARs_draws"))
}

#' Stable posterior draws
#'
#' `stable_bvar()` detects and discards all posterior draws of an
#' \code{bayesianVARs_bvar} object that do not fulfill the stability condition:
#' A VAR(p) model is considered as stable only if all eigenvalues of the
#' companion form matrix lie inside the unit circle, i.e. have modulus less than
#' 1, see Lütkepohl (2005).
#'
#' @param object A \code{bayesianVARs_bvar} object obtained via [`bvar()`].
#' @param lim positive numerical less-than or equal to 1. Posterior draws for
#'   which all eigenvalues of the companion form matrix have modulus less than
#'   `lim` are kept and the remaining ones are discarded.
#' @param quiet logical indicating whether informative output should be omitted.
#'
#' @references Lütkepohl, H. (2005). Stable Vector Autoregressive Processes. In:
#'   New Introduction to Multiple Time Series Analysis. Springer, Berlin,
#'   Heidelberg. \doi{doi.org/10.1007/978-3-540-27752-1_2}.
#'
#' @return An object of type `bayesianVARs_bvar`.
#' @export
#'
#' @examples
#' # Access a subset of the usmacro_growth dataset
#' data <- usmacro_growth[,c("GDPC1", "CPIAUCSL", "FEDFUNDS")]
#'
#' # Estimate a model
#' mod <- bvar(data, sv_keep = "all", quiet = TRUE)
#'
#' # Discard "unstable" draws
#' stable_mod <- stable_bvar(mod)
#' 
stable_bvar <- function(object, lim = 1, quiet = FALSE){
  
  if(lim < 0 | lim > 1){
    stop("'lim' must be a positive value less-than or equal to 1.")
  }
  
  draws <- dim(object[["PHI"]])[3]

  if(!quiet){
    cat("Original 'bayesianVARs_bvar' object consists of",draws, "posterior draws.\n")
  }

  stable_indicator <- vapply(
    seq.int(draws), FUN = function(i) {
      comp <- get_companion(object[["PHI"]][,,i])
      bool <- if(max(Mod(eigen(comp, only.values = TRUE)[["values"]]))<lim) TRUE else FALSE
      bool
    },
    FUN.VALUE = logical(1L)
  )
  if(!quiet){
    cat("Detected",sum(!stable_indicator), "unstable draws.\n")
  }

  object[["PHI"]] <- subset_last(object[["PHI"]], stable_indicator, draws)
  object[["U"]] <- subset_last(object[["U"]], stable_indicator, draws)
  object[["facload"]] <- subset_last(object[["facload"]], stable_indicator, draws)
  object[["fac"]] <- subset_last(object[["fac"]], stable_indicator, draws)
  object[["logvar"]] <- subset_last(object[["logvar"]], stable_indicator, draws)
  object[["phi_para"]] <- lapply(object[["phi_para"]], subset_last, i = stable_indicator, expected = draws)
  object[["sigma_para"]][["facload"]] <- lapply(object[["sigma_para"]][["facload"]], subset_last, i = stable_indicator, expected = draws)
  object[["sigma_para"]][["U"]] <- lapply(object[["sigma_para"]][["U"]], subset_last, i = stable_indicator, expected = draws)
  object[["sigma_para"]][["sv_para"]] <- subset_last(object[["sigma_para"]][["sv_para"]], stable_indicator, draws)

  if(!quiet){
    cat("Remaining draws: ",dim(object[["PHI"]])[3], "!\n", sep = "")
  }
  
  if(!inherits(object, "bayesianVARs_bvar_stable")) {
    class(object) <- c(oldClass(object), "bayesianVARs_bvar_stable")
  }  
  object
}
