#include "utilities_cpp.h"

//https://gallery.rcpp.org/articles/dmvnorm_arma/
static double const log2pi = std::log(2.0 * M_PI);

/* C++ version of the dtrmv BLAS function */
void inplace_tri_mat_mult(arma::rowvec &x, arma::mat const &trimat){
  arma::uword const n = trimat.n_cols;

  for(unsigned j = n; j-- > 0;){
    double tmp(0.);
    for(unsigned i = 0; i <= j; ++i)
      tmp += trimat.at(i, j) * x[i];
    x[j] = tmp;
  }
}

// [[Rcpp::export]]
arma::vec dmvnrm_arma_fast(arma::mat const &x,
                           arma::rowvec const &mean,
                           arma::mat const &sigma,
                           bool const logd = false) {
  using arma::uword;
  uword const n = x.n_rows,
    xdim = x.n_cols;
  arma::vec out(n);
  arma::mat const rooti = arma::inv(trimatu(arma::chol(sigma)));
  double const rootisum = arma::sum(log(rooti.diag())),
    constants = -(double)xdim/2.0 * log2pi,
    other_terms = rootisum + constants;

  arma::rowvec z;
  for (uword i = 0; i < n; i++) {
    z = (x.row(i) - mean);
    inplace_tri_mat_mult(z, rooti);
    out(i) = other_terms - 0.5 * arma::dot(z, z);
  }

  if (logd)
    return out;
  return exp(out);
}

// if return_chol is true, Sigma_chol is a upper triangular matrix
void build_sigma(arma::mat& Sigma, arma::mat& Sigma_chol, const bool& factor,
                 const arma::mat& facload, const arma::rowvec& logvar_t,
                 const int& factors, const int& m, const arma::vec u,
                 const bool& return_chol){
  if(factor){
    Sigma = facload;
    Sigma.each_row() %= arma::exp(logvar_t.subvec(m,m+factors-1)/2);
    Sigma = Sigma*Sigma.t();
    Sigma.diag() += arma::exp(logvar_t.subvec(0,m-1));
    if(return_chol){
      Sigma_chol = arma::chol(Sigma, "upper");
    }
  }else{
    arma::mat Um(m,m, arma::fill::eye);
    arma::uvec uppertri = arma::trimatu_ind(arma::size(Um), 1);
    Um(uppertri) = u;
    arma::mat U_inv = arma::inv(arma::trimatu(Um));
    Sigma_chol = U_inv.each_col() % arma::exp(logvar_t.as_col()/2);
    if(!return_chol){
      Sigma=Sigma_chol.t()*Sigma_chol;
    }
  }
}

void predict_y(arma::rowvec& y_pred,
               const arma::rowvec& x_t,
               const arma::mat& PHI,
               const arma::vec& u,
               const arma::mat& facload,
               const arma::rowvec& logvar_t,
               const bool& factor,
               const bool& prediction){

  const int m = PHI.n_cols;
  int factors = logvar_t.n_elem;
  factors += -m;

  arma::mat Sigma(m,m);
  arma::mat Sigma_chol(m,m);


  y_pred = x_t*PHI;
  if(prediction){
    arma::rowvec rand_vec(m);
    rand_vec.imbue(R::norm_rand);
    build_sigma(Sigma, Sigma_chol, factor, facload, logvar_t, factors, m, u, true);
    y_pred += rand_vec * Sigma_chol;
  }
}


void PHI_power0(arma::mat& PHI_power, const arma::mat& PHI) {

  const int M = PHI.n_cols;
  const int K_plus = PHI.n_rows;
  const int p = K_plus/M;
  const int K = p*M;
  arma::mat PHI_tmp = PHI_power;

  for(int i=0; i<p; ++i){
    PHI_power.rows(i*M, ((i+1)*M-1)) = PHI.rows(i*M, ((i+1)*M-1)) * PHI_tmp.rows(0,M-1);
    if(i<(p-1)){
      PHI_power.rows(i*M, ((i+1)*M-1)) += PHI_tmp.rows((i+1)*M, ((i+2)*M-1));
    }
  }
  if(K_plus>K){
    PHI_power.row(K_plus-1) = PHI.row(K_plus-1) * PHI_tmp.rows(0,M-1) + PHI_tmp.row(K_plus-1);
  }
}

void Sigma_pred_uncond(arma::mat& Sigma_large,
                 const int n_ahead,
                 const arma::mat& PHI,
                 const arma::mat& Sigma,
                 const int M,
                 const int p,
                 const int K
){
  arma::mat tmp_mat(arma::size(Sigma_large));

  if(p>1){
    tmp_mat.zeros();
    if(n_ahead>0){
      for(int j=0; j<std::min(n_ahead,p);++j){
        tmp_mat.rows(0,M-1).cols(j*M, (j+1)*M-1) =
          PHI.rows(0, std::min(n_ahead,p)*M-1).t() * Sigma_large.rows(0, std::min(n_ahead,p)*M-1).cols(j*M, (j+1)*M-1);
      }
      tmp_mat.rows(M, p*M-1) = Sigma_large.rows(0,(p-1)*M-1);
      Sigma_large.submat(0,0,M-1,M-1) =
        tmp_mat.rows(0,M-1).cols(0,std::min(n_ahead,p)*M-1) * PHI.rows(0, std::min(n_ahead,p)*M-1);
      Sigma_large.cols(M, p*M-1) = tmp_mat.cols(0, (p-1)*M-1);
      // Fill lower triangle from upper (in place)
      for(int i = 0; i<K; ++i) {
        for(int j = i+1; j<K; ++j) {
          Sigma_large(j,i) = Sigma_large(i,j);
        }
      }
    }
  }else if(p==1){
    if(n_ahead>0){
      Sigma_large.submat(0,0,M-1,M-1) = PHI.rows(0,p*M-1).t() * Sigma_large.submat(0,0,M-1,M-1) * PHI.rows(0,p*M-1);
    }
  }
  Sigma_large.submat(0,0,M-1,M-1) += Sigma;

}

// [[Rcpp::export]]
Rcpp::NumericVector predh(const arma::mat& logvar_T, const arma::ivec& ahead,
                const int& each, const arma::mat& sv_mu,
                const arma::mat& sv_phi, const arma::mat& sv_sigma) {

  const int max_ahead = arma::max(ahead);
  const int posterior_draws = logvar_T.n_cols;
  const int M = logvar_T.n_rows;
  const int nsave = posterior_draws*each;

  arma::mat sigma2_pred(arma::size(sv_mu), arma::fill::zeros);
  arma::mat mu_pred(arma::size(sv_mu));

  Rcpp::NumericVector h_pred_rcpp(ahead.n_elem * M *nsave);
  h_pred_rcpp.attr("dim") = Rcpp::Dimension(ahead.n_elem, M, nsave);
  arma::cube h_pred(h_pred_rcpp.begin(), ahead.n_elem, M, nsave, false);

  int counter = 0;
  for(int f=0; f<max_ahead; ++f){
    mu_pred = sv_mu + arma::pow(sv_phi, f+1) % (logvar_T - sv_mu);
    sigma2_pred = sigma2_pred + arma::pow(sv_sigma%arma::pow(sv_phi, f),2);

    if(f == ahead(counter) - 1){
      for(int j=0; j<each; ++j){
        arma::mat norm_rand(arma::size(logvar_T));
        norm_rand.imbue(R::norm_rand);
        h_pred(arma::span(counter), arma::span(), arma::span(j*posterior_draws, (j+1)*posterior_draws-1)) = mu_pred + norm_rand%arma::sqrt(sigma2_pred);
      }
      counter++;
    }
  }
  return h_pred_rcpp;
}


// [[Rcpp::export]]
Rcpp::List out_of_sample(const int& each,
                         const arma::rowvec& Y_last_p,
                         const arma::cube& PHI,
                         const arma::mat& U,
                         const arma::cube& facload,
                         const arma::mat& logvar_T,
                         const arma::ivec& ahead ,
                         const arma::mat& sv_mu,
                         const arma::mat& sv_phi,
                         const arma::mat& sv_sigma,
                         const arma::uvec& sv_indicator,
                         const bool& factor,
                         const bool& LPL,
                         const arma::mat& Y_obs,
                         const bool& LPL_subset,
                         const arma::urowvec& VoI,
                         const bool& simulate_predictive,
                         const bool intercept,
                         const bool trend,
                         const bool isSeason,
                         const int trend_start,
                         const int season,
                         const int season_start) {

  const int posterior_draws = PHI.n_slices;
  const int nsave = posterior_draws*each;
  const int ahead_length = ahead.n_elem;
  const int max_ahead = arma::max(ahead);
  const int M = PHI.n_cols;
  const int K = Y_last_p.n_elem;
  const int lags = K/M;
  const bool anySV = sv_indicator.n_elem > 0;
  int factors = logvar_T.n_rows;
  factors += -M;

  // storage for predictions
  Rcpp::NumericVector predictions_rcpp((simulate_predictive ? ahead_length : 0) * (simulate_predictive ? M : 0) * (simulate_predictive ? nsave : 0));
  predictions_rcpp.attr("dim") = Rcpp::Dimension(simulate_predictive ? ahead_length : 0, simulate_predictive ? M : 0, simulate_predictive ? nsave : 0);
  arma::cube predictions(predictions_rcpp.begin(), simulate_predictive ? ahead_length : 0, simulate_predictive ? M : 0, simulate_predictive ? nsave : 0, false);
  Rcpp::NumericMatrix LPL_draws_rcpp(LPL ? ahead_length : 0, LPL ? nsave : 0);
  arma::mat LPL_draws(LPL_draws_rcpp.begin(), LPL_draws_rcpp.nrow(), LPL_draws_rcpp.ncol(), false);
  Rcpp::NumericVector PL_univariate_draws_rcpp((LPL ? ahead_length : 0) * (LPL ? M : 0) * (LPL ? nsave : 0));
  PL_univariate_draws_rcpp.attr("dim") = Rcpp::Dimension(LPL ? ahead_length : 0,LPL ? M : 0 ,LPL ? nsave : 0);
  arma::cube PL_univariate_draws(PL_univariate_draws_rcpp.begin(), LPL ? ahead_length : 0,LPL ? M : 0 ,LPL ? nsave : 0, false);
  Rcpp::NumericMatrix LPL_sub_draws_rcpp(LPL_subset ? ahead_length : 0, LPL_subset ? nsave : 0);
  arma::mat LPL_sub_draws(LPL_sub_draws_rcpp.begin(), LPL_sub_draws_rcpp.nrow(), LPL_sub_draws_rcpp.ncol(), false);

  // create objects needed for intermediate storage
  arma::mat facload_mat;
  arma::vec u_vec;
  arma::mat Sigma(M,M);
  arma::mat Sigma_chol(M,M);
  arma::cube Sigma_comp(K, K, each ,arma::fill::zeros);
  arma::mat Sigma_large_tmp(K, K);
  arma::vec logvar_pred_mean(sv_indicator.n_elem);
  arma::vec logvar_pred_variance(sv_indicator.n_elem);
  arma::vec rand_vec_logvar(sv_indicator.n_elem);
  arma::vec logvar_pred(M+factors);
  arma::uvec rr(1);

  // predict future observations
  int interrupt = 0;
  for(int r=0; r<posterior_draws; ++r){
    rr = r;
    int trend_i = trend_start;
    int season_i = season_start;
    arma::rowvec predictive_mean_lags = Y_last_p;
    Sigma_comp.zeros();
    logvar_pred_variance.zeros();
    int counter = 0;
    for(int i=0; i<max_ahead; ++i){

      if(anySV){
        // Compute i+1 step ahead mean and variance of logvar process
        logvar_pred_mean = sv_mu.col(r) + arma::pow(sv_phi.col(r), i+1) % (logvar_T.submat(sv_indicator, rr) - sv_mu.col(r));
        logvar_pred_variance += arma::pow(sv_sigma.col(r)%arma::pow(sv_phi.col(r), i),2);
      }

      arma::rowvec predictive_mean(M, arma::fill::zeros);
      if(lags>0) {
        predictive_mean += predictive_mean_lags * PHI.slice(r).head_rows(K);
      }
      if(intercept){
        predictive_mean += PHI.slice(r).row(K);
      }
      if(trend){
        trend_i++;
        predictive_mean += trend_i*PHI.slice(r).row(intercept+K);
      }
      if(isSeason){
        // update season
        season_i++;
        if(season_i>season) {
          season_i = 1;
        }
        if(!intercept || season_i != season) {
          predictive_mean += PHI.slice(r).row(K-1 + intercept + trend + season_i);
        }
      }
      if(lags>1){
        predictive_mean_lags.tail(K-M) = predictive_mean_lags.head(K-M);
      }
      if(lags>0){
        predictive_mean_lags.head(M) = predictive_mean;
      }

      if(factor){
        facload_mat = facload.slice(r);
      }else{
        u_vec = U.col(r);
      }

      // initialize homoscedastic logvar_preds
      logvar_pred = logvar_T.col(r);
      for(int j=0; j<each; ++j){
        if(++interrupt % 1024 == 0){
          Rcpp::checkUserInterrupt();
        }
        if(anySV){
          // draw from predictive of logvariances
          rand_vec_logvar.imbue(R::norm_rand);
          logvar_pred(sv_indicator) = logvar_pred_mean + rand_vec_logvar%arma::sqrt(logvar_pred_variance);
        }
        build_sigma(Sigma, Sigma_chol, factor, facload_mat,
                    logvar_pred.as_row(), factors,
                    M, u_vec, false);
        Sigma_large_tmp = Sigma_comp.slice(j);
        Sigma_pred_uncond(Sigma_large_tmp, i, PHI.slice(r), Sigma, M, lags, K);
        Sigma_comp.slice(j) = Sigma_large_tmp;
        if(i == ahead(counter) - 1){

          if(LPL){
            LPL_draws.row(counter).subvec(r+j*posterior_draws,r+j*posterior_draws) = dmvnrm_arma_fast(Y_obs.row(counter),
                          predictive_mean,
                          Sigma_large_tmp.submat(0,0,M-1,M-1),
                         true);
            if(LPL_subset){
              arma::mat Y_obs_VoI = Y_obs.cols(VoI);
              LPL_sub_draws.row(counter).subvec(r+j*posterior_draws,r+j*posterior_draws) = dmvnrm_arma_fast(Y_obs_VoI.row(counter),
                                predictive_mean.cols(VoI),
                                Sigma_large_tmp.submat(VoI,VoI),
                                true);
            }
            for(int ii=0; ii<M; ++ii){
              PL_univariate_draws.slice(r+j*posterior_draws).at(counter,ii) =
                R::dnorm(Y_obs.at(counter,ii),
                         predictive_mean(ii),
                         std::sqrt(Sigma_large_tmp.at(ii,ii)),
                         false);
            }
          }
          if(simulate_predictive){
            arma::rowvec rand_vec(M);
            rand_vec.imbue(R::norm_rand);
            arma::mat Sigma_chol_pred = arma::chol(Sigma_large_tmp.submat(0,0,M-1,M-1));
            predictions.slice(r+j*posterior_draws).row(counter) = predictive_mean + rand_vec * Sigma_chol_pred;
          }
          if(j==(each-1)){
            counter++;
          }
        }
      }
    }
  }

  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("LPL_draws") = LPL_draws_rcpp,
    Rcpp::Named("PL_univariate_draws") = PL_univariate_draws_rcpp,
    Rcpp::Named("LPL_sub_draws") = LPL_sub_draws_rcpp,
    Rcpp::Named("predictions") = predictions_rcpp
  );
  return out;
}

// [[Rcpp::export]]
arma::cube insample(const arma::mat& X,
                    const arma::cube& PHI,
                    const arma::mat& U,
                    const arma::cube& facload,
                    const arma::cube& logvar,
                    const bool& prediction,
                    const bool& factor) {

  const int T = X.n_rows;
  const int nsave = PHI.n_slices;
  const int m = PHI.n_cols;

  arma::cube y_pred(T,m,nsave);
  arma::rowvec rand_vec(m);
  arma::rowvec y_pred_tmp(m);

  arma::vec u_vec;
  arma::mat facload_mat;

  arma::rowvec logvar_tmp;
  int interrupt=0;
  for(int t=0; t<T; ++t){
    for(int r=0; r<nsave; ++r){
      if(++interrupt % 1024 == 0){
        Rcpp::checkUserInterrupt();
      }
      if(factor){
        facload_mat = facload.slice(r);
      }else{
        u_vec = U.col(r);
      }
      if(prediction){
        logvar_tmp = logvar.slice(r).row(t);
      }
      predict_y(y_pred_tmp, X.row(t), PHI.slice(r), u_vec, facload_mat,
                logvar_tmp, factor, prediction);
      y_pred.slice(r).row(t) = y_pred_tmp;
    }
  }

  return y_pred;
}

// [[Rcpp::export]]
Rcpp::NumericVector vcov_cpp(const bool& factor, const arma::cube& facload,
                          const arma::cube& logvar, const arma::mat& U,
                          const int& M, const int& factors){

  const int nsave=logvar.n_slices;
  const int T=logvar.n_rows;

  Rcpp::NumericVector Sigma_draws_rcpp(T*M * M * nsave);
  Sigma_draws_rcpp.attr("dim") = Rcpp::Dimension(T*M, M, nsave);
  arma::cube Sigma_draws(Sigma_draws_rcpp.begin(), T*M, M, nsave, false);

  arma::cube Sigma_array(T, M, M);
  arma::mat Sigma_mat(Sigma_array.memptr(), T*M, M, false);

  arma::mat Sigma_ti(M,M);
  arma::mat Sigma_chol(M,M);
  arma::vec u_vec;
  arma::mat facload_mat;

  int interrupt=0;
  for(int i=0; i<nsave; ++i){
    for(int t=0; t<T; ++t){
      if(++interrupt % 1024 == 0){
        Rcpp::checkUserInterrupt();
      }
      if(factor){
        facload_mat = facload.slice(i);
      }else{
        u_vec = U.col(i);
      }
      build_sigma(Sigma_ti, Sigma_chol, factor,
                  facload_mat, logvar.slice(i).row(t),
                  factors, M, u_vec,
                  false);
      Sigma_array.row(t) = Sigma_ti;
    }
    Sigma_draws.slice(i) = Sigma_mat;
  }
  return(Sigma_draws_rcpp);
}

void abs_floor(double& x, const double floor) {
  if(std::abs(x) < floor) {
    x = std::copysign(floor, x);
  }
}

void abs_floor2(double& x, const double y, const double floor) {
  const double value = x-y;
  if(std::abs(value) < floor) {
    x = std::copysign(floor, value) + y;
  }
}

bool is_stable(const arma::mat& PHI, const int M, const double lim) {
  bool res;
  const arma::uword p = PHI.n_rows / M;
  if(p>0) {
    arma::mat companion(p*M, p*M, arma::fill::zeros);
    companion.submat(0,0,p*M-1,M-1) = PHI.head_rows(p*M);
    if(p>1) {
      companion.submat(0,M,(p-1)*M-1, p*M-1).diag() += 1.; 
    }
    arma::cx_vec eigval = arma::eig_gen(companion);
    arma::vec mod = arma::abs(eigval);
    res = arma::max(mod)<lim;  
  } else {
    res = true;
  }
  return res;
}

void stable_PHI(arma::mat& PHI, const arma::mat& PHI_old, const int M, const double lim) {
  if(!is_stable(PHI, M, lim)){
    PHI = PHI_old;
  }
}
