
#include <RcppArmadillo.h>
#include "miscfun.h"
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
using namespace arma;

//' @title Simulate Betas using Metropolis-Hastings method
//' @param model_attributes Attributes of the model and the data
//' @param parm Current estimated parameters
//' @param hyp_parm Hyperparameters
//' @param R_it Regressors of a 3-dimensional array
//' @noRd

// [[Rcpp::export]]
arma::cube simulate_hmm_beta_MH(List model_attributes, List parm, List hyp_parm,
                       arma::cube R_it) {

  int S = model_attributes["S"];
  int times = model_attributes["times"];
  int G = model_attributes["G"];

  arma::cube beta_lj = parm["beta.lj"];
  int n_reg = beta_lj.n_slices;

  arma::cube R_it_new = arma::cube(R_it.memptr(), S, times, n_reg, false, true);

  // Reassign R_it to point to R_it_new, now with the correct dimensions
  R_it = R_it_new;

  arma::cube newbeta(G, G - 1, n_reg);

  // arma::cube beta_curr(G, G - 1, n_reg, fill::zeros);
  arma::cube beta_prop(G, G - 1, n_reg, fill::zeros);
  arma::cube beta_curr = beta_lj;

  int para = (G - 1) * n_reg;

  for (int l = 0; l < G; ++l) {
    arma::vec beta_vec = vectorise(array2mat_1slice(beta_curr, l));
    // cout << "beta_vec: " << beta_vec << ":" << endl;
    arma::vec beta_grad = gradient_beta(beta_vec, l+1, R_it, model_attributes, parm, hyp_parm);
    // cout << "beta_grad: " << beta_grad << ":" << endl;
    arma::mat beta_hessian = hessian_beta(beta_vec, l+1, R_it, model_attributes, parm, hyp_parm);
    // r and cpp rnorm rely separate random number generator
    arma::vec Z = Rcpp::as<arma::vec>(Rcpp::rnorm(para, 0, 1));
    // arma::vec Z = arma::randn(para);

    // cout << "Z  :" << Z.t() << endl;
    arma::mat u_chol_inv = matrix_MP_sqrt(-beta_hessian);
    // cout << "u_chol_inv  :" << u_chol_inv  << ":" << endl;
    arma::mat cov_curr_sqrt = (2.4 / sqrt(para)) * u_chol_inv;
    // cout << "cov_curr_sqrt: " << cov_curr_sqrt << ":" << endl;
    arma::vec mean_curr = beta_vec;
    // cout << "mean.curr :" << mean_curr << ":" << endl;
    arma::vec prop_unstruc = mean_curr + cov_curr_sqrt * Z;
    // cout << "prop_unstruc  :" << prop_unstruc  << ":" << endl;

    int index = 0;  // Initialize an index to iterate over prop_unstruc
    for (int j = 0; j < n_reg; ++j) {        // Rows in the slice
      for (int k = 0; k < (G - 1); ++k) {      // Slices in the third dimension
        beta_prop(l, k, j) = prop_unstruc[index];
        ++index;  // Move to the next element in prop_unstruc
      }
    }

    // for (int j = 0; j < n_reg; ++j) {
    //   cout << "beta_prop[l,,] :" << beta_prop.slice(j).row(l) << endl;
    // }

    beta_vec = prop_unstruc;
    // cout << "beta.vec/beta.prop l: :" << beta_vec << ":" << endl;
    beta_grad = gradient_beta(beta_vec, l+1, R_it, model_attributes, parm, hyp_parm);
    // cout << "beta_grad (prop): " << beta_grad << ":" << endl;
    beta_hessian = hessian_beta(beta_vec, l+1, R_it, model_attributes, parm, hyp_parm);

    u_chol_inv = matrix_MP_sqrt(-beta_hessian);
    // cout << "u_chol_inv: " << u_chol_inv << endl;
    arma::mat cov_prop_sqrt = (2.4 / sqrt(para)) * u_chol_inv;
    // cout << "cov_prop_sqrt :" << cov_prop_sqrt << ":" << endl;
    arma::vec mean_prop = beta_vec;
    // cout << "mean_prop :" << mean_prop << ":" << endl;

    double log_a = fullconditional_betalj(vectorise(array2mat_1slice(beta_prop, l)), l+1, R_it, parm, hyp_parm, model_attributes)-
      fullconditional_betalj(vectorise(array2mat_1slice(beta_curr, l)), l+1, R_it, parm, hyp_parm, model_attributes);
    // cout << "1 log_a :" << log_a << endl;
    // cout << "fullconditional :" << fullconditional_betalj(vectorise(array2mat_1slice(beta_prop, l)), l+1, R_it, parm, hyp_parm, model_attributes) << ":" << endl;
    log_a += dmvnorm_cpp(vectorise(array2mat_1slice(beta_curr, l)), mean_prop, cov_prop_sqrt * cov_prop_sqrt.t(), true) -
      dmvnorm_cpp(vectorise(array2mat_1slice(beta_prop, l)), mean_curr, cov_curr_sqrt * cov_curr_sqrt.t(), true);

    // cout << "dmvnorm :" << dmvnorm_cpp(vectorise(array2mat_1slice(beta_curr, l)), mean_curr, cov_curr_sqrt * cov_curr_sqrt.t(), true) << ":" << endl;

    if(log_a > log(R::runif(0, 1))){
      for (int j = 0; j < n_reg; ++j) {
        newbeta.slice(j).row(l) = beta_prop.slice(j).row(l);
      }
    }else{
      for (int j = 0; j < n_reg; ++j) {
        newbeta.slice(j).row(l) = beta_curr.slice(j).row(l);
        // cout << "beta_curr[l,,]" << beta_curr.slice(j).row(l) << ":" << endl;
      }
    }

  }

  return newbeta;
}
