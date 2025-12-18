#include <RcppArmadillo.h>
#include "miscfun.h"
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
using namespace arma;

//' @title Simulate Betas using optim method
//' @param model_attributes Attributes of the model and the data
//' @param parm Current estimated parameters
//' @param hyp_parm Hyperparameters
//' @param R_it_temp Regressors of a 3-dimensional array
//' @noRd
// Main function
// [[Rcpp::export]]
arma::cube simulate_hmm_beta_optim(List model_attributes, List parm, List hyp_parm, arma::cube R_it_temp){

  int S = as<int>(model_attributes["S"]);
  int times = as<int>(model_attributes["times"]);
  int G = as<int>(model_attributes["G"]);

  arma::cube beta_lj = parm["beta.lj"];
  int n_reg = beta_lj.n_slices;

  arma::cube R_it = arma::cube(R_it_temp.memptr(), S, times, n_reg, false, true);

  arma::cube newbeta(G, G - 1, n_reg);

  // Initialize beta arrays
  arma::cube beta_curr = beta_lj;
  arma::cube beta_prop(G, G - 1, n_reg, fill::zeros);

  for (int l = 0; l < G; ++l) {
    arma::vec beta_vec = vectorise(array2mat_1slice(beta_curr, l));
    int param = l + 1;
    List phi = optim_betalj(beta_vec, param, model_attributes, R_it, parm, hyp_parm);
    vec phi_par = phi["par"];
    mat phi_hessian = phi["hessian"];
    // phi_hessian = symmatu(phi_hessian);

   // Generate a proposed beta using multivariate normal sampling
   arma::mat cov_matrix = -2.5 * arma::inv(phi_hessian);
   arma::vec prop_unstruc = arma::mvnrnd(phi_par, cov_matrix);

   int index = 0;  // Initialize an index to iterate over prop_unstruc
   for (int j = 0; j < n_reg; ++j) {        // Rows in the slice
     for (int k = 0; k < (G - 1); ++k) {      // Slices in the third dimension
       beta_prop(l, k, j) = prop_unstruc[index];
       ++index;  // Move to the next element in prop_unstruc
     }
   }

    double log_a = fullconditional_betalj(vectorise(array2mat_1slice(beta_prop, l)), param, R_it, parm, hyp_parm, model_attributes)-
      fullconditional_betalj(vectorise(array2mat_1slice(beta_curr, l)), param, R_it, parm, hyp_parm, model_attributes);

   log_a += dmvnorm_cpp(vectorise(array2mat_1slice(beta_curr, l)), phi_par, cov_matrix, true) -
     dmvnorm_cpp(vectorise(array2mat_1slice(beta_prop, l)), phi_par, cov_matrix, true);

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
