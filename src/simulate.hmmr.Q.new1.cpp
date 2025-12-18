
#include <RcppArmadillo.h>
#include "miscfun.h"
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
using namespace arma;

//' @title Simulate Qs
//' @param attributes Attributes of the model and the data
//' @param hyp_parm Hyperparameters
//' @param parm Current estimated parameters
//' @noRd
//'
// [[Rcpp::export]]
arma::cube simulate_hmmr_Q(List model_attributes, List parm, arma::cube data_rit) {

  int S = model_attributes["S"];
  int times = model_attributes["times"];
  int G = model_attributes["G"];

  cube beta_lj = parm["beta.lj"];
  int n_reg = beta_lj.n_slices;

  // Ensure data_rit is a 3D array with the correct number of regressors
  data_rit = data_rit.subcube(arma::span::all, arma::span::all, arma::span(0, n_reg - 1));

  // Initialize Q as a 4D cube
  arma::cube newQ(S * times * G, G, 1, arma::fill::none);

  arma::mat aux(S, G - 1);

  for (int tt = 0; tt < times; ++tt) {
    arma::mat R_it_slice_tt = array2mat_2slice(data_rit, tt);
    for (int l = 0; l < G; ++l) {
      arma::mat beta = array2mat_1slice(beta_lj, l);
      aux = arma::exp(R_it_slice_tt * beta.t());
      arma::vec row_sums = 1 + arma::sum(aux, 1);
      for (int s = 0; s < S; ++s) {
        for (int k = 0; k < G - 1; ++k) {
          newQ(s + tt * S + l * S * times, k, 0) = aux(s, k) / row_sums(s);
        }
        newQ(s + tt * S + l * S * times, G - 1, 0) = 1.0 / row_sums(s);
      }
    }
  }

  return newQ;
}
