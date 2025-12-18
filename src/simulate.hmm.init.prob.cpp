
#include <RcppArmadillo.h>
#include "miscfun.h"
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
using namespace arma;


//' @title Simulate initial probabilities
//' @param attributes Attributes of the model and the data
//' @param parm Current estimated parameters
//' @param hyp_parm Hyperparameters
//' @noRd

// [[Rcpp::export]]
arma::vec simulate_hmm_init_prob(List attributes, List parm, List hyp_parm){

  int G = attributes["G"];
  // NumericVector Z = parm["Z"]; // Call a Z as a NumericVector. Needed to compute the table.
  // vec Zvec = parm["Z"]; // Converts it into a vector. Not needed anymore, unless you want to use the whole Z as a vector
  mat Z = parm["Z"];
  vec Z1 = conv_to<vec>::from(Z.col(0));
  NumericVector Z1NV = Rcpp::NumericVector(Rcpp::wrap(Z1));
  IntegerVector Ztable = table(Z1NV);
  vec init_prob = parm["init.prob"];
  double init_prob_exponent = hyp_parm["init.prob.exponent"];
  vec p_exponent_G(G, fill::value(init_prob_exponent));
  vec prob_aux(G);
  mat pnewmat;
  arma::vec pnew;
  arma::vec prob_aux_table = as<arma::vec>(wrap(Ztable));
  prob_aux(span(0,prob_aux_table.n_elem - 1)) = prob_aux_table;
  int prob_aux_n = prob_aux_table.n_elem;
  if(prob_aux_n < G){
    prob_aux = table0(Z1, linspace(1, G, G));
  }

  if(G > 1){
    pnewmat = rdirichlet_cpp(1, prob_aux + p_exponent_G);
    pnew = arma::conv_to<arma::vec>::from(pnewmat);
  }else{
    pnew(0) = 1;
    }

  return(pnew);

}


