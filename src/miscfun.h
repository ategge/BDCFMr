
#ifndef MISCFUN_H
#define MISCFUN_H

#include <RcppArmadillo.h>  // Necessary for Armadillo and Rcpp types
using namespace Rcpp;   // Now List and NumericVector are recognized
using namespace arma;

RcppExport  arma::vec table0(vec v, vec ctgry);
RcppExport arma::vec cmean(arma::mat X);
RcppExport arma::vec csum(arma::mat X);
RcppExport vec mattovec(mat A);
RcppExport vec mult_rgamma(double a, vec b);
RcppExport arma::mat rdirichlet_cpp(int num_samples,arma::vec alpha_m);
RcppExport double logdmvnorm(arma::vec X, arma::vec mu, arma::mat Sigma);
RcppExport arma::vec Qextract3(List& attributes, NumericVector& Q, int& d1, int& d2, int d4);
RcppExport arma::vec Qextract4(List& attributes, NumericVector& Q, int& d1, int& d2, int d3);
RcppExport double fullconditional_betalj_wrapper(NumericVector par, int param, List attributes, arma::cube R_it, List parm, List hyp_parm);
RcppExport  Rcpp::List optim_betalj(arma::vec beta_vec, int param, List attributes, arma::cube R_it, List parm, List hyp_parm);

RcppExport  arma::mat array2mat_2slice(arma::cube R_it, int tt);
RcppExport arma::mat array2mat_1slice(arma::cube R_it, int row);
RcppExport arma::vec vectorise(const arma::mat& mat);
RcppExport arma::mat element_wise_multiply(const arma::vec& vec, const arma::mat& mat);
RcppExport arma::vec element_wise_multiply_vec(const arma::vec& vec1, const arma::vec& vec2);
RcppExport arma::mat reshape_byrow(const arma::vec& vec, int nrow);

RcppExport void define_matrix_MP_sqrt();
RcppExport arma::mat matrix_MP_sqrt(const arma::mat& H);
RcppExport double dmvnorm_cpp(const arma::vec &x, const arma::vec &mean, const arma::mat &sigma, bool log_density = false);
RcppExport double log_prior_compute(const arma::mat beta, arma::mat sigma_beta2);
RcppExport double fullconditional_betalj(arma::vec beta_vec, int param, arma::cube R_it, Rcpp::List parm, Rcpp::List hyp_parm, Rcpp::List attributes);
RcppExport arma::vec gradient_beta(arma::vec beta_vec, int l, arma::cube R_it, Rcpp::List model_attributes, Rcpp::List parm, Rcpp::List hyp_parm);
RcppExport arma::mat hessian_beta(arma::vec beta_vec, int l, arma::cube R_it, Rcpp::List model_attributes, Rcpp::List parm, Rcpp::List hyp_parm);

#endif // MISCFUN_H
