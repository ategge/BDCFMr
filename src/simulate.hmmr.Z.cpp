
#include <RcppArmadillo.h>
#include "miscfun.h"
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
using namespace arma;

//' @title Simulate Zs
//' @param attributes Attributes of the model and the data
//' @param parm Current estimated parameters
//' @noRd

// [[Rcpp::export]]
arma::mat simulate_hmmr_Z(List attributes, List parm){

  int G = attributes["G"];
  int times = attributes["times"];
  int S = attributes["S"];
  int L = attributes["L"];

  arma::cube X = parm["X"];
  arma::cube Omega = parm["omega"];
  arma::mat mu = parm["mu"];
  arma::vec init_prob = parm["init.prob"];
  NumericVector Q = parm["Q"];
  arma::mat Z = parm["Z"];
  arma::vec logdx(G);
  NumericVector onetoG = as<NumericVector>(wrap(arma::linspace(1, G, G)));
  arma::mat newZ(S, times);

  int tt = 0;
  int tnext = 1;   // moving from tt to tt+1 uses the regressors at tt+1, as in the beta update and the IC
  for(int i = 0; i < S; i++){
    arma::mat Xt = X.slice(tt);
    arma::vec Xnow = arma::conv_to<arma::vec>::from(Xt.row(i));
    for(int l = 0; l < G; l++){
      if(L > 1){
        arma::vec mu_l = arma::conv_to<arma::vec>::from(mu.row(l));
        arma::mat Omega_l = Omega(arma::span(l,l), arma::span(0,L-1), arma::span(0,L-1));
        // if(det(Omega_l)<=0){
        //   Rcout << "det(Omega_l) = " << det(Omega_l) << std::endl;
        //   Rcout << "Omega_l = " << Omega_l << std::endl;
        // }  // Code to check if Omega is positive definite.
        logdx(l) = logdmvnorm(Xnow, mu_l, Omega_l);
      }
      if(L == 1){
        double Xnow_d = arma::conv_to<double>::from(Xt.row(i));
        double mu_l_d = arma::conv_to<double>::from(mu.row(l));
        double Omega_l_d = arma::conv_to<double>::from(Omega(arma::span(l,l), arma::span(0,L-1), arma::span(0,L-1)));
        logdx(l) = R::dnorm(Xnow_d, mu_l_d, sqrt(Omega_l_d), true);
      }
    }
    arma::vec logZit_aux = logdx + log(init_prob) + log(Qextract3(attributes, Q, i, tnext, static_cast<int>(Z(i,tt+1)-1)));
    double maxlogZit_aux = max(logZit_aux);
    arma::vec Zit_aux = exp(logZit_aux-maxlogZit_aux);
    Zit_aux = Zit_aux / sum(Zit_aux);
    NumericVector Zsamp = Rcpp::sample(onetoG, 1, false, wrap(Zit_aux));
    newZ(i, tt) = Zsamp(0);
    Z(i, tt) = Zsamp(0);   // later visits must see this new value (as in the R version)
  }


  for(int tt = 1; tt < times-1; tt++){
    int tnext = tt + 1;
    for(int i = 0; i < S; i++){
      arma::mat Xt = X.slice(tt);
      arma::vec Xnow = arma::conv_to<arma::vec>::from(Xt.row(i));
      for(int l = 0; l < G; l++){
        if(L > 1){
          arma::vec mu_l = arma::conv_to<arma::vec>::from(mu.row(l));
          arma::mat Omega_l = Omega(arma::span(l,l), arma::span(0,L-1), arma::span(0,L-1));
          // if(det(Omega_l)<=0){
          //   Rcout << "det(Omega_l) = " << det(Omega_l) << std::endl;
          //   Rcout << "Omega_l = " << Omega_l << std::endl;
          // } // Check if Omega is positive definite
          logdx(l) = logdmvnorm(Xnow, mu_l, Omega_l);
        }
        if(L == 1){
          double Xnow_d = arma::conv_to<double>::from(Xt.row(i));
          double mu_l_d = arma::conv_to<double>::from(mu.row(l));
          double Omega_l_d = arma::conv_to<double>::from(Omega(arma::span(l,l), arma::span(0,L-1), arma::span(0,L-1)));
          logdx(l) = R::dnorm(Xnow_d, mu_l_d, sqrt(Omega_l_d), true);
        }
      }
      // arma::vec Zit_aux = dx % conv_to<vec>::from(Q.row(Z(i,tt-1)-1)) % conv_to<vec>::from(Q.col(Z(i,tt+1)-1));
      arma::vec logZit_aux = logdx + log(Qextract4(attributes, Q, i, tt, static_cast<int>(Z(i,tt-1)-1))) + log(Qextract3(attributes, Q, i, tnext, static_cast<int>(Z(i,tt+1)-1)));
      double maxlogZit_aux = max(logZit_aux);
      arma::vec Zit_aux = exp(logZit_aux-maxlogZit_aux);
      Zit_aux = Zit_aux / sum(Zit_aux);
      NumericVector Zsamp = Rcpp::sample(onetoG, 1, false, as<NumericVector>(wrap(Zit_aux)));
      newZ(i, tt) = Zsamp(0);
      Z(i, tt) = Zsamp(0);   // later visits must see this new value (as in the R version)
    }
  }

  tt = times - 1;
  for(int i = 0; i < S; i++){
    arma::mat Xt = X.slice(tt);
    arma::vec Xnow = arma::conv_to<arma::vec>::from(Xt.row(i));
    for(int l = 0; l < G; l++){
      if(L > 1){
        arma::vec mu_l = arma::conv_to<arma::vec>::from(mu.row(l));
        arma::mat Omega_l = Omega(arma::span(l,l), arma::span(0,L-1), arma::span(0,L-1));
        // if(det(Omega_l)<=0){
        //   Rcout << "det(Omega_l) = " << det(Omega_l) << std::endl;
        //   Rcout << "Omega_l = " << Omega_l << std::endl;
        // } // Chekc if Omega is positive definite
        logdx(l) = logdmvnorm(Xnow, mu_l, Omega_l);
      }
      if(L == 1){
        double Xnow_d = arma::conv_to<double>::from(Xt.row(i));
        double mu_l_d = arma::conv_to<double>::from(mu.row(l));
        double Omega_l_d = arma::conv_to<double>::from(Omega(arma::span(l,l), arma::span(0,L-1), arma::span(0,L-1)));
        logdx(l) = R::dnorm(Xnow_d, mu_l_d, sqrt(Omega_l_d), true);
      }
    }
    arma::vec logZit_aux = logdx + log(Qextract4(attributes, Q, i, tt, static_cast<int>(Z(i,tt-1)-1)));
    double maxlogZit_aux = max(logZit_aux);
    arma::vec Zit_aux = exp(logZit_aux-maxlogZit_aux);
    Zit_aux = Zit_aux / sum(Zit_aux);
    NumericVector Zsamp = Rcpp::sample(onetoG, 1, false, as<NumericVector>(wrap(Zit_aux)));
    newZ(i, tt) = Zsamp(0);
    Z(i, tt) = Zsamp(0);   // later visits must see this new value (as in the R version)
  }

  return newZ;

}



