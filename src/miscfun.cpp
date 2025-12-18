#include <RcppArmadillo.h>
#include <cmath>
#include "miscfun.h"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends("RcppArmadillo")]]
arma::vec table0(vec v, vec ctgry){
  int n_ctgry = ctgry.n_elem;
  vec counts(n_ctgry);
  for(int i = 0; i < n_ctgry; i++){
    counts(i) = sum(v == ctgry(i));
  }
  return(counts);
}

// [[Rcpp::depends("RcppArmadillo")]]
arma::vec cmean(arma::mat X){
  int nCols = X.n_cols;
  arma::vec out(nCols);
  for(int i = 0; i < nCols; i++){
    out(i) = mean(X.col(i));
  }
  return out;
}

// [[Rcpp::depends("RcppArmadillo")]]
arma::vec csum(arma::mat X){
  int nCols = X.n_cols;
  arma::vec out(nCols);
  for(int i = 0; i < nCols; i++){
    out(i) = accu(X.col(i));
  }
  return out;
}

// [[Rcpp::depends("RcppArmadillo")]]
vec mattovec(mat A){

  int nrow = A.n_rows;
  int ncol = A.n_cols;
  vec a(nrow * ncol);

  for(int i = 0; i < ncol; i++){
    a(span(nrow * i, nrow *i + nrow - 1)) = A.col(i);
  }

  return a;
}

// [[Rcpp::depends("RcppArmadillo")]]
vec mult_rgamma(double a, vec b){

  int R = b.n_elem;
  vec outvec(R);
  for(int i = 0; i < R; i++){
    double bnow = b(i);
    Rcpp::NumericVector nextval = Rcpp::rgamma(1, a, bnow);
    outvec(i) = nextval(0);
  }

  return outvec;
}

// [[Rcpp::depends("RcppArmadillo")]]
arma::mat rdirichlet_cpp(int num_samples,
                         arma::vec alpha_m) {
  int distribution_size = alpha_m.n_elem;
  // each row will be a draw from a Dirichlet
  arma::mat distribution = arma::zeros(num_samples, distribution_size);

  for (int i = 0; i < num_samples; ++i) {
    double sum_term = 0;
    // loop through the distribution and draw Gamma variables
    for (int j = 0; j < distribution_size; ++j) {
      double cur = R::rgamma(alpha_m[j],1.0);
      distribution(i,j) = cur;
      sum_term += cur;
    }
    // now normalize
    for (int j = 0; j < distribution_size; ++j) {
      distribution(i,j) = distribution(i,j)/sum_term;
    }
  }
  return(distribution); //outputs a row-wise matrix
} // Got the function from: https://www.mjdenny.com/blog.html

// [[Rcpp::depends("RcppArmadillo")]]
double logdmvnorm(arma::vec X, arma::vec mu, arma::mat Sigma){

  arma::vec Yvec;
  arma::colvec Xmat = arma::conv_to<arma::colvec>::from(X);
  arma::colvec mumat = arma::conv_to<arma::colvec>::from(mu);
  double n = Sigma.n_rows;
  if(!Sigma.is_symmetric()){Sigma = symmatu(Sigma);} // Force symmetry if not symmetric
  double logdens = arma::conv_to<double>::from((-n/2)*log(2 * M_PI) - 0.5 * (arma::log_det(Sigma)) - 0.5 * (arma::trans(Xmat - mumat) * arma::inv_sympd(Sigma) * (Xmat - mumat)));
  return logdens;

}

// [[Rcpp::depends("RcppArmadillo")]]
arma::vec Qextract3(List& attributes, NumericVector& Q, int& d1, int& d2, int d4){

  int S = attributes["S"];
  int G = attributes["G"];
  int times = attributes["times"];

  vec q(G);
  for(int i = 0; i < G; i++){
    q(i) = Q[d1 + d2*S + i*S*times + d4*S*times*G];
  }

  return q;

}

// [[Rcpp::depends("RcppArmadillo")]]
arma::vec Qextract4(List& attributes, NumericVector& Q, int& d1, int& d2, int d3){

  int S = attributes["S"];
  int G = attributes["G"];
  int times = attributes["times"];

  vec q(G);
  for(int i = 0; i < G; i++){
    q(i) = Q[d1 + d2*S + d3*S*times + i*S*times*G];
  }

  return q;

}

// Wrapper function to make `fullconditional_betalj` callable from R
// [[Rcpp::depends(RcppArmadillo)]]
double fullconditional_betalj_wrapper(NumericVector par, int param, List attributes, arma::cube R_it, List parm, List hyp_parm) {
  arma::vec beta_vec = as<arma::vec>(par);
  // Call the original `fullconditional_betalj` function
  return fullconditional_betalj(beta_vec, param, R_it, parm, hyp_parm, attributes);
}

// [[Rcpp::depends(RcppArmadillo)]]
// Helper function: Calls R's optim based on condition
Rcpp::List optim_betalj(arma::vec beta_vec, int param, List attributes, arma::cube R_it, List parm, List hyp_parm) {
  // Load R's optim function
  Rcpp::Environment stats("package:stats");
  Rcpp::Function optim = stats["optim"];

  // Set control parameters
  List optim_control;
  optim_control["fnscale"] = -1;
  // optim_control["maxit"] = 10000;  // Uncomment if needed

  // Define method and bounds based on condition
  std::string method;

  if (beta_vec.n_elem == 1) {
    // Use "Brent" method for single parameter optimization
    method = "Brent";
  } else {
    // Use "L-BFGS-B" method for multi-parameter optimization
    method = "L-BFGS-B";
  }

  // Call the optim function from R in C++
  Rcpp::List opt_results = optim(
    Rcpp::_["par"] = beta_vec,
    Rcpp::_["fn"] = Rcpp::InternalFunction(&fullconditional_betalj_wrapper),
    Rcpp::_["param"] = param,
    Rcpp::_["attributes"] = attributes,
    Rcpp::_["R_it"] = R_it,
    Rcpp::_["parm"] = parm,
    Rcpp::_["hyp_parm"] = hyp_parm,
    Rcpp::_["control"] = optim_control,
    Rcpp::_["hessian"] = true,
    Rcpp::_["method"] = method,
    Rcpp::_["lower"] = Rcpp::wrap(beta_vec - 20),
    Rcpp::_["upper"] = Rcpp::wrap(beta_vec + 20)
  );

  // Return optimization results
  return opt_results;
}
// Cited from: https://stackoverflow.com/questions/48348079/applying-the-optim-function-in-r-in-c-with-rcpp



// [[Rcpp::depends("RcppArmadillo")]]
arma::mat array2mat_2slice(arma::cube R_it, int tt) {
  // Ensure tt is of the same type as n_slices
  unsigned int utt = static_cast<unsigned int>(tt);

  // Define dimensions
  int n_rows = R_it.n_rows;
  int n_slices = R_it.n_slices;

  // Create a matrix to hold the slice
  arma::mat slice(n_rows, n_slices);

  // Extract the column slice
  for (int k = 0; k < n_slices; ++k) {
    // Extract each slice into a column
    for (int i = 0; i < n_rows; ++i) {
      slice(i, k) = R_it(i, utt, k);
    }
  }

  return slice;
}

// [[Rcpp::depends("RcppArmadillo")]]
arma::mat array2mat_1slice(arma::cube R_it, int row) {
  // Ensure tt is of the same type as n_slices
  unsigned int urow = static_cast<unsigned int>(row);

  // Create a matrix to hold the result
  arma::mat result(R_it.n_slices, R_it.n_cols);

  // Iterate over slices
  for (unsigned int k = 0; k < R_it.n_slices; ++k) {
    // Iterate over columns
    for (unsigned int j = 0; j < R_it.n_cols; ++j) {
      // Assign the value from the specified row and slice
      result(k, j) = R_it(urow, j, k);
    }
  }

  return result.t();
}

// // [[Rcpp::depends("RcppArmadillo")]]
// arma::mat vectomat(arma::vec a, int nr, int nc, bool byrow = false) {
//
//   mat A(nr, nc);
//   if(!byrow){
//     for(int i = 0; i < nc; i++){
//       A.col(i) = a.subvec(nr*i, nr*i + nr - 1);
//     }
//   }
//   if(byrow){
//     for(int i = 0; i < nr; i++){
//       A.row(i) = conv_to<rowvec>::from(a.subvec(nc*i, nc*i + nc - 1));
//     }
//   }
//
//   return A;
// }
//
// // [[Rcpp::depends("RcppArmadillo")]]
// arma::vec mattovec(arma::mat A, bool byrow = false) {
//
//   if(!byrow){
//     A = A.t();
//   }
//   rowvec a1 = A.as_row();
//   vec a2 = conv_to<vec>::from(a1);
//
//   return a2;
//
// }

// [[Rcpp::depends("RcppArmadillo")]]
arma::vec vectorise(const arma::mat& mat) {
  // Dimensions of the matrix
  unsigned int n_rows = mat.n_rows;
  unsigned int n_cols = mat.n_cols;

  // Create a vector to hold the flattened data
  arma::vec flattened(n_rows * n_cols);

  // Fill the vector in column-major order
  for (unsigned int col = 0; col < n_cols; ++col) {
    for (unsigned int row = 0; row < n_rows; ++row) {
      flattened(col * n_rows + row) = mat(row, col);
    }
  }

  return flattened;
}

// [[Rcpp::depends("RcppArmadillo")]]
arma::mat element_wise_multiply(const arma::vec& vec, const arma::mat& mat) {

  arma::vec mat2vec = vectorise(mat);

  unsigned int len1 = vec.n_elem;
  unsigned int len2 = mat2vec.n_elem;
  unsigned int max_len = std::max(len1, len2);

  // Create result vector with the length of vec1
  arma::vec result(max_len, fill::zeros);

  // Perform multiplication with broadcasting
  for (unsigned int i = 0; i < max_len; ++i) {
    result(i) = mat2vec(i % len2) * vec(i % len1);
  }

  arma::mat result_mat = reshape(result, mat.n_rows, mat.n_cols);
  return result_mat;
}

// [[Rcpp::depends("RcppArmadillo")]]
arma::vec element_wise_multiply_vec(const arma::vec& vec1, const arma::vec& vec2) {
  unsigned int len1 = vec1.n_elem;
  unsigned int len2 = vec2.n_elem;
  unsigned int max_len = std::max(len1, len2);

  arma::vec result(max_len);

  for (unsigned int i = 0; i < max_len; ++i) {
    result(i) = vec1(i % len1) * vec2(i % len2);
  }

  return result;
}

// [[Rcpp::depends("RcppArmadillo")]]
arma::mat reshape_byrow(const arma::vec& vec, int nrow) {
  int ncol = vec.n_elem / nrow;
  arma::mat result(nrow, ncol);

  for (int i = 0; i < nrow; ++i) {
    for (int j = 0; j < ncol; ++j) {
      result(i, j) = vec(i * ncol + j);
    }
  }

  return result;
} //same as matrix(x, nrow, byrow=T) byrow=F by default

// Function to define `matrix.MP.sqrt` dynamically in the R environment
void define_matrix_MP_sqrt() {
  // Define the R function as a string
  std::string r_code = R"(
    matrix.MP.sqrt <- function(H) {
      if (nrow(H) == 1) {
        if (abs(H) < 1e-10) {
          H.MP.sqrt <- matrix(0, nrow=1, ncol=1)
        } else {
          H.MP.sqrt <- matrix(1 / sqrt(H), nrow=1, ncol=1)
        }
      }else {
        H.eigen = eigen(H)
        H.eigen.values = H.eigen$values
        inverse.values = rep(0, nrow(H))
        inverse.values[abs(H.eigen$values) > 10^(-10)] = 1 / H.eigen$values[abs(H.eigen$values) > 10^(-10)]
        H.MP.sqrt = H.eigen$vectors %*% diag(sqrt(inverse.values)) %*% t(H.eigen$vectors)
      }
      H.MP.sqrt
    }
  )";

  // Use R's parse and eval functions to evaluate the R code string
  Function eval = Rcpp::Function("eval");
  Function parse = Rcpp::Function("parse");
  eval(parse(Named("text", r_code)));
}

// [[Rcpp::depends("RcppArmadillo")]]
// C++ wrapper function that calls the R function matrix.MP.sqrt
arma::mat matrix_MP_sqrt(const arma::mat& H) {
  // Define the R function if it doesn't exist
  if (!Rcpp::Environment::global_env().exists("matrix.MP.sqrt")) {
    define_matrix_MP_sqrt();
  }

  // Access the R function matrix.MP.sqrt
  Rcpp::Function matrix_MP_sqrt("matrix.MP.sqrt");

  // Call the R function and convert the result to an Armadillo matrix
  arma::mat H_MP_sqrt = Rcpp::as<arma::mat>(matrix_MP_sqrt(Rcpp::wrap(H)));

  return H_MP_sqrt;
}

// [[Rcpp::depends("RcppArmadillo")]]
double dmvnorm_cpp(const arma::vec &x, const arma::vec &mean, const arma::mat &sigma, bool log_density) {
  int k = x.n_elem;
  arma::vec diff = x - mean;
  double quadform = arma::as_scalar(diff.t() * arma::inv(sigma) * diff);
  double log_det_sigma;
  double sign;
  arma::log_det(log_det_sigma, sign, sigma);

  double log_density_value = -0.5 * (k * std::log(2 * M_PI) + log_det_sigma + quadform);

  if (log_density) {
    return log_density_value;
  } else {
    return std::exp(log_density_value);
  }
}

// [[Rcpp::depends("RcppArmadillo")]]
double log_prior_compute(const arma::mat beta, arma::mat sigma_beta2) {

  arma::vec mean_beta = arma::zeros<arma::vec>(beta.n_cols);

  double log_prior_value = 0.0;

  // Loop over each row in beta_matrix
  for (size_t i = 0; i < beta.n_rows; ++i) {
    arma::vec beta_vec = beta.row(i).t(); // Extract row as vector
    log_prior_value += dmvnorm_cpp(beta_vec, mean_beta, sigma_beta2, true);
  }

  return log_prior_value;
}

// [[Rcpp::depends("RcppArmadillo")]]
double fullconditional_betalj(arma::vec beta_vec, int param, arma::cube R_it, List parm, List hyp_parm, List attributes){

  // Recent Code!
  int times = attributes["times"];
  int l = param;
  int G = attributes["G"];
  arma::mat Z = parm["Z"];
  // double sigma_beta = hyp_parm["sigma.beta"];
  arma::mat sigma_beta2 = hyp_parm["sigma.beta2"];

  arma::mat beta = arma::reshape(beta_vec, G - 1, beta_vec.n_elem / (G - 1));

  arma::mat R_sum(G-1, beta.n_cols, fill::zeros);

  for (int j = 0; j < (G - 1); ++j) {
    for (int tt = 1; tt < times; ++tt) {
      arma::uvec index_list = arma::find((Z.col(tt - 1) == l) && (Z.col(tt) == j + 1));
      arma::mat R_it_slice_tt = array2mat_2slice(R_it, tt);
      if (index_list.n_elem != 0) {
        if (beta.n_cols == 1 && index_list.n_elem > 1) {
          R_sum.row(j) += accu(R_it_slice_tt.rows(index_list));
        } else if (index_list.n_elem == 1) {
          R_sum.row(j) += R_it_slice_tt.rows(index_list);
        } else {
          R_sum.row(j) += arma::sum(R_it_slice_tt.rows(index_list), 0);
        }
      }
    }
  }

  double log_num = accu(beta % R_sum);
  double log_denom = 0.0;

  for (int tt = 1; tt < times; ++tt) {
    arma::uvec index_list1 = arma::find(Z.col(tt - 1) == l);
    arma::mat R_it_slice_tt = array2mat_2slice(R_it, tt);
    if (index_list1.n_elem != 0) {
      arma::mat aux = exp(R_it_slice_tt.rows(index_list1) * beta.t());
      if (G == 2 && index_list1.n_elem > 1) {
        log_denom += accu(log(1 + aux));
      } else if (index_list1.n_elem == 1) {
        log_denom += accu(log(1 + accu(aux)));
      } else {
        log_denom += accu(log(1 + arma::sum(aux, 1)));
      }
    }
  }

  double log_prior = log_prior_compute(beta, sigma_beta2);

  return log_num - log_denom + log_prior;
}


// [[Rcpp::depends("RcppArmadillo")]]
arma::vec gradient_beta(arma::vec beta_vec, int l, arma::cube R_it, List model_attributes, List parm, List hyp_parm) {
  int G = model_attributes["G"];
  int times = model_attributes["times"];
  arma::mat sigma_beta2 = hyp_parm["sigma.beta2"];
  arma::mat Z = as<arma::mat>(parm["Z"]);

  arma::mat beta = reshape(beta_vec, G-1, beta_vec.n_elem / (G-1));
  arma::mat R_sum(G-1, beta.n_cols, fill::zeros);
  arma::mat term2(G-1, beta.n_cols, fill::zeros);

  for (int tt = 1; tt < times; ++tt) {
    arma::uvec index_list2 = find(Z.col(tt-1) == l);
    // Rcout << index_list2 << std::endl;
    if (!index_list2.is_empty()) {
      arma::cube num2(G-1, index_list2.n_elem, beta.n_cols, fill::zeros);
      arma::mat R_it_slice_tt = array2mat_2slice(R_it, tt);
      arma::mat aux = exp(R_it_slice_tt.rows(index_list2) * beta.t());

      for (int j = 0; j < (G-1); ++j) {
        arma::mat mat_temp = element_wise_multiply(aux.col(j), R_it_slice_tt.rows(index_list2));

        // Assign mat to the first slice (index 0) of num2 manually
        for (unsigned int row = 0; row < mat_temp.n_rows; ++row) {
          for (unsigned int col = 0; col < mat_temp.n_cols; ++col) {
            num2(j, row, col) = mat_temp(row, col);
          }
        }

        arma::uvec index_list = find((Z.col(tt-1) == l) && (Z.col(tt) == j + 1));

        if (!index_list.is_empty()) {
          if (beta.n_cols == 1 && index_list.n_elem > 1) {
            R_sum.row(j) += sum(R_it_slice_tt.rows(index_list), 0);
          } else if (index_list.n_elem == 1) {
            R_sum.row(j) += R_it_slice_tt.row(index_list(0));
          } else {
            R_sum.row(j) += sum(R_it_slice_tt.rows(index_list), 0);
          }
        }
      }

      arma::vec denom2(index_list2.n_elem, fill::ones);
      if (G == 2 && index_list2.n_elem > 1) {
        denom2 += aux.col(0);
      } else if (index_list2.n_elem == 1) {
        denom2 += sum(aux.row(0));
      } else {
        denom2 += sum(aux, 1);
      }

      arma::vec denom_inv = 1.0 / denom2;
      // Rcout << denom_inv.t() << std::endl;

      for (int g = 0; g < (G-1); ++g) {
        arma::mat num2_mat = array2mat_1slice(num2, g);
        // Rcout << num2_mat.n_rows << std::endl;
        term2.row(g) += denom_inv.t() * num2_mat;
      }
    }
  }

  arma::mat inv_prior = arma::inv(sigma_beta2);
  arma::mat gradient_mat = R_sum - term2 - beta * inv_prior.t();

  // Flatten matrix into a vector using reshape
  arma::vec newgrad = vectorise(gradient_mat);

  return newgrad;
}

// [[Rcpp::depends("RcppArmadillo")]]
arma::mat hessian_beta(arma::vec beta_vec, int l, arma::cube R_it, List model_attributes, List parm, List hyp_parm) {

  // Extract model attributes
  int G = model_attributes["G"];
  int times = model_attributes["times"];
  arma::mat sigma_beta2 = hyp_parm["sigma.beta2"];
  arma::mat Z = as<arma::mat>(parm["Z"]);

  // Reshape beta_vec to matrix
  int beta_rows = G - 1;
  arma::mat beta = reshape(beta_vec, beta_rows, beta_vec.n_elem / beta_rows);

  int n = beta_vec.n_elem;
  arma::mat hess(n, n, fill::zeros);
  arma::vec term1(n*n, fill::zeros);
  arma::vec term2(n*n, fill::zeros);

  std::vector<unsigned int> ind;  // Use std::vector<int> to store indices

  for (int tt = 1; tt < times; ++tt) {
    arma::uvec index_list2 = find(Z.col(tt - 1) == l);
    int index_len = index_list2.n_elem;

    arma::mat num2(n*n, index_len, fill::zeros);
    arma::mat num3(n*n, index_len, fill::zeros);

    arma::mat R_it_slice_tt = array2mat_2slice(R_it, tt);
    arma::mat aux = exp(R_it_slice_tt.rows(index_list2) * beta.t());
    arma::mat R_it_selected = R_it_slice_tt.rows(index_list2);

    int i = 0;

    for (int j1 = 0; j1 < (G - 1); ++j1) {
      for (int j2 = 0; j2 < (G - 1); ++j2) {
        for (unsigned int r1 = 0; r1 < beta.n_cols; ++r1) {
          for (unsigned int r2 = 0; r2 < beta.n_cols; ++r2) {
            if ((j1 == j2) && (r1 == r2)) {
              num3.row(i).fill(datum::nan);
            } else if (j1 != j2) {
              arma::vec p1 = element_wise_multiply_vec(aux.col(j1), R_it_selected.col(r1));
              arma::vec p2 = element_wise_multiply_vec(aux.col(j2), R_it_selected.col(r2));
              arma::vec final_val1 = element_wise_multiply_vec(p1, p2);
              num3.row(i) = final_val1.t();

            } else if ((j1 == j2) && (r1 != r2)) {
              arma::vec p3 = element_wise_multiply_vec(aux.col(j1), R_it_selected.col(r1));
              arma::vec p4 = element_wise_multiply_vec(p3, R_it_selected.col(r2));
              // arma::vec final_val = element_wise_multiply_vec(p1, p2);
              num2.row(i) = p4.t();

              // num2[i,] <- as.vector(aux[index.list2, j1])*R.it[index.list2,tt,r1]*R.it[index.list2,tt,r2]

              arma::vec p5 = element_wise_multiply_vec(aux.col(j1), R_it_selected.col(r1));
              arma::vec p6 = element_wise_multiply_vec(aux.col(j2), R_it_selected.col(r2));
              arma::vec final_val2 = element_wise_multiply_vec(p5, p6);
              num3.row(i) = final_val2.t();

              // (as.vector(aux[index.list2,j1]) * R.it[index.list2,tt,r1])*
              // (as.vector(aux[index.list2,j2]) * R.it[index.list2,tt,r2])
              ind.push_back(i);  // Equivalent to ind <- c(ind, i)
            }
            i++;
          }
        }
      }
    }

    arma::vec denom2;
    arma::vec denom3;
    if (G == 2) {
      denom2 = 1 + aux;
      denom3 = arma::square(1 + aux);
    // } else if (index_len == 1) {
    //   denom2 = 1 + sum(aux);
    //   denom3 = arma::square(1 + sum(aux));
    } else {
      denom2 = 1 + sum(aux, 1);
      denom3 = arma::square(1 + sum(aux, 1));
    }

    arma::vec denom2_inv = 1.0 / denom2;
    arma::vec denom3_inv = 1.0 / denom3;

    for (unsigned int g = 0; g < num2.n_rows; ++g) {
      arma::mat num2_row = num2.row(g);
      arma::mat num3_row = num3.row(g);
      term1(g) += arma::as_scalar(denom2_inv.t() * num2_row.t());
      term2(g) += arma::as_scalar(denom3_inv.t() * num3_row.t());
    }
  }
  // Convert std::vector<int> to arma::uvec
  arma::uvec ind_arma(ind);
  term2(ind_arma) = -term1(ind_arma) + term2(ind_arma);

  arma::mat term2_reshaped = reshape_byrow(term2, beta_rows * beta_rows);

  for (int pos = 0; pos < (beta_rows * beta_rows); ++pos) {
    arma::rowvec term2_pos = term2_reshaped.row(pos);
    int elem_index = 0;
    for (int row_start = 0; row_start < n; row_start += beta_rows) {
      for (int col_start = 0; col_start < n; col_start += beta_rows) {
        int row_pos = pos / beta_rows;
        int col_pos = pos % beta_rows;
        hess(row_start + row_pos, col_start + col_pos) = term2_pos(elem_index);
        elem_index++;
      }
    }
  }

  arma::mat term3(beta_rows, beta.n_cols, fill::zeros);
  arma::mat term4(beta_rows, beta.n_cols, fill::zeros);

  for (int tt = 1; tt < times; tt++) {
    arma::uvec index_list2 = find(Z.col(tt - 1) == l);
    int index_len = index_list2.n_elem;

    if (index_len > 0) {
      arma::cube num4(beta_rows, index_len, beta.n_cols, fill::zeros);
      arma::cube num5(beta_rows, index_len, beta.n_cols, fill::zeros);

      arma::mat R_it_slice_tt = array2mat_2slice(R_it, tt);
      arma::mat aux = exp(R_it_slice_tt.rows(index_list2) * beta.t());

      for (int j = 0; j < beta_rows; ++j) {

        arma::mat R_it_slice_tt_sq = arma::square(R_it_slice_tt.rows(index_list2));
        arma::mat mat_temp = element_wise_multiply(aux.col(j), R_it_slice_tt_sq);

        // Assign mat to the first slice (index 0) of num4 manually
        for (unsigned int row = 0; row < mat_temp.n_rows; row++) {
          for (unsigned int col = 0; col < mat_temp.n_cols; col++) {
            num4(j, row, col) = mat_temp(row, col);
          }
        }

        arma::mat mat_temp1 = element_wise_multiply(aux.col(j), R_it_slice_tt.rows(index_list2));
        arma::mat mat_temp_sq = arma::square(mat_temp1);

        // Assign mat to the first slice (index 0) of num5 manually
        for (unsigned int row = 0; row < mat_temp_sq.n_rows; row++) {
          for (unsigned int col = 0; col < mat_temp_sq.n_cols; col++) {
            num5(j, row, col) = mat_temp_sq(row, col);
          }
        }
      }

      arma::vec denom4;
      arma::vec denom5;
      if (G == 2) {
        denom4 = 1 + aux;
        denom5 = arma::square(1 + aux);
      // } else if (index_len == 1) {
      //   denom4 = 1 + sum(aux);
      //   denom5 = arma::square(1 + sum(aux));
      } else {
        denom4 = 1 + sum(aux, 1);
        denom5 = arma::square(1 + sum(aux, 1));
      }

      arma::vec denom4_inv = 1.0 / denom4;
      arma::vec denom5_inv = 1.0 / denom5;

      for (int g = 0; g < beta_rows; g++) {
        term3.row(g) += denom4_inv.t() * array2mat_1slice(num4, g);
        term4.row(g) += denom5_inv.t() * array2mat_1slice(num5, g);
      }
    }
  }
  // Step 1: Calculate the inverse of sigma.beta2
  arma::mat inv_prior = arma::inv(sigma_beta2);

  // Step 2: Calculate diag.val using term1, term2, and inv_prior
  int i = 0; // C++ indexing starts at 0, so initialize to 0

  arma::vec diag_val(n, fill::zeros);  // Initialize diag.val with zeros

  for (int j = 0; j < (G - 1); j++) {
    for (unsigned int k = 0; k < beta.n_cols; k++) {
      // Adjust the diagonal element with term1, term2, and inv_prior
      diag_val(i) = -term3(j, k) + term4(j, k) - inv_prior(k, k);
      i++; // Move to the next diagonal element
    }
  }

  // Step 3: Fill the diagonal blocks in hess with diag.val values
  i = 0;  // Reset index for diag.val
  for (int d = 0; d < (G - 1); ++d) {  // Loop over diagonal positions within blocks
    for (unsigned int block = 0; block < beta.n_cols; ++block) {
      // Calculate the starting position of the current block
      int row_start = block * (G - 1);
      int col_start = block * (G - 1);

      // Place diag_val[i] in the (d, d) position of the current block in hess
      hess(row_start + d, col_start + d) = diag_val(i);

      // Move to the next element in diag_val
      i++;
    }
  }

  return hess;
}
