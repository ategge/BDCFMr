#' @title  Gibbs sampler of BDCFMr using cpp and Metropolis-Hastings
#' @description  It runs Basic setting and information of the dataset:
#'  number of subjects, timepoints, variables, factors, groups and number of regressors. Then it gets a
#'  list of hyperparameters of \eqn{\Omega}, \eqn{\sigma^2} and \eqn{\mu} using k-means clustering and
#'  factor analysis. It finally gets a Gibbs sampler for common factors \eqn{X}, factor loadings \eqn{B},
#'  group mean \eqn{\mu}, group covariate \eqn{\Omega}, uniquenesses \eqn{\sigma^2}, coefficient of regressors \eqn{\beta_{lj}},
#'  transition probability matrix \eqn{Q}, group assignment \eqn{Z} and group initial probabilities \eqn{p}.
#'
#' @param data  The dataset
#' @param R.it Regressor matrix
#' @param S The number of subjects
#' @param times  The number of timepoints in the dataset
#' @param R The number of variables
#' @param L The number of factors
#' @param G The number of clusters
#' @param n.reg The number of regressors
#' @param n.iter  Total number of iterations
#' @param verbose  Print the results \code{every} iteration
#' @param thin The iteration that would be saved \code{every} iteration
#' @param intercept Boolean valued indicator of intercept. Default setting is TRUE.
#' @param covariance Whether the analysis uses covariance or correlation matrix.
#' @param method Finds latent factor in the dataset using factor analysis (fa) or principal component analysis (pca)
#' @param withX Boolean valued indicator of whether to return X estimate from MCMC. Default setting is FALSE.
#'
#' @return  List of Gibbs sampler of parameters described in description
#' @export
#'
BDCFMr_MH_cpp <- function(data, R.it, S, times, R, L, G, n.reg, n.iter, verbose= TRUE, thin, intercept=T, covariance, method, withX=F){

  if(G==1 | times==1){
    stop("Use BCFM for your data.")
  }

  # Check if the method is either "fa" or "pca" (case-insensitive)
  if (!(tolower(method) %in% c("fa", "pca"))) {
    stop("Choose a valid method")
  }

  if(length(dim(data)) > 3){
    stop("Your dataset can be 2-dimensional or have a 3rd dimension for time.")
  }

  if(G == 1 | times == 1){
    stop("BCFM is more appropriate for your setting than BDCFM.")
  }

  if(intercept == F & n.reg == 0){
    stop("Including atleast an intercept in the model is recommended.")
  }

  model.attributes <- initialize.hmmr.model.attributes(S = S, times = times,
                                                  R = R, L = L, G = G,
                                                  n.reg = n.reg)

  if(intercept){
    n.regs <- model.attributes$n.reg + 1
  }else{
    n.regs <- model.attributes$n.reg
  }

  if(is.data.frame(data)){data <- as.matrix(data)}
  if(is.matrix(data)){
    data.temp <- data
    data <- array(0, dim = c(model.attributes$S, model.attributes$R, model.attributes$times))
    for(tt in 1:model.attributes$times){
      data[,,tt] <- matrix(as.vector(t(data.temp[(model.attributes$S*(tt-1)+1):(model.attributes$S*tt),])),
                           nrow=model.attributes$S, byrow=TRUE)
    }
  }

  if(is.data.frame(R.it)){R.it <- as.matrix(R.it)}
  if(is.matrix(R.it)){
    if((n.reg) > dim(R.it)[2]){
      stop("number of regressors chosen is larger than available in dataset")
    }
    R.it.temp <- R.it
    R.it <- array(0, dim = c(model.attributes$S, model.attributes$times, dim(R.it.temp)[2]))
    for(tt in 1:model.attributes$times){
      R.it[,tt,] <- matrix(as.vector(t(R.it.temp[(model.attributes$S*(tt-1)+1):(model.attributes$S*tt),])),
                           nrow=model.attributes$S, byrow=TRUE)
    }
  }else{
    if((n.regs) > dim(R.it)[3]){
      stop("number of regressors chosen is larger than available in dataset")
    }
  }

  R.it <- array(R.it[,,1:(n.regs)],dim = c(model.attributes$S, model.attributes$times, (n.regs)))


  if(tolower(method) == "fa"){
    hyp.parm <- initialize.hmmr.hyp.parm(data, R.it, model.attributes, n.sigma = 2.2, n.s2.sigma = 0.1, n.tau = 1, n.s2.tau = 1, init.prob.exponent=2, sigma.beta = 1.4, covariance = covariance, diag.Psi = FALSE)
  }else{
    hyp.parm <- initialize.hmmr.hyp.parm.pca(data, R.it, model.attributes, n.sigma = 2.2, n.s2.sigma = 0.1, n.tau = 1, n.s2.tau = 1, init.prob.exponent=2, sigma.beta = 1.4, covariance = covariance, diag.Psi = FALSE)
  }

  c.num <- n.iter/thin

  Gibbs <- BDCFMrMHcpp_terminal(data, R.it, model.attributes, hyp.parm, n.iter, verbose=verbose, every=thin, intercept=intercept, covariance = covariance, withX = withX)
  # (data, model.attributes, hyp.parm, n.iter, verbose = verbose, every = thin, covariance = covariance)

  return(Gibbs)
}
