#' @title  Simulate a dataset
#' @description It simulates a high-dimensional temporal data.
#'
#' @param S The number of subjects
#' @param times  The number of timepoints in the dataset
#' @param R The number of variables
#' @param L The number of factors
#' @param G The number of clusters
#' @param n.reg The number of regressors
#' @param model.init.prob  True initial probabilities of the dataset
#' @param model.means True cluster mean of the dataset
#' @param model.omega True cluster covariance of the dataset
#' @param model.sigmaV True factor analysis uniqueness of the dataset
#' @param model.taus True factor loading variance of the dataset
#' @param model.B    True factor loading of the dataset
#' @param model.Q   True cluster transition probability of the dataset
#' @param model.beta   True regressor covariate to cluster transition probability of the dataset
#' @param R.it True regressors
#'
#' @return  The simulated dateset
#' @export
simulated.hmmr.data <- function(S=500,times=1,R=10,L=3,G=4,n.reg=1,model.init.prob,model.means,model.omega,model.sigmaV,model.taus,model.B, model.Q, model.beta, R.it){

  model.attributes <- initialize.hmmr.model.attributes(S = S, times =times, R = R, L = L, G = G, n.reg = n.reg)
  model.parm <- initialize.hmmr.model.parameters(model.attributes,model.init.prob,model.means,model.omega,
                                                model.sigmaV,model.taus, model.B, model.Q, model.beta, R.it)
  simulation = NULL

  simulation$data <- array(NA,c(model.attributes$S,model.attributes$R,model.attributes$times))

  # sequence to save the results for each participants
  simulation$pselected = matrix(NA,ncol = model.attributes$times,nrow = model.attributes$S)
  simulation$X = array(NA, c(model.attributes$S,model.attributes$L,model.attributes$times))

  # simulate cluster assignment
  simulation$pselected[,1]<-sample(length(model.parm$init.prob), model.attributes$S, replace=TRUE, prob = model.parm$init.prob)
  for(i in 1:model.attributes$S)for(tt in 2:model.attributes$times){
    simulation$pselected[i,tt] <- sample(length(model.parm$init.prob),1, prob = model.parm$model.Q[i,tt,simulation$pselected[i,tt-1],])
  }

  # simulate the data for all participants
  for(i in 1:model.attributes$S){
    for(tt in 1:model.attributes$times){
      # selecting the subgroup for the participant
      pselect <- simulation$pselected[i,tt]

      #Bring the ith group assignment
      muselect <- model.parm$model.means[pselect,]
      # select the covariance matrix for the subgroup
      Omegaselect <- model.parm$model.omega[pselect,,]

      # draw a the common factors from the corresponding normal distribution
      # need an if statement for this.
      if(length(muselect)==1){
        x.current <- stats::rnorm(1,muselect,Omegaselect)
      }else{
        x.current<-mvtnorm::rmvnorm(1, mean=muselect, sigma=Omegaselect)
      }
      # x.current <- x.current %*% solve(transM)
      # assign new data for the participants to Yit, do it by each timepoint
      simulation$data[i,,tt] <- x.current%*%t(model.parm$model.B) + mvtnorm::rmvnorm(1,rep(0,model.attributes$R),diag(model.parm$model.sigmaV))
      simulation$X[i,,tt] <- x.current

    }
  }

  simulation$B = model.parm$model.B

  return(simulation)
}
