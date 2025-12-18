#' @title  Significance matrix of transition probability
#' @description We calculate the significance of regressors using transition probability
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param R.it   Regressor
#' @param trueval  Table of true group assignments, if applicable
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#' @param permutation relabeling of cluster assignment
#' @param r.level vector of levels to the value of regressor
#'
#' @importFrom grDevices dev.off pdf
#'
#' @return  An array of matrices for regressors to check their significance
#' @export
Q_significance <- function(Gibbs, R.it, trueval=NA, burnin = NA, permutation = NA, r.level){

  G <- dim(Gibbs$mu)[2]
  L <- dim(Gibbs$B)[3]
  S <- dim(Gibbs$Zit)[2]
  times <- dim(Gibbs$Zit)[3]
  n.iter <- dim(Gibbs$B)[1]
  n.reg <- dim(Gibbs$beta.lj)[4]

  if(is.na(burnin)){burnin <- round(dim(Gibbs$B)[1] / 10)}
  turns <- seq(burnin + 1, n.iter)

  if(any(is.na(permutation))){permutation <- 1:G}

  if(class(R.it)[1] == "data.frame"){R.it <- as.matrix(R.it)}
  if(class(R.it)[1] == "matrix"){
    if((n.reg) > dim(R.it)[2]){
      stop("number of regressors chosen is larger than available in dataset")
    }
    data.rit <- array(0, dim = c(S, times, dim(R.it)[2]))
    for(tt in 1:times){
      data.rit[,tt,] <- matrix(as.vector(t(R.it[(S*(tt-1)+1):(S*tt),])),
                               nrow=S, byrow=TRUE)
    }
  }else{
    if((n.reg) > dim(R.it)[3]){
      stop("number of regressors chosen is larger than available in dataset")
    }
    data.rit <- R.it
  }

  beta.lj <- Gibbs$beta.lj[turns,permutation,permutation[1:(G-1)],]

  sim.beta.mode <- array(NA,dim=c(G,G-1, n.reg))
  # run each time for BCFM and BDCFM:
  for(g in 1:G){
    for(gminus1 in 1:(G-1)){
      for(r in 1:(n.reg)){
        sim.beta.mode[g,gminus1,r] <- getmode(Gibbs$beta.lj[,g,gminus1,r])
      }
    }
  }


  aux<-rep(NA, (G-1))
  Q <- array(NA, dim=c(n.iter - burnin,G, G, length(r.level)))
  # Q0 <- array(NA, dim=c(n.iter - burnin,G, G))
  for(r.n in 1:length(r.level)){
    for(iter in 1:(n.iter - burnin)){
      for(l in 1:G){
        aux <- exp(c(1,r.level[r.n])%*%t(matrix(Gibbs$beta.lj[burnin+iter,l,,], nrow=(G-1))))
        Q[iter,l,,r.n] <- c(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
      }
    }
  }

  # significance

  sig <- array(NA, dim=c(G,G,length(r.level)-1))

  for(r.n in 2:length(r.level)){
    sig[,,r.n-1] <- apply(Q[,,,r.n-1] < Q[,,,r.n], c(2,3), mean)
  }

  return(sig)

}
