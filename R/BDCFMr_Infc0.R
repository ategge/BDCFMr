#' @title  Bayesian Information Criterion for HMM
#' @description  The function returns BIC of a Hidden Markov Model.
#'
#' @param data Simulated data.
#' @param R.it  A matrix of 1s and regressors.
#' @param Gibbs A list of parameters estimated using HMM model
#' @param threshold  The minimum percentage of sample each cluster requires. The default is atleast 5% of total subjects
#'  should be in each cluster.
#' @param burnin the burnin period after which estimated parameters converge
#' @param intercept Boolean valued indicator of intercept
#' @param covariance Whether the analysis uses covariance or correlation matrix. Keep it consistent with what was use for \code{BDCFM}.
#' param method Finds latent factor in the dataset using factor analysis (fa) or principal component analysis (pca)
#'
#' @return  The Information criterion of HMM.
#' @export
#'
#'
BDCFMr_Infc0 <- function(data, R.it, Gibbs, threshold=0.05, burnin = NA, intercept=T, covariance=T){

  if(length(dim(data)) > 3){
    stop("Your dataset can be 2-dimensional or have a 3rd dimension for time.")
  }

  n.iter <- dim(Gibbs$B)[1]
  S <- dim(Gibbs$Zit)[2]
  times <- dim(Gibbs$Zit)[3]
  n <- S * times
  r <- dim(Gibbs$B)[2]
  k <- dim(Gibbs$B)[3]
  G <- dim(Gibbs$mu)[2]
  n.reg <- dim(Gibbs$beta.lj)[4]

  model.attributes <- NULL
  model.attributes$S <- S
  model.attributes$times <- times
  model.attributes$R <- r
  model.attributes$L <- k
  model.attributes$G <- G

  npars <- (r*k-sum(seq(1,k))) + model.attributes$G*k + (k+(model.attributes$G-1)*k*(k+1)/2) + r + (model.attributes$G-1) + n.reg*(G*G-G)

  if(intercept){
    model.attributes$n.reg = n.reg - 1
  }else{
    model.attributes$n.reg = n.reg
  }

  if(class(R.it)[1] == "data.frame"){R.it <- as.matrix(R.it)}
  if(class(R.it)[1] == "matrix"){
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
    if((n.reg) > dim(R.it)[3]){
      stop("number of regressors chosen is larger than available in dataset")
    }
  }

  R.it <- array(R.it[,,1:(n.reg)],dim = c(model.attributes$S, model.attributes$times, (n.reg)))

  if(class(data)[1] == "data.frame"){data <- as.matrix(data)}
  if(class(data)[1] == "matrix"){
    data.temp <- data
    data <- array(0, dim = c(model.attributes$S, model.attributes$R, model.attributes$times))
    for(tt in 1:model.attributes$times){
      data[,,tt] <- matrix(as.vector(t(data.temp[(model.attributes$S*(tt-1)+1):(model.attributes$S*tt),])),
                           nrow=model.attributes$S, byrow=TRUE)
    }
  }

  # if(is.null(Gibbs$tau2)){Gibbs$tau2 <- Gibbs$tau}

  if(is.na(burnin)){burnin <- round(n.iter / 10)}
  # if(length(dim(data)) == 3){data <- apply(data, 2, c)}
  turns <- seq(burnin + 1, n.iter)

  # deal with n.reg 0 case:
  beta.lj <- array(Gibbs$beta.lj, dim = c(dim(Gibbs$beta.lj)[1], G, G-1, (n.reg)))

  parm<-NULL

  if(model.attributes$n.reg == 0 & intercept==T | model.attributes$n.reg == 1 & intercept==F){
    if(G > 2 & k > 1){
      parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
      parm$beta.lj<-array(apply(beta.lj[turns,,,],c(2,3),mean), dim=c(G,G-1,(n.reg)))
      parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

      aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
      for(tt in 1:model.attributes$times){
        for(l in 1:model.attributes$G){
          aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
          parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
        }
      }
      mu <- apply(Gibbs$mu[turns,,], c(2,3), mean)
      omega <-apply(Gibbs$Omega[turns,,,],c(2,3,4), mean)
      B <- apply(Gibbs$B[turns,,], c(2,3), mean)
      sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
      # parm$tau2 <- apply(Gibbs$tau2[turns,], 2, mean)
      parm$y.mean <- mu %*% t(B)
      parm$y.var <- array(NA, dim = c(G,r,r))
      for(j in 1:G){
        parm$y.var[j,,] <- B %*% omega[j,,] %*% t(B) + diag(sigma2)
      }
    }
    else if(G == 2 & k > 1){
      parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
      parm$beta.lj<-array(as.vector(apply(beta.lj[turns,,,],2,mean)),dim=c(G,G-1,(n.reg)))
      parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

      aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
      for(tt in 1:model.attributes$times){
        for(l in 1:model.attributes$G){
          aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
          parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
        }
      }
      mu <- apply(Gibbs$mu[turns,,], c(2,3), mean)
      omega <-apply(Gibbs$Omega[turns,,,],c(2,3,4), mean)
      B <- apply(Gibbs$B[turns,,], c(2,3), mean)
      sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
      # parm$tau2 <- apply(Gibbs$tau2[turns,], 2, mean)
      parm$y.mean <- mu %*% t(B)
      parm$y.var <- array(NA, dim = c(G,r,r))
      for(j in 1:G){
        parm$y.var[j,,] <- B %*% omega[j,,] %*% t(B) + diag(sigma2)
      }
    }
    else if(G == 2 & k == 1){
      parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
      parm$beta.lj<-array(as.vector(apply(beta.lj[turns,,,],2,mean)),dim=c(G,G-1,(n.reg)))
      parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

      aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
      for(tt in 1:model.attributes$times){
        for(l in 1:model.attributes$G){
          aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
          parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
        }
      }
      mu <- apply(Gibbs$mu[turns,,], 2, mean)
      omega <- array(as.vector(apply(Gibbs$Omega[turns,,,],2, mean)),dim=c(G,k,k))
      B <- cbind(apply(Gibbs$B[turns,,], 2, mean))
      sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
      # parm$tau2 <- as.matrix(mean(Gibbs$tau2[turns,]))
      parm$y.mean <- mu %*% t(B)
      parm$y.var <- array(NA, dim = c(G,r,r))
      for(j in 1:G){
        parm$y.var[j,,] <- omega[j,,] * B %*% t(B) + diag(sigma2)
      }
    }
    else if(G > 2 & k == 1){
      parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
      parm$beta.lj<-array(apply(beta.lj[turns,,,],c(2,3),mean), dim=c(G,G-1,(n.reg)))
      parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

      aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
      for(tt in 1:model.attributes$times){
        for(l in 1:model.attributes$G){
          aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
          parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
        }
      }
      mu <- apply(Gibbs$mu[turns,,], 2, mean)
      omega <- array(as.vector(apply(Gibbs$Omega[turns,,,],2, mean)),dim=c(G,k,k))
      B <- cbind(apply(Gibbs$B[turns,,], 2, mean))
      sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
      # parm$tau2 <- as.matrix(mean(Gibbs$tau2[turns,]))
      parm$y.mean <- mu %*% t(B)
      parm$y.var <- array(NA, dim = c(G,r,r))
      for(j in 1:G){
        parm$y.var[j,,] <- omega[j,,] * B %*% t(B) + diag(sigma2)
      }
    }
  }else{
    if(G > 2 & k > 1){
      parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
      parm$beta.lj<-apply(beta.lj[turns,,,],c(2,3,4),mean)
      parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

      aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
      for(tt in 1:model.attributes$times){
        for(l in 1:model.attributes$G){
          aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
          parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
        }
      }
      mu <- apply(Gibbs$mu[turns,,], c(2,3), mean)
      omega <-apply(Gibbs$Omega[turns,,,],c(2,3,4), mean)
      B <- apply(Gibbs$B[turns,,], c(2,3), mean)
      sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
      # parm$tau2 <- apply(Gibbs$tau2[turns,], 2, mean)
      parm$y.mean <- mu %*% t(B)
      parm$y.var <- array(NA, dim = c(G,r,r))
      for(j in 1:G){
        parm$y.var[j,,] <- B %*% omega[j,,] %*% t(B) + diag(sigma2)
      }
    }
    else if(G == 2 & k > 1){
      parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
      parm$beta.lj<-array(as.vector(apply(beta.lj[turns,,,],c(2,3),mean)),dim=c(G,G-1,(n.reg)))
      parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

      aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
      for(tt in 1:model.attributes$times){
        for(l in 1:model.attributes$G){
          aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
          parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
        }
      }
      mu <- apply(Gibbs$mu[turns,,], c(2,3), mean)
      omega <-apply(Gibbs$Omega[turns,,,],c(2,3,4), mean)
      B <- apply(Gibbs$B[turns,,], c(2,3), mean)
      sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
      # parm$tau2 <- apply(Gibbs$tau2[turns,], 2, mean)
      parm$y.mean <- mu %*% t(B)
      parm$y.var <- array(NA, dim = c(G,r,r))
      for(j in 1:G){
        parm$y.var[j,,] <- B %*% omega[j,,] %*% t(B) + diag(sigma2)
      }
    }
    else if(G == 2 & k == 1){
      parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
      parm$beta.lj<-array(as.vector(apply(beta.lj[turns,,,],c(2,3),mean)),dim=c(G,G-1,(n.reg)))
      parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

      aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
      for(tt in 1:model.attributes$times){
        for(l in 1:model.attributes$G){
          aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
          parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
        }
      }
      mu <- apply(Gibbs$mu[turns,,], 2, mean)
      omega <- array(as.vector(apply(Gibbs$Omega[turns,,,],2, mean)),dim=c(G,k,k))
      B <- cbind(apply(Gibbs$B[turns,,], 2, mean))
      sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
      # parm$tau2 <- as.matrix(mean(Gibbs$tau2[turns,]))
      parm$y.mean <- mu %*% t(B)
      parm$y.var <- array(NA, dim = c(G,r,r))
      for(j in 1:G){
        parm$y.var[j,,] <- omega[j,,] * B %*% t(B) + diag(sigma2)
      }
    }
    else if(G > 2 & k == 1){
      parm$init.prob <- apply(Gibbs$init.prob[turns,], 2, mean)
      parm$beta.lj<-apply(beta.lj[turns,,,],c(2,3,4),mean)
      parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

      aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
      for(tt in 1:model.attributes$times){
        for(l in 1:model.attributes$G){
          aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
          parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
        }
      }
      mu <- apply(Gibbs$mu[turns,,], 2, mean)
      omega <- array(as.vector(apply(Gibbs$Omega[turns,,,],2, mean)),dim=c(G,k,k))
      B <- cbind(apply(Gibbs$B[turns,,], 2, mean))
      sigma2 <- apply(Gibbs$sigma2[turns,], 2, mean)
      # parm$tau2 <- as.matrix(mean(Gibbs$tau2[turns,]))
      parm$y.mean <- mu %*% t(B)
      parm$y.var <- array(NA, dim = c(G,r,r))
      for(j in 1:G){
        parm$y.var[j,,] <- omega[j,,] * B %*% t(B) + diag(sigma2)
      }
    }
  }


  log.like<-loglik.recur.hmmr0(data,model.attributes,parm)
  # log.like.tot<-sum(log(rowSums(exp(log.like))))
  log.like.tot<-sum(log.like)

  # check mode of Zit over n.iter
  sim.Z.mode <- matrix(NA,model.attributes$S,model.attributes$times)
  # run each time for BCFM and BDCFM:
  for(s in 1:model.attributes$S){
    for(t in 1:model.attributes$times){
      sim.Z.mode[s,t] <- getmode(Gibbs$Zit[,s,t])
    }
  }

  # Flatten Zit matrix to a vector of cluster assignments
  # Z.mode.vec <- as.vector(sim.Z.mode)

  result <- NA

  # Calculate proportion of each cluster
  for(tt in 1:model.attributes$times){
    cluster_counts <- table(sim.Z.mode[,tt])
    cluster_proportions <- cluster_counts / model.attributes$S

    if(sum(cluster_proportions >= threshold) != G) {
      result <- Inf
    }
  }

  if(is.na(result)){
    # log.like.tot<-sum(rowSums(log.like))
    result <- npars*log(n) - 2*log.like.tot
  }

  return(result)

}


# 7.240025e-54 g2l2 penalization 618.0996
