
#' @title Computes the Deviance Information Criterion with the integrated likelihood.
#' @description The function is for a Bayesian criterion for model selection and comparison, analogous to Akaike's Information Criterion (AIC) in frequentist statistics.
#'
#' @param data  The dataset
#' @param R.it  A matrix of 1s and regressors.
#' @param Gibbs  Gibbs sample derived form \code{BDCFMr} function
#' @param intercept Boolean valued indicator of intercept
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths as burn-in period
#'
#' @importFrom LaplacesDemon logit
#'
#' @return  D.bar, pD, DIC
#'
#' @export
BDCFMr_DIC <- function(data, R.it, Gibbs, intercept=T, burnin = NA){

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

  if(intercept){
    model.attributes$n.reg = n.reg - 1
  }else{
    model.attributes$n.reg = n.reg
  }

  # npars <- r*k - sum(seq(1,k)) + model.attributes$G*k + k + (model.attributes$G-1)*k*(k+1)/2 + r + k + model.attributes$G - 1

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

  if(is.na(burnin)){burnin <- round(n.iter / 10)}
  # if(length(dim(data.row)) == 3){data.row <- apply(data.row, 2, c)}
  turns <- seq(burnin + 1, n.iter)

  log.like.tot <- rep(0,length(turns))
  for(iteration in turns)
  {
    parm<-NULL

    if(model.attributes$n.reg == 0 & intercept==T | model.attributes$n.reg == 1 & intercept==F){
      if(G > 2 & k > 1){
        parm$init.prob <- Gibbs$init.prob[iteration,]
        parm$beta.lj<-array(Gibbs$beta.lj[iteration,,,], dim=c(G,G-1,(n.reg)))
        parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

        aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
        for(tt in 1:model.attributes$times){
          for(l in 1:model.attributes$G){
            aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
            parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
          }
        }
        mu <- Gibbs$mu[iteration,,]
        omega <-Gibbs$Omega[iteration,,,]
        B <- Gibbs$B[iteration,,]
        sigma2 <- Gibbs$sigma2[iteration,]
        # parm$tau2 <- Gibbs$tau2[iteration,]
        parm$y.mean <- mu %*% t(B)
        parm$y.var <- array(NA, dim = c(G,r,r))
        for(j in 1:G){
          parm$y.var[j,,] <- B %*% omega[j,,] %*% t(B) + diag(sigma2)
        }
      }
      else if(G == 2 & k > 1){
        parm$init.prob <- Gibbs$init.prob[iteration,]
        parm$beta.lj<-array(as.vector(Gibbs$beta.lj[iteration,,,]),dim=c(G,G-1,(n.reg)))
        parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

        aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
        for(tt in 1:model.attributes$times){
          for(l in 1:model.attributes$G){
            aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
            parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
          }
        }
        mu <- Gibbs$mu[iteration,,]
        omega <-Gibbs$Omega[iteration,,,]
        B <- Gibbs$B[iteration,,]
        sigma2 <- Gibbs$sigma2[iteration,]
        # parm$tau2 <- Gibbs$tau2[iteration,]
        parm$y.mean <- mu %*% t(B)
        parm$y.var <- array(NA, dim = c(G,r,r))
        for(j in 1:G){
          parm$y.var[j,,] <- B %*% omega[j,,] %*% t(B) + diag(sigma2)
        }
      }
      else if(G == 2 & k == 1){
        parm$init.prob <- Gibbs$init.prob[iteration,]
        parm$beta.lj<-array(as.vector(Gibbs$beta.lj[iteration,,,]),dim=c(G,G-1,(n.reg)))
        parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

        aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
        for(tt in 1:model.attributes$times){
          for(l in 1:model.attributes$G){
            aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
            parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
          }
        }
        mu <- Gibbs$mu[iteration,,]
        omega <- array(as.vector(Gibbs$Omega[iteration,,,]),dim=c(G,k,k))
        B <- cbind(Gibbs$B[iteration,,])
        sigma2 <- Gibbs$sigma2[iteration,]
        # parm$tau2 <- as.matrix(Gibbs$tau2[iteration,])
        parm$y.mean <- mu %*% t(B)
        parm$y.var <- array(NA, dim = c(G,r,r))
        for(j in 1:G){
          parm$y.var[j,,] <- omega[j,,] * B %*% t(B) + diag(sigma2)
        }
      }
      else if(G > 2 & k == 1){
        parm$init.prob <- Gibbs$init.prob[iteration,]
        parm$beta.lj<-array(Gibbs$beta.lj[iteration,,,], dim=c(G,G-1,(n.reg)))
        parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

        aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
        for(tt in 1:model.attributes$times){
          for(l in 1:model.attributes$G){
            aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
            parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
          }
        }
        mu <- Gibbs$mu[iteration,,]
        omega <- array(as.vector(Gibbs$Omega[iteration,,,]),dim=c(G,k,k))
        B <- cbind(Gibbs$B[iteration,,])
        sigma2 <- Gibbs$sigma2[iteration,]
        # parm$tau2 <- as.matrix(Gibbs$tau2[iteration,])
        parm$y.mean <- mu %*% t(B)
        parm$y.var <- array(NA, dim = c(G,r,r))
        for(j in 1:G){
          parm$y.var[j,,] <- omega[j,,] * B %*% t(B) + diag(sigma2)
        }
      }
    }else{
      if(G > 2 & k > 1){
        parm$init.prob <- Gibbs$init.prob[iteration,]
        parm$beta.lj<-Gibbs$beta.lj[iteration,,,]
        parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

        aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
        for(tt in 1:model.attributes$times){
          for(l in 1:model.attributes$G){
            aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
            parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
          }
        }
        mu <- Gibbs$mu[iteration,,]
        omega <-Gibbs$Omega[iteration,,,]
        B <- Gibbs$B[iteration,,]
        sigma2 <- Gibbs$sigma2[iteration,]
        # parm$tau2 <- Gibbs$tau2[iteration,]
        parm$y.mean <- mu %*% t(B)
        parm$y.var <- array(NA, dim = c(G,r,r))
        for(j in 1:G){
          parm$y.var[j,,] <- B %*% omega[j,,] %*% t(B) + diag(sigma2)
        }
      }
      else if(G == 2 & k > 1){
        parm$init.prob <- Gibbs$init.prob[iteration,]
        parm$beta.lj<-array(as.vector(Gibbs$beta.lj[iteration,,,]),dim=c(G,G-1,(n.reg)))
        parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

        aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
        for(tt in 1:model.attributes$times){
          for(l in 1:model.attributes$G){
            aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
            parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
          }
        }
        mu <- Gibbs$mu[iteration,,]
        omega <-Gibbs$Omega[iteration,,,]
        B <- Gibbs$B[iteration,,]
        sigma2 <- Gibbs$sigma2[iteration,]
        # parm$tau2 <- Gibbs$tau2[iteration,]
        parm$y.mean <- mu %*% t(B)
        parm$y.var <- array(NA, dim = c(G,r,r))
        for(j in 1:G){
          parm$y.var[j,,] <- B %*% omega[j,,] %*% t(B) + diag(sigma2)
        }
      }
      else if(G == 2 & k == 1){
        parm$init.prob <- Gibbs$init.prob[iteration,]
        parm$beta.lj<-array(as.vector(Gibbs$beta.lj[iteration,,,]),dim=c(G,G-1,(n.reg)))
        parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

        aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
        for(tt in 1:model.attributes$times){
          for(l in 1:model.attributes$G){
            aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
            parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
          }
        }
        mu <- Gibbs$mu[iteration,,]
        omega <- array(as.vector(Gibbs$Omega[iteration,,,]),dim=c(G,k,k))
        B <- cbind(Gibbs$B[iteration,,])
        sigma2 <- Gibbs$sigma2[iteration,]
        # parm$tau2 <- as.matrix(Gibbs$tau2[iteration,])
        parm$y.mean <- mu %*% t(B)
        parm$y.var <- array(NA, dim = c(G,r,r))
        for(j in 1:G){
          parm$y.var[j,,] <- omega[j,,] * B %*% t(B) + diag(sigma2)
        }
      }
      else if(G > 2 & k == 1){
        parm$init.prob <- Gibbs$init.prob[iteration,]
        parm$beta.lj<-Gibbs$beta.lj[iteration,,,]
        parm$Q <- array(NA, dim = c(model.attributes$S,model.attributes$times,G,G))

        aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
        for(tt in 1:model.attributes$times){
          for(l in 1:model.attributes$G){
            aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
            parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
          }
        }
        mu <- Gibbs$mu[iteration,,]
        omega <- array(as.vector(Gibbs$Omega[iteration,,,]),dim=c(G,k,k))
        B <- cbind(Gibbs$B[iteration,,])
        sigma2 <- Gibbs$sigma2[iteration,]
        # parm$tau2 <- as.matrix(Gibbs$tau2[iteration,])
        parm$y.mean <- mu %*% t(B)
        parm$y.var <- array(NA, dim = c(G,r,r))
        for(j in 1:G){
          parm$y.var[j,,] <- omega[j,,] * B %*% t(B) + diag(sigma2)
        }
      }
    }

    log.like <- loglik.recur.hmmr(data,model.attributes,parm)
    log.like.tot[iteration] <- sum(log.like)
  }

  D.bar <- -2*mean(log.like.tot)
  pD <- D.bar + 2*max(log.like.tot)
  DIC <- D.bar + pD
  result <- list(D.bar=D.bar, pD=pD, DIC=DIC)

  return(result)

}



