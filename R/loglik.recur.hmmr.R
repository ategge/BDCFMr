#' @title  Log likelihood recursion
#' @description  The function returns likelihood of Hidden Markov Model.
#'
#' @param data  The dataset.
#' @param model.attributes model attributes are S, times, R, L, G and n.reg
#' @param parm cluster means(mu), cluster covariances(omega), init.prob, transition matrix Q,
#' factor loadings B, Error variance V(sigma2), variance of factor loading(tau2):
#' theta in the derivation.
#'
#' @return  The log likelihood of HMM.
#' @export
#'
loglik.recur.hmmr<-function(data, model.attributes, parm){

  # need loglstar.it instead? lstar.it value too small.
  logl.itj<-array(0,dim = c(model.attributes$S, model.attributes$times, model.attributes$G))
  # lstar.it <- matrix(NA,nrow=model.attributes$S, ncol=model.attributes$times)
  loglstar.it <- matrix(NA,nrow=model.attributes$S, ncol=model.attributes$times)
  # pi.itj<- array(0,dim = c(model.attributes$S, model.attributes$times, model.attributes$G))
  if(model.attributes$R>1){
    for(i in 1:model.attributes$S){
      for(j in 1:model.attributes$G){
        logl.itj[i,1,j] <- dmvnorm(t(data[i,,1]),parm$y.mean[j,],parm$y.var[j,,],log=T)+log(parm$init.prob[j])
      }

      # Try 2
      # log version
      loglstar.it[i,1]<-log(sum(exp(logl.itj[i,1,])))
      # pi.itj[i,1,]<-exp(logl.itj[i,1,]-loglstar.it[i,1])

      # REAL CODE: problem lstar.it too small. almost 0.
      # M.it <- max(logl.itj[i,1,])
      # lstar.it[i,1] <- sum(exp(logl.itj[i,1,]-M.it))
      # pi.itj[i,1,] <- exp(logl.itj[i,1,]-M.it)/lstar.it[i,1]
    }
    if(model.attributes$times>1){
      for(tt in 2:model.attributes$times){
        for(i in 1:model.attributes$S){
          for(j in 1:model.attributes$G){
            # calculate part of equation first to simplify.
            A<-log(sum(exp(logl.itj[i,tt-1,]+log(parm$Q[i,tt,,j]))))
            # for(l in 1:model.attributes$G){
            # sum over l.
            logl.itj[i,tt,j] <- A + dmvnorm(t(data[i,,tt]),parm$y.mean[j,],parm$y.var[j,,],log = T)
            # }
          }

          # try 2
          # log version
          M.it<-max(logl.itj[i,tt,]-loglstar.it[i,tt-1])
          A2<-log(sum(exp(logl.itj[i,tt,]-loglstar.it[i,tt-1]-M.it)))
          loglstar.it[i,tt]<-loglstar.it[i,tt-1]+M.it+A2
          # pi.itj[i,t,]<-exp(logl.itj[i,t,]-loglstar.it[i,t])

          # REAL CODE: problem lstar.it too small. almost 0.
          # M.it <- max(logl.itj[i,t,])
          # lstar.it[i,t] <- sum(exp(logl.itj[i,t,]-M.it))
          # pi.itj[i,t,] <- exp(logl.itj[i,t,]-M.it)/lstar.it[i,t]
        }
      }
    }
  }else{
    for(i in 1:model.attributes$S){
      for(j in 1:model.attributes$G){
        logl.itj[i,1,j] <- dnorm(data[i,,1],parm$y.mean[j,],sqrt(parm$y.var[j,,]),log = T)+log(parm$init.prob[j])
      }
      # Try 2
      # log version
      loglstar.it[i,1]<-log(sum(exp(logl.itj[i,1,])))
      pi.itj[i,1,]<-exp(logl.itj[i,1,]-loglstar.it[i,1])

      # M.it <- max(logl.itj[i,1,])
      # lstar.it[i,1] <- sum(exp(logl.itj[i,1,]-M.it))
      # pi.itj[i,1,] <- exp(logl.itj[i,1,]-M.it)/lstar.it[i,1]
    }
    if(times>1){
      for(tt in 2:model.attributes$times){
        for(i in 1:model.attributes$S){
          for(j in 1:model.attributes$G){
            A<-log(sum(exp(logl.itj[i,tt-1,]+log(parm$Q[i,tt,,j]))))
            # for(l in 1:model.attributes$G){
              # logl.itj[i,t,j] <- logl.itj[i,t,j] + logl.itj[i,t-1,l]*log(parm$Q[l,j])+dnorm(data[i,,t],parm$y.mean[j,],sqrt(parm$y.var[j,,]),log = T)
            # }
            logl.itj[i,tt,j] <- A + dnorm(data[i,,tt],parm$y.mean[j,],parm$y.var[j,,],log = T)
          }
          # try 2
          # log version
          M.it<-max(logl.itj[i,tt,]-loglstar.it[i,tt-1])
          A2<-log(sum(exp(logl.itj[i,tt,]-loglstar.it[i,tt-1]-M.it)))
          loglstar.it[i,tt]<-loglstar.it[i,tt-1]+M.it+A2
          pi.itj[i,tt,]<-exp(logl.itj[i,tt,]-loglstar.it[i,tt])

          # M.it <- max(logl.itj[i,t,])
          # lstar.it[i,t] <- sum(exp(logl.itj[i,t,]-M.it))
          # pi.itj[i,t,] <- exp(logl.itj[i,t,]-M.it)/(lstar.it[i,t])
        }
      }
    }
  }
  # change this when switching between loglstar.it vs lstar.it

  return(loglstar.iT=loglstar.it[,model.attributes$times])
}

