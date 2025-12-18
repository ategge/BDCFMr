#'
#' @title  Reorder the sequence of variables
#' @description It re-orders variables in dataset with factor analysis or principle component analysis
#'
#' @param data  The dataset
#' @param S The number of subjects
#' @param times  The number of timepoints in the dataset
#' @param R The number of variables
#' @param L The number of factors
#' @param G The number of clusters
#' @param covariance Whether the analysis uses covariance or correlation matrix.
#' @param fa Boolean value to find latent factor in the dataset using factor analysis (fa) if True or principal component analysis (pca) if False.
#' @param scale Boolean value to scale the dataset or not
#' @param permutation.out Boolean value to return both the reordered dataset and the sequence of variable.
#'
#' @return  The reordered sequence of variable in the dataset
#' @export
#'
variable.reorder <- function(data, S, times, R, L, G, covariance = FALSE, fa = TRUE, scale = F, permutation.out = F){

  if(is.data.frame(data)){data.return <- as.matrix(data)
  }else if(is.matrix(data)){data.return <- data
  }else{
    data.return = c()
    for(tt in 1:times){
      data.return = rbind(data.return,as.matrix(data[,,tt]))
    }
  }

  if(scale)data.return <- apply(data.return, 2, scale)


  if(!fa){

    r <- dim(data.return)[2]
    permutation = 1:r

    if(covariance){ # covariance
      A <- eigen(stats::cov(data.return))$vectors
    } else{ # correlation
      A <- eigen(stats::cor(data.return))$vectors
    }

    for(i in 1:(r-1))
    {
      indice = which.max(abs(A[,i]))
      if(i == 1)
      {
        permutation = c(permutation[indice],permutation[-indice])
        A = A[permutation,]
      }else
      {
        permutation = c(permutation[1:(i-1)], permutation[indice], permutation[-c(1:(i-1),indice)])
        remaining = i:r
        rem = which(remaining == indice)
        A[i:r,] = A[c(indice,remaining[-rem]),]
      }
      A[,i] = A[,i] / A[i,i]
      for(j in (i+1):r) A[,j] = A[,j] - A[i,j] * A[,i]
    }
  }

  if(fa){

    r <- dim(data.return)[2]
    permutation = 1:r

    if(covariance){
      A <- (psych::fa(data.return, nfactors = r, fm = "minres", rotate="none",covar=T)$loadings)
    }else{
      A <- (psych::fa(data.return, nfactors = r, fm = "minres", rotate="none",covar=F)$loadings)
    }

    for(i in 1:(r-1)){
      indice = which.max(abs(A[,i]))
      if(i == 1){
        permutation = c(permutation[indice],permutation[-indice])
        A = A[permutation,]
      }else{
        permutation = c(permutation[1:(i-1)], permutation[indice], permutation[-c(1:(i-1),indice)])
        remaining = i:r
        rem = which(remaining == indice)
        A[i:r,] = A[c(indice,remaining[-rem]),]
      }
      A[,i] = A[,i] / A[i,i]
      for(j in (i+1):r) A[,j] = A[,j] - A[i,j] * A[,i]
    }
  }

  data.return <- data.return[,permutation]

  data.2d <- data.return
  data.return <- array(0, dim = c(S, R, times))
  for(tt in 1:times){
    data.return[,,tt] <- matrix(as.vector(t(data.2d[(S*(tt-1)+1):(S*tt),])),
                                nrow=S, byrow=TRUE)
  }

  if(permutation.out){
    data.3d <- data.return
    data.return <- list()
    data.return[[1]] <- data.3d
    data.return[[2]] <- permutation
    names(data.return) <- c("data", "sequence")
  }

  return(data.return)
}
