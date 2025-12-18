# re-order variables in dataset with fa or pca
#
# @keywords internal
# @noRd
# variable.reorder <- function(data, model.attributes, covariance = FALSE, fa = TRUE, scale = F, permutation.out = F){
#
#   data.return <- data
#
#   if(scale)data.return <- apply(data.return, 2, scale)
#
#   r <- dim(data)[2]
#   permutation = 1:r
#
#   if(!fa){
#
#     if(covariance){ # covariance
#       A <- eigen(stats::cov(data.return))$vectors
#     } else{ # correlation
#       A <- eigen(stats::cor(data.return))$vectors
#     }
#
#     for(i in 1:(r-1))
#     {
#       indice = which.max(abs(A[,i]))
#       if(i == 1)
#       {
#         permutation = c(permutation[indice],permutation[-indice])
#         A = A[permutation,]
#       }else
#       {
#         permutation = c(permutation[1:(i-1)], permutation[indice], permutation[-c(1:(i-1),indice)])
#         remaining = i:r
#         rem = which(remaining == indice)
#         A[i:r,] = A[c(indice,remaining[-rem]),]
#       }
#       A[,i] = A[,i] / A[i,i]
#       for(j in (i+1):r) A[,j] = A[,j] - A[i,j] * A[,i]
#     }
#   }
#
#   if(fa){
#     if(covariance){
#       A <- psych::fa(data.return, nfactors = r, fm="minres", rotate = "none", covar=TRUE)$loadings
#     }else{
#       A <- psych::fa(data.return, nfactors = r, fm="minres", rotate = "none", covar=FALSE)$loadings
#     }
#
#     # if(L == 1){
#     #   indice = which.max(abs(A[,1]))
#     #   permutation = c(permutation[indice],permutation[-indice])
#     #   A = A[permutation,]
#     # }
#     # if(L > 1){
#     L = r
#     for(i in 1:(L-1)){
#       indice = which.max(abs(A[,i]))
#       if(i == 1){
#         permutation = c(permutation[indice],permutation[-indice])
#         A = A[permutation,]
#       }else{
#         permutation = c(permutation[1:(i-1)], permutation[indice], permutation[-c(1:(i-1),indice)])
#         remaining = i:r
#         rem = which(remaining == indice)
#         A[i:r,] = A[c(indice,remaining[-rem]),]
#       }
#       A[,i] = A[,i] / A[i,i]
#       for(j in (i+1):L) A[,j] = A[,j] - A[i,j] * A[,i]
#     }
#     # }
#   }
#
#   data.return <- data.return[,permutation]
#
#   data.2d <- data.return
#   data.return <- array(0, dim = c(model.attributes$S, model.attributes$R, model.attributes$times))
#   for(tt in 1:model.attributes$times){
#     data.return[,,tt] <- matrix(as.vector(t(data.2d[(model.attributes$S*(tt-1)+1):(model.attributes$S*tt),])),
#                             nrow=model.attributes$S, byrow=TRUE)
#   }
#
#   if(permutation.out){
#     data.3d <- data.return
#     data.return <- list()
#     data.return[[1]] <- data.3d
#     data.return[[2]] <- permutation
#     names(data.return) <- c("data", "permutation")
#   }
#
#   return(data.return)
# }


#' Get the mode of a vector
#'
#' @keywords internal
#' @noRd
getmode <- function(v){
  uniqv <- unique(v)
  uniqv[which.max(tabulate(match(v,uniqv)))]
}

#' Get the full conditional value for each beta moving from cluster l
#'
#' @keywords internal
#' @noRd
fullconditional.betalj <- function(beta.vec, param, R.it, parm, hyp.parm, model.attributes){

  #assign l value
  l <- param

  # reconstruct beta.lj
  beta <- matrix(beta.vec, nrow=(model.attributes$G-1))

  R.sum <- matrix(0, nrow = (model.attributes$G-1), ncol = ncol(beta))
  for(j in 1:(model.attributes$G-1)){
    for(tt in 2:model.attributes$times){
      index.list <- which((parm$Z[,tt-1]==l)&(parm$Z[,tt]==j))
      if(length(index.list) != 0){
        if(ncol(beta) == 1 & length(index.list) > 1){
          R.sum[j,] <- R.sum[j,] + sum(R.it[index.list,tt,])
        }else if(length(index.list) == 1){
          R.sum[j,] <- R.sum[j,] + (R.it[index.list,tt,])
        }else{
          R.sum[j,] <- R.sum[j,] + colSums(R.it[index.list,tt,])
        }
      }
    }
  }
  log.num <- sum(beta*R.sum)
  log.denom <- 0
  for(tt in 2:model.attributes$times){
    index.list <- which(parm$Z[,tt-1]==l)
    if(length(index.list) != 0){
      aux <- exp(R.it[,tt,]%*%t(beta))
      if(model.attributes$G == 2 & length(index.list) > 1){
        log.denom <- log.denom + sum(log(1 + (aux[index.list, ])))
      }else if(length(index.list) == 1){
        log.denom <- log.denom + sum(log(1 + sum(aux[index.list, ])))
      }else{
        log.denom <- log.denom + sum(log(1 + rowSums(aux[index.list, ])))
      }
    }
  }

  # log.num - log.denom + sum(stats::dnorm(beta, mean=0, sd=hyp.parm$sigma.beta, log=T))
  # for zellner's g prior
  log.num - log.denom + sum(mvtnorm::dmvnorm(beta, rep(0,ncol(beta)), hyp.parm$sigma.beta2, log=T))
}

#'  Matrix Moore Penrose Matrix
#'
#' @keywords internal
#' @noRd
matrix.Moore.Penrose <- function(H){
  # Computes Moore Penrose generalized inverse of symmetric matrix using spectral decomposition
  if (nrow(H) == 1) {
    H.MP <- matrix(1 / H, nrow = 1, ncol = 1)
  } else{
    H.eigen = eigen(H)
    inverse.values = rep(0,nrow(H))
    inverse.values[abs(H.eigen$values) > 10^(-10)] = 1 / H.eigen$values[abs(H.eigen$values) > 10^(-10)]
    H.MP = H.eigen$vectors %*% diag(inverse.values) %*% t(H.eigen$vectors)
  }
  H.MP
}

#'  Matrix Moore Penrose Matrix square root
#'
#' @keywords internal
#' @noRd
matrix.MP.sqrt <- function(H)
{
  # Computes symmetric square root of nonnegative definite symmetric matrix using spectral decomposition

  if (nrow(H) == 1) {
    H.MP.sqrt <- matrix(1 / sqrt(H), nrow=1, ncol=1)
  }else{
    H.eigen = eigen(H)
    H.eigen.values = H.eigen$values

    inverse.values = rep(0,nrow(H))
    inverse.values[abs(H.eigen$values) > 10^(-10)] = 1/H.eigen$values[abs(H.eigen$values) > 10^(-10)]
    H.MP.sqrt = H.eigen$vectors %*% diag(sqrt(inverse.values)) %*% t(H.eigen$vectors)
  }

  H.MP.sqrt
}



#' Get the gradient for each beta from cluster l
#'
#' @keywords internal
#' @noRd
gradient <- function(beta.vec, l, R.it, model.attributes, parm, hyp.parm){

  # reconstruct beta.lj
  beta <- matrix(beta.vec, nrow=(model.attributes$G-1))


  R.sum <- matrix(0, nrow = (model.attributes$G-1), ncol = ncol(beta))
  # denom2 <- 0
  term2 <- matrix(0, nrow=(model.attributes$G-1), ncol = ncol(beta))

  for(tt in 2:model.attributes$times){

    index.list2  <- which((parm$Z[,tt-1]==l))

    if(length(index.list2) != 0){
      num2 <- array(0, dim = c((model.attributes$G-1), length(index.list2), ncol(beta)))

      aux <- exp(R.it[,tt,]%*%t(beta))

      for(j in 1:(model.attributes$G-1)){

        num2[j,,] <- as.vector(aux[index.list2, j]) * R.it[index.list2,tt,]

        index.list <- which((parm$Z[,tt-1]==l)&(parm$Z[,tt]==j))

        if(length(index.list) != 0){
          # number of regressors +- intercept
          if(ncol(beta) == 1 & length(index.list) > 1){
            R.sum[j,] <- R.sum[j,] + sum(R.it[index.list,tt,])
          }else if(length(index.list) == 1){
            R.sum[j,] <- R.sum[j,] + (R.it[index.list,tt,])
          }else{
            R.sum[j,] <- R.sum[j,] + colSums(R.it[index.list,tt,])
          }
        }
      }
      if(model.attributes$G == 2 & length(index.list2) > 1){
        denom2 <- 1 + (aux[index.list2,])
      }else if(length(index.list2) == 1){
        denom2 <- 1 + sum(aux[index.list2,])
      }else{
        denom2 <- 1 + rowSums(aux[index.list2,])
      }

      for(g in 1:(model.attributes$G-1)){
        term2[g,] <- term2[g,] + (1/denom2) %*% num2[g,,]
      }
    }
  }
  # as.vector(R.sum - term2 - (1/hyp.parm$sigma.beta)^2 * beta)
  # for zellner's g prior
  inv.prior <- solve(hyp.parm$sigma.beta2)
  as.vector(R.sum - term2 - beta %*% t(inv.prior))
}

#' Get the hessian matrix for each beta from cluster l
#'
#' @keywords internal
#' @noRd
hessian.beta <- function(beta.vec, l, R.it, model.attributes, parm, hyp.parm){

  # reconstruct beta.lj
  beta <- matrix(beta.vec, nrow=(model.attributes$G-1))

  n = length(beta.vec)
  hess <- matrix(0, nrow = n, ncol = n)

  term1 <- rep(0, (n*n))
  term2 <- rep(0, (n*n))

  for(tt in 2:model.attributes$times){

    index.list2  <- which((parm$Z[,tt-1]==l))
    num2 <- matrix(0, nrow=(n*n), ncol=length(index.list2))
    num3 <- matrix(0, nrow=(n*n), ncol=length(index.list2))

    # S X (G-1)
    aux <- exp(R.it[,tt,]%*%t(beta))

    i = 1
    ind <- c()
    for(j1 in 1:(model.attributes$G-1)){
      for(j2 in 1:(model.attributes$G-1)){
        for(r1 in 1:ncol(beta)){
          for(r2 in 1:ncol(beta)){
            if((j1 == j2) & (r1 == r2)){
              num3[i,] <- rep(NA, length(index.list2))
            }else if((j1 != j2)){
              num3[i,] <- (as.vector(aux[index.list2,j1]) * R.it[index.list2,tt,r1]) *
                (as.vector(aux[index.list2,j2]) * R.it[index.list2,tt,r2])
            }else if((j1 == j2) & (r1 != r2)){
              num2[i,] <- as.vector(aux[index.list2, j1])*R.it[index.list2,tt,r1]*R.it[index.list2,tt,r2]

              num3[i,] <- (as.vector(aux[index.list2,j1]) * R.it[index.list2,tt,r1])*
                (as.vector(aux[index.list2,j2]) * R.it[index.list2,tt,r2])

              ind <- c(ind, i)
            }
            i = i + 1
          }
        }
      }
    }
    if(model.attributes$G == 2){
      denom2 <- 1 + (aux[index.list2,])
      denom3 <- (1 + (aux[index.list2,]))^2
    }
    else if(length(index.list2) == 1){
      denom2 <- 1 + sum(aux[index.list2,])
      denom3 <- (1 + sum(aux[index.list2,]))^2
    }
    else{
      denom2 <- 1 + rowSums(aux[index.list2,])
      denom3 <- (1 + rowSums(aux[index.list2,]))^2
    }
    for(g in 1:dim(num2)[1]){
      term1[g] <- term1[g] + (1/denom2) %*% num2[g,]
      term2[g] <- term2[g] + (1/denom3) %*% num3[g,]
    }
  }
  term2[ind] <- -term1[ind] + term2[ind]

  # vec_reshaped will be an array where each slice corresponds to the elements for one position
  # across all submatrices
  term1_reshaped <- matrix(term2, nrow = (model.attributes$G-1)^2, byrow = TRUE)

  # Fill each position in the submatrices
  for (pos in 1:((model.attributes$G-1)^2)) {
    term1_pos <- term1_reshaped[pos, ]
    elem_index <- 1
    for (row_start in seq(1, n, by = (model.attributes$G-1))) {
      for (col_start in seq(1, n, by = (model.attributes$G-1))) {
        row_pos <- (pos - 1) %/% (model.attributes$G-1) + 1
        col_pos <- (pos - 1) %% (model.attributes$G-1) + 1
        hess[row_start + row_pos - 1, col_start + col_pos - 1] <- term1_pos[elem_index]
        elem_index <- elem_index + 1
      }
    }
  }

  term1 <- matrix(0, nrow=(model.attributes$G-1), ncol = ncol(beta))
  term2 <- matrix(0, nrow=(model.attributes$G-1), ncol = ncol(beta))
  for(tt in 2:model.attributes$times){
    index.list2  <- which((parm$Z[,tt-1]==l))
    if(length(index.list2) != 0){
      num2 <- array(0, dim = c((model.attributes$G-1), length(index.list2), ncol(beta)))
      num3 <- array(0, dim = c((model.attributes$G-1), length(index.list2), ncol(beta)))

      # S X G-1
      aux <- exp(R.it[,tt,]%*%t(beta))

      for(j in 1:(model.attributes$G-1)){
        num2[j,,] <- as.vector(aux[index.list2, j])*R.it[index.list2,tt,]^2

        num3[j,,] <- (as.vector(aux[index.list2, j]) * R.it[index.list2,tt,])^2
      }
      if(model.attributes$G == 2){
        denom2 <- 1 + (aux[index.list2,])
        denom3 <- (1 + (aux[index.list2,]))^2
      }
      else if(length(index.list2) == 1){
        denom2 <- 1 + sum(aux[index.list2,])
        denom3 <- (1 + sum(aux[index.list2,]))^2
      }
      else{
        denom2 <- 1 + rowSums(aux[index.list2,])
        denom3 <- (1 + rowSums(aux[index.list2,]))^2
      }
      for(g in 1:(model.attributes$G-1)){
        term1[g,] <- term1[g,] + (1/denom2) %*% num2[g,,]
        term2[g,] <- term2[g,] + (1/denom3) %*% num3[g,,]
      }
    }
  }

  # diag(hess) <- as.vector(-term1 + term2 - (1/hyp.parm$sigma.beta)^2)
  # for zellner's g prior
  inv.prior <- solve(hyp.parm$sigma.beta2)
  # Apply the prior penalty using inv.prior across each column of beta in the Hessian
  i = 1
  diag.val <- rep(0,n)
  for (j in 1:(model.attributes$G - 1)) {
    for (k in 1:ncol(beta)) {
      diag.val[i] <- -term1[j, k] + term2[j, k] - inv.prior[k, k]  # Adjust diagonal with sigma_beta_inv
      i = i + 1
    }
  }

  i <- 1  # Index for diag.val
  # Loop over the diagonals of each block
  for (d in 1:(model.attributes$G - 1)) {  # d represents the diagonal position within each block
    for (block in 1:ncol(beta)) {
      # Calculate the starting position of the current block
      row_start <- (block - 1) * (model.attributes$G - 1) + 1
      col_start <- (block - 1) * (model.attributes$G - 1) + 1

      # Place the diag.val[diag_idx] value in the (d, d) position of the current block
      hess[row_start + d - 1, col_start + d - 1] <- diag.val[i]

      # Move to the next element in diag.val
      i <- i + 1
    }
  }

  return(hess)
}

#' A transformation matrix that turns a matrix satisfying Bayesian hierarchical constraint
#'
#' @keywords internal
#' @noRd
leading.one <- function(X){

  Xmat <- X
  k <- ncol(X)
  l <- 1
  # diag matrix of 1s. dim ncol(X) by ncol(X)
  Imat <- diag(ncol(X))
  Imat.list <- vector("list", length = sum(1:ncol(X)))
  for(i in 1:k){
    for(j in 1:i){
      if(j == i){Imat.list[[l]] <- Imat
      Imat.list[[l]][j,j] <- 1/Xmat[j,j]
      Xmat <- Xmat %*% Imat.list[[l]]
      l <- l + 1
      }
      if(j < i){
        Imat.list[[l]] <- Imat
        Imat.list[[l]][j,i] <- -Xmat[j,i]
        Xmat <- Xmat %*% Imat.list[[l]]
        l <- l + 1
      }
    }
  }

  result <- Imat
  for(i in 1:length(Imat.list)){result <- result %*% Imat.list[[i]]}
  return(result)
}


#' identity of Z matrix
#'
#' @keywords internal
#' @noRd
identity<-function(Z.it, g=NULL, l, i, t){
  if(t != 1){
    if(!is.null(g)){
      if(Z.it[i,t] == g & Z.it[i,t-1] == l)return(1)else{return(0)}
    }else{
      if(Z.it[i,t-1] == l)return(1)else{return(0)}}
  }else{
    # the case where t=1; then can't check for t-1
    if(!is.null(g)){
      if(Z.it[i,t] == g)return(1)else{return(0)}
    }else{return(1)}
  }
}

#' Build model attributes from the dataset
#'
#' @keywords internal
#' @noRd
initialize.hmmr.model.attributes <- function(S=216,times=5,R=9,L=3,G=4,n.reg=1,intercept=T){

  model.attributes = NULL

  # number of participants
  model.attributes$S = S
  # number of timepoints
  model.attributes$times = times
  # number of variables
  model.attributes$R = R
  # Number of factors
  model.attributes$L = L
  # Number of groups
  model.attributes$G = G
  # Number of regressors
  model.attributes$n.reg = n.reg

  return(model.attributes)
}

#' Basic model parameters of initial probs, mus, Omegas, uniquenesses, factor loadings, and Qs to generate a sample dataset
#'
#' @keywords internal
#' @noRd
initialize.hmmr.model.parameters <- function(model.attributes,init.prob,model.means,model.omega, model.sigmaV,
                                             model.taus=NA, model.B=NA, model.Q=NA, beta.comb, R.it, intercept=T){
  model.parm = NULL

  model.parm$init.prob = init.prob
  model.parm$model.means = model.means
  model.parm$model.omega = model.omega
  model.parm$model.sigmaV =  model.sigmaV
  model.parm$model.taus = model.taus
  model.parm$model.B = model.B
  model.parm$model.Q = model.Q

  if(intercept){
    n.reg <- model.attributes$n.reg + 1
    R.it <- array(R.it[,,1:(n.reg)],dim = c(model.attributes$S, model.attributes$times, (n.reg)))
  }else{
    n.reg <- model.attributes$n.reg
    R.it <- array(R.it[,,2:(n.reg)],dim = c(model.attributes$S, model.attributes$times, (n.reg)))
  }

  if((n.reg) > dim(R.it)[3]){
    stop("number of regressors chosen is larger than available in dataset")
  }


  # ?NaNs produced in the matrix. Is this supposed to happen?
  if (is.na(model.B)){
    Bsim<-matrix(0,model.attributes$R,model.attributes$L)
    for (j in 1:model.attributes$L){ Bsim[j,j]<-1 }
    for(l in 1:model.attributes$L){ # columns
      Bsim[(l+1):model.attributes$R,l] = stats::rnorm(model.attributes$R-l, 0,sqrt(model.taus[l]))
    }
    model.parm$model.B = Bsim
  }
  if(all(is.na(model.Q))){
    # estimated from the RECOVER data set
    model.parm$beta <- beta.comb
    Qsim <- array(NA, dim=c(model.attributes$S,model.attributes$times,model.attributes$G,ncol=model.attributes$G))
    aux<-rep(NA, (model.attributes$G-1))
    for(i in 1:model.attributes$S){
      for(tt in 1:model.attributes$times){
        for(l in 1:model.attributes$G){
          for(j in 1:(model.attributes$G-1)){
            aux[j] <- exp(t(beta.comb[l,j,])%*%R.it[i,tt,])
          }
          Qsim[i,tt,l,] <- c(aux/(1+sum(aux)),1/(1+sum(aux)))
        }

      }
    }
    model.parm$model.Q = Qsim
  }

  return(model.parm)
}

#' Initialize hyperparmeters for BDCFM model using pca and k-means
#'
#' @keywords internal
#' @noRd
initialize.hmmr.hyp.parm.pca = function(data, R.it, model.attributes, n.sigma = 2.2, n.s2.sigma = 0.1, n.tau = 1, n.s2.tau = 1,omega.diag.nu = 2, init.prob.exponent, sigma.beta = NA, covariance=FALSE, diag.Psi = FALSE, vague.mu = FALSE, zero.mu = FALSE){

  threshold <- round(model.attributes$R + 0.5 - 0.5 * sqrt( 1 + 8 * model.attributes$R))
  if(model.attributes$L > threshold){
    stop(paste0(model.attributes$L, " factors are too many for ", model.attributes$R, " variables"))
  }

  # reformat data to long (2 dimensions) form instead of 3 dimension,i.e 200,20,5 to 1000,20
  # wide form
  data.matrix = c()
  for(tt in 1:model.attributes$times){
    data.matrix = rbind(data.matrix,as.matrix(data[,,tt]))
  }

  ##### --- Run PCA of data.matrix --- #####

  # eigen(stats::cov(data.matrix))$vectors:eigen mat of 20X20 and model.attributes$L(no. of factors) is 3.
  if(covariance){ # covariance
    eigstacked <- eigen(stats::cov(data.matrix))$vectors[,1:model.attributes$L]
  } else{ # correlation
    eigstacked <- eigen(stats::cor(data.matrix))$vectors[,1:model.attributes$L]
  }

  # PC "common factors", get through covariance/correlation
  data.PCAX <- data.matrix %*% eigstacked

  # create transformation matrix
  if(model.attributes$L > 1){transM <- leading.one(eigstacked)}
  if(model.attributes$L == 1){transM <- leading.one(cbind(eigstacked))}
  # save(transM,file = "questions.RData")

  # get "common factors" corresponding to lower trapezoid factor loadings matrix
  data.PCAX.transformed <- data.PCAX %*% solve(t(transM))


  ##### --- Separate the common factors by assigned groups --- #####
  # kmeans clustering on the FA "common factors"

  n.iter <- 50
  kclust.assigned <- matrix(NA, nrow(data.matrix), n.iter)
  kclust.sse <- matrix(NA, nrow(data.matrix), n.iter)

  for(i in 1:n.iter){
    set.seed(round(stats::runif(1)*1000))
    # model.attributes$G: groups=4
    # centers is the number of clusters
    currentkmeans <- stats::kmeans(data.PCAX.transformed, centers = model.attributes$G)
    for(j in 1:nrow(data.matrix)){
      kclust.sse[j,i] <- sum((data.PCAX.transformed[j,] - currentkmeans$centers[currentkmeans$cluster[j],])^2)
    }
    kclust.assigned[,i] <- currentkmeans$cluster
  }
  # kclust.sse dim is 1000X50. kclust.dist is vector of length 50
  kclust.dist <- apply(kclust.sse, 2, sum)
  # which.min: Determines the location, i.e., index of the (first) minimum or maximum of a numeric (or logical) vector.
  # finds the cluster with min dist and chooses that col of cluster
  data.clust <- kclust.assigned[,which.min(kclust.dist)]
  # order the frequency of cluster:1,2,3,4 occurence is decreasing order
  data.clust.order = order(table(data.clust), decreasing=TRUE)
  data.clust.new = rep(NA,nrow(data.matrix))

  # c(1,2,3,4)[FALSE  TRUE FALSE FALSE]
  for(i in 1:nrow(data.matrix)){
    data.clust.new[i] = (1:model.attributes$G)[data.clust[i] == data.clust.order]
  }
  data.clust = data.clust.new

  # prior parameter estimates for the Inverse Wishart Distribution
  Omega.Psi <- array(NA,c(model.attributes$G,model.attributes$L,model.attributes$L))
  mu.m <- array(NA,c(model.attributes$G,model.attributes$L))
  mu.C <- array(NA,c(model.attributes$G,model.attributes$L,model.attributes$L))

  if(diag.Psi){
    # the omega_1 est.
    # A = LDL*
    Omega.Psi[1,,] <- stats::cov(data.PCAX.transformed[data.clust == 1,])
    # lower triangular matrix
    Omega.L1 <- fastmatrix::ldl(Omega.Psi[1,,])$lower
    # diagonal matrix
    Omega.d1 <- fastmatrix::ldl(Omega.Psi[1,,])$d
    Omega.Psi[1,,] <- diag(Omega.d1)
    mu.m[1,] <- solve(Omega.L1) %*% apply(data.PCAX.transformed[data.clust == 1,], 2, mean)
    mu.C[1,,] <- Omega.Psi[1,,]
    if(vague.mu){mu.C[1,,] <- mu.C[1,,] * model.attributes$S * model.attributes$times}
    for (g in 2:model.attributes$G){
      if(model.attributes$L > 1){Omega.Psi[g,,] <- diag(model.attributes$L)}
      if(model.attributes$L == 1){Omega.Psi[g,,] <- 1}
      mu.m[g,] <- apply(data.PCAX.transformed[data.clust == g,], 2, mean)
      mu.C[g,,] <- Omega.Psi[g,,]
      if(vague.mu){mu.C[g,,] <- mu.C[g,,] * model.attributes$S * model.attributes$times}
    }
  }

  if(!diag.Psi){
    for (g in 1:model.attributes$G){
      if(model.attributes$L > 1){
        if(g == 1){
          Omega.Psi[1,,] <- stats::cov(data.PCAX.transformed[data.clust == 1,])
          Omega.L1 <- fastmatrix::ldl(Omega.Psi[1,,])$lower
          Omega.d1 <- fastmatrix::ldl(Omega.Psi[1,,])$d
          Omega.Psi[1,,] <- diag(Omega.d1)
          mu.m[1,] <- solve(Omega.L1) %*% apply(data.PCAX.transformed[data.clust == 1,], 2, mean)
          mu.C[1,,] <- Omega.Psi[1,,]
          if(vague.mu){mu.C[1,,] <- mu.C[1,,] * model.attributes$S * model.attributes$times}
        }
        if(g > 1){
          Omega.Psi[g,,] <- stats::cov(data.PCAX.transformed[data.clust == g,])
          Omega.Psi[g,,] <- solve(Omega.L1) %*% Omega.Psi[g,,] %*% t(solve(Omega.L1))
          mu.m[g,] <- solve(Omega.L1) %*% apply(data.PCAX.transformed[data.clust == g,], 2, mean)
          mu.C[g,,] <- Omega.Psi[g,,]
          if(vague.mu){mu.C[g,,] <- mu.C[g,,] * model.attributes$S * model.attributes$times}
        }
      }
      if(model.attributes$L == 1){
        Omega.Psi[g,,] <-stats::var(data.PCAX.transformed[data.clust == g,])
        mu.m[g,] <- mean(data.PCAX.transformed[data.clust==g,])
        mu.C[g,,] <- Omega.Psi[g,,]
        if(vague.mu){mu.C[g,,] <- mu.C[g,,] * model.attributes$S * model.attributes$times}
      }
    }
  }

  if(model.attributes$G > 1 & model.attributes$L > 1){
    for(g in 2:model.attributes$G){
      if(!isSymmetric(Omega.Psi[g,,])){Omega.Psi[g,,][lower.tri(Omega.Psi[g,,])] = t(Omega.Psi[g,,])[lower.tri(Omega.Psi[g,,])]}
    }
  }

  if(zero.mu){
    mu.m <- matrix(0, model.attributes$G, model.attributes$L)
  }

  data.clust<- matrix(data.clust,nrow=model.attributes$S,byrow = F)

  cluster.hyperparms <- list(Omega.Psi=Omega.Psi,mu.m=mu.m,mu.C=mu.C,data.clust=data.clust)

  # zellner's g prior for sigma.beta
  if(is.na(sigma.beta)){

    # reformat data to long (2 dimensions) form instead of 3 dimension,i.e 200,20,5 to 1000,20
    # wide form
    R.it.matrix = c()
    for(tt in 1:model.attributes$times){
      R.it.matrix = rbind(R.it.matrix,as.matrix(R.it[,tt,]))
    }

    g = max(dim(R.it.matrix)[1], model.attributes$n.reg^2)
    sigma.beta2 = expm::sqrtm(g*solve(t(R.it.matrix)%*%R.it.matrix))
  }else{
    sigma.beta2 = diag(sigma.beta^2, dim(R.it)[3])
  }

  hyp.parm = NULL

  hyp.parm$omega.nu = model.attributes$L + 2 # With (sort of) non-informative priors, replace Psis with diag(3)
  # Note that with this choice, the expected value of Omega exists. (Psi)
  hyp.parm$omega.diag.nu <- omega.diag.nu
  hyp.parm$n.sigma <- n.sigma
  hyp.parm$n.s2.sigma <- n.s2.sigma
  hyp.parm$n.tau <- n.tau
  hyp.parm$n.s2.tau <- n.s2.tau
  hyp.parm$omega.psi = cluster.hyperparms$Omega.Psi
  hyp.parm$mu.m = cluster.hyperparms$mu.m
  hyp.parm$mu.C = cluster.hyperparms$mu.C
  hyp.parm$data.clust = cluster.hyperparms$data.clust
  # need two types of p.exponent
  # hyp.parm$Q.exponent <- Q.exponent
  hyp.parm$init.prob.exponent <- init.prob.exponent
  # add sigma lj for beta lj
  hyp.parm$sigma.beta2 <- sigma.beta2

  return(hyp.parm)
}

#' Initialize hyperparmeters for BDCFM model using fa and k-means
#'
#' @keywords internal
#' @noRd
initialize.hmmr.hyp.parm = function(data, R.it, model.attributes, n.sigma = 2.2, n.s2.sigma = 0.1, n.tau = 1, n.s2.tau = 1,omega.diag.nu = 2, init.prob.exponent, sigma.beta = NA, covariance=FALSE, diag.Psi = FALSE, vague.mu = FALSE, zero.mu = FALSE){

  threshold <- round(model.attributes$R + 0.5 - 0.5 * sqrt( 1 + 8 * model.attributes$R))
  if(model.attributes$L > threshold){
    stop(paste0(model.attributes$L, " factors are too many for ", model.attributes$R, " variables"))
  }

  # reformat data to long (2 dimensions) form instead of 3 dimension,i.e 200,20,5 to 1000,20
  # wide form
  if(is.data.frame(data)){data.matrix <- as.matrix(data)}
  else if(is.matrix(data)){data.matrix <- data
  }else{
    data.matrix = c()
    for(tt in 1:model.attributes$times){
      data.matrix = rbind(data.matrix,as.matrix(data[,,tt]))
    }
  }

  ##### --- Run Factor Analysis of data.matrix --- #####
  # maximizing the log likelihood using numerical optimization procedure from different starting values.

  if(covariance){ # covariance
    fa_result <- psych::fa(data.matrix, nfactors = model.attributes$L, fm="minres", rotate = "none", covar=TRUE)
  } else{ # correlation
    fa_result <- psych::fa(data.matrix, nfactors = model.attributes$L, fm="minres", rotate = "none", covar=FALSE)
  }
  eigstacked <- matrix(fa_result$loadings, ncol=model.attributes$L)


  # put error message for L > threshold. round down from threshold formula
  # Factor Analysis "common factors", get through covariance/correlation
  # data.PCX <- data.matrix %*% solve(eigstacked %*% t(eigstacked) + diag(apply(data.matrix, 2, var) * fa_result$uniquenesses)) %*% eigstacked

  # create trasformation matrix
  if(model.attributes$L > 1){transM <- leading.one(eigstacked)}
  if(model.attributes$L == 1){transM <- leading.one(cbind(eigstacked))}

  # apply structural constraint on the factor loading matrix from factanal
  B.transformed <- eigstacked %*% transM

  # 2 assumptions: FA: covariance matrix can bb' + psi PCA: no such assumption,  matrix of PCA factor loading is a lot noisier
  # factanal: 2 problem: 1. function was standardizing the data before analysis. each var centered at 0 and with var 1 and
  # this messes with our common factor estimate but not with factor loading matrix
  # therefore,  we took factor loading and applying our structural constraint
  # this also doesn't account for the fact that the means have been subtracted.
  # the line below: var is correct and mean is not 0. it also uses the uniqueness * var of data because the uniquenesses is for data with variance 1.
  # get "common factors" corresponding to lower trapezoid factor loadings matrix

  # Estimate common factors
  if(covariance){ # covariance
    uniqueness <- diag(stats::var(data.matrix)) - fa_result$communality
    # aux.matrix = solve(t(B.transformed) %*% diag(1/uniqueness) %*% B.transformed) %*% t(B.transformed) %*% diag(1/uniqueness)
    aux.matrix = matrix.Moore.Penrose(t(B.transformed) %*% diag(1/uniqueness) %*% B.transformed) %*% t(B.transformed) %*% diag(1/uniqueness)
    data.PCAX.transformed = data.matrix %*% t(aux.matrix)
  } else{ # correlation
    uniqueness <- 1 - fa_result$communality
    # aux.matrix = solve(t(B.transformed) %*% diag(1/uniqueness) %*% B.transformed) %*% t(B.transformed) %*% diag(1/uniqueness)
    aux.matrix = matrix.Moore.Penrose(t(B.transformed) %*% diag(1/uniqueness) %*% B.transformed) %*% t(B.transformed) %*% diag(1/uniqueness)
    data.PCAX.transformed = scale(data.matrix) %*% t(aux.matrix)
  }

  # aux.matrix = solve(t(B.transformed) %*% diag(1/fa_result$communalities) %*% B.transformed) %*% t(B.transformed) %*% diag(1/fa_result$communalities)
  # data.PCAX.transformed = data.matrix %*% t(aux.matrix)

  ##### --- Separate the common factors by assigned groups --- #####
  # kmeans clustering on the FA "common factors"

  n.iter <- 50
  kclust.assigned <- matrix(NA, nrow(data.matrix), n.iter)
  kclust.sse <- matrix(NA, nrow(data.matrix), n.iter)

  for(i in 1:n.iter){
    set.seed(round(stats::runif(1)*1000))
    # model.attributes$G: groups=4
    # centers is the number of clusters
    currentkmeans <- stats::kmeans(data.PCAX.transformed, centers = model.attributes$G)
    for(j in 1:nrow(data.matrix)){
      kclust.sse[j,i] <- sum((data.PCAX.transformed[j,] - currentkmeans$centers[currentkmeans$cluster[j],])^2)
    }
    kclust.assigned[,i] <- currentkmeans$cluster
  }
  # kclust.sse dim is 1000X50. kclust.dist is vector of length 50
  kclust.dist <- apply(kclust.sse, 2, sum)
  # which.min: Determines the location, i.e., index of the (first) minimum or maximum of a numeric (or logical) vector.
  # finds the cluster with min dist and chooses that col of cluster
  data.clust <- kclust.assigned[,which.min(kclust.dist)]
  # order the frequency of cluster:1,2,3,4 occurence is decreasing order
  data.clust.order = order(table(data.clust), decreasing=TRUE)
  data.clust.new = rep(NA,nrow(data.matrix))

  # c(1,2,3,4)[FALSE  TRUE FALSE FALSE]
  for(i in 1:nrow(data.matrix)){
    data.clust.new[i] = (1:model.attributes$G)[data.clust[i] == data.clust.order]
  }
  data.clust = data.clust.new

  # prior parameter estimates for the Inverse Wishart Distribution
  Omega.Psi <- array(NA,c(model.attributes$G,model.attributes$L,model.attributes$L))
  mu.m <- array(NA,c(model.attributes$G,model.attributes$L))
  mu.C <- array(NA,c(model.attributes$G,model.attributes$L,model.attributes$L))

  if(diag.Psi){
    # the omega_1 est.
    # A = LDL*
    Omega.Psi[1,,] <- stats::cov(data.PCAX.transformed[data.clust == 1,])
    # lower triangular matrix
    Omega.L1 <- fastmatrix::ldl(Omega.Psi[1,,])$lower
    # diagonal matrix
    Omega.d1 <- fastmatrix::ldl(Omega.Psi[1,,])$d
    Omega.Psi[1,,] <- diag(Omega.d1)
    mu.m[1,] <- solve(Omega.L1) %*% apply(data.PCAX.transformed[data.clust == 1,], 2, mean)
    mu.C[1,,] <- Omega.Psi[1,,]
    if(vague.mu){mu.C[1,,] <- mu.C[1,,] * model.attributes$S * model.attributes$times}
    for (g in 2:model.attributes$G){
      if(model.attributes$L > 1){Omega.Psi[g,,] <- diag(model.attributes$L)}
      if(model.attributes$L == 1){Omega.Psi[g,,] <- 1}
      mu.m[g,] <- apply(data.PCAX.transformed[data.clust == g,], 2, mean)
      mu.C[g,,] <- Omega.Psi[g,,]
      if(vague.mu){mu.C[g,,] <- mu.C[g,,] * model.attributes$S * model.attributes$times}
    }
  }

  if(!diag.Psi){
    for (g in 1:model.attributes$G){
      if(model.attributes$L > 1){
        if(g == 1){
          Omega.Psi[1,,] <- stats::cov(data.PCAX.transformed[data.clust == 1,])
          Omega.L1 <- fastmatrix::ldl(Omega.Psi[1,,])$lower
          Omega.d1 <- fastmatrix::ldl(Omega.Psi[1,,])$d
          Omega.Psi[1,,] <- diag(Omega.d1)
          mu.m[1,] <- solve(Omega.L1) %*% apply(data.PCAX.transformed[data.clust == 1,], 2, mean)
          mu.C[1,,] <- Omega.Psi[1,,]
          if(vague.mu){mu.C[1,,] <- mu.C[1,,] * model.attributes$S * model.attributes$times}
        }
        if(g > 1){
          Omega.Psi[g,,] <- stats::cov(data.PCAX.transformed[data.clust == g,])
          Omega.Psi[g,,] <- solve(Omega.L1) %*% Omega.Psi[g,,] %*% t(solve(Omega.L1))
          mu.m[g,] <- solve(Omega.L1) %*% apply(data.PCAX.transformed[data.clust == g,], 2, mean)
          mu.C[g,,] <- Omega.Psi[g,,]
          if(vague.mu){mu.C[g,,] <- mu.C[g,,] * model.attributes$S * model.attributes$times}
        }
      }
      if(model.attributes$L == 1){
        Omega.Psi[g,,] <- stats::var(data.PCAX.transformed[data.clust == g,])
        mu.m[g,] <- mean(data.PCAX.transformed[data.clust==g,])
        mu.C[g,,] <- Omega.Psi[g,,]
        if(vague.mu){mu.C[g,,] <- mu.C[g,,] * model.attributes$S * model.attributes$times}
      }
    }
  }

  if(model.attributes$G > 1 & model.attributes$L > 1){
    for(g in 2:model.attributes$G){
      if(!isSymmetric(Omega.Psi[g,,])){Omega.Psi[g,,][lower.tri(Omega.Psi[g,,])] = t(Omega.Psi[g,,])[lower.tri(Omega.Psi[g,,])]}
    }
  }

  if(zero.mu){
    mu.m <- matrix(0, model.attributes$G, model.attributes$L)
  }

  data.clust<- matrix(data.clust,nrow=model.attributes$S,byrow = F)

  cluster.hyperparms <- list(Omega.Psi=Omega.Psi,mu.m=mu.m,mu.C=mu.C,data.clust=data.clust)

  # zellner's g prior for sigma.beta
  if(is.na(sigma.beta)){

    # reformat data to long (2 dimensions) form instead of 3 dimension,i.e 200,20,5 to 1000,20
    # wide form
    R.it.matrix = c()
    for(tt in 1:model.attributes$times){
      R.it.matrix = rbind(R.it.matrix,as.matrix(R.it[,tt,]))
    }

    g = max(dim(R.it.matrix)[1], model.attributes$n.reg^2)
    sigma.beta2 = expm::sqrtm(g*solve(t(R.it.matrix)%*%R.it.matrix))
  }else{
    sigma.beta2 = diag(sigma.beta^2, dim(R.it)[3])
  }

  hyp.parm = NULL

  hyp.parm$omega.nu = model.attributes$L + 2 # With (sort of) non-informative priors, replace Psis with diag(3)
  # Note that with this choice, the expected value of Omega exists. (Psi)
  hyp.parm$omega.diag.nu <- omega.diag.nu
  hyp.parm$n.sigma <- n.sigma
  hyp.parm$n.s2.sigma <- n.s2.sigma
  hyp.parm$n.tau <- n.tau
  hyp.parm$n.s2.tau <- n.s2.tau
  hyp.parm$omega.psi = cluster.hyperparms$Omega.Psi
  hyp.parm$mu.m = cluster.hyperparms$mu.m
  hyp.parm$mu.C = cluster.hyperparms$mu.C
  hyp.parm$data.clust = cluster.hyperparms$data.clust
  # need two types of p.exponent
  # hyp.parm$Q.exponent <- Q.exponent
  hyp.parm$init.prob.exponent <- init.prob.exponent
  # add sigma lj for beta lj
  hyp.parm$sigma.beta <- sigma.beta
  hyp.parm$sigma.beta2 <- sigma.beta2

  return(hyp.parm)
}


#' Initialize parameters to run BDCFM using MH method
#'
#' @keywords internal
#' @noRd
initialize.hmm.gibbs.bdcfm.MH <- function(R.it, model.attributes, hyp.parm, intercept=T, beta.comb){

  if(intercept){
    n.reg <- model.attributes$n.reg + 1
  }else{
    n.reg <- model.attributes$n.reg
  }

  # if(class(R.it.temp)[1] == "data.frame"){R.it.temp <- as.matrix(R.it.temp)}
  # if(class(R.it.temp)[1] == "matrix"){
  #   if((n.reg) > dim(R.it.temp)[2]){
  #     stop("number of regressors chosen is larger than available in dataset")
  #   }
  #   R.it <- array(0, dim = c(model.attributes$S, model.attributes$times, dim(R.it.temp)[2]))
  #   for(tt in 1:model.attributes$times){
  #     R.it[,tt,] <- matrix(as.vector(t(R.it.temp[(model.attributes$S*(tt-1)+1):(model.attributes$S*tt),])),
  #                          nrow=model.attributes$S, byrow=TRUE)
  #   }
  # }else{
  #   if((n.reg) > dim(R.it.temp)[3]){
  #     stop("number of regressors chosen is larger than available in dataset")
  #   }
  #   R.it <- R.it.temp
  # }
  #
  # R.it <- array(R.it[,,1:(n.reg)],dim = c(model.attributes$S, model.attributes$times, (n.reg)))

  # init parm with X and B matrix of 0s.
  parm <- NULL

  parm$X <- array(0,c(model.attributes$S,model.attributes$L,model.attributes$times))
  parm$B<-matrix(0,model.attributes$R,model.attributes$L)

  # init Q matrix of 0s.
  parm$Q<-array(0,dim=c(model.attributes$S,model.attributes$times,model.attributes$G,model.attributes$G))

  # assign values to factor loading matrix.
  for(i in 1:model.attributes$L){
    parm$B[i,i] <-1
    parm$B[(i+1):model.attributes$R,i] <- stats::rnorm(model.attributes$R - i,mean = 0,sd = .1)
  }

  parm$Z <- hyp.parm$data.clust

  parm$beta.lj <- array(NA, dim = c(model.attributes$G,(model.attributes$G-1),(n.reg)))

  ##########################################################################################################
  beta.lj <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  for(l in 1:model.attributes$G){
    for(j in 1:(model.attributes$G-1)){
      # beta.lj[l,j,] <- stats::rnorm((n.reg), 0, 1.5)
      beta.lj[l,j,] <- rep(0, n.reg)
    }
  }
  # beta.lj <- beta.comb

  fullconditional.betalj <- function(beta.vec, param, R.it, parm, hyp.parm, model.attributes){

    #assign l value
    l <- param

    # reconstruct beta.lj
    beta <- matrix(beta.vec, nrow=(model.attributes$G-1))

    R.sum <- matrix(0, nrow = (model.attributes$G-1), ncol = ncol(beta))
    for(j in 1:(model.attributes$G-1)){
      for(tt in 2:model.attributes$times){
        index.list <- which((parm$Z[,tt-1]==l)&(parm$Z[,tt]==j))
        if(length(index.list) != 0){
          if(ncol(beta) == 1 & length(index.list) > 1){
            R.sum[j,] <- R.sum[j,] + sum(R.it[index.list,tt,])
          }else if(length(index.list) == 1){
            R.sum[j,] <- R.sum[j,] + (R.it[index.list,tt,])
          }else{
            R.sum[j,] <- R.sum[j,] + colSums(R.it[index.list,tt,])
          }
        }
      }
    }
    log.num <- sum(beta*R.sum)
    log.denom <- 0
    for(tt in 2:model.attributes$times){
      index.list <- which(parm$Z[,tt-1]==l)
      if(length(index.list) != 0){
        aux <- exp(R.it[,tt,]%*%t(beta))
        if(model.attributes$G == 2 & length(index.list) > 1){
          log.denom <- log.denom + sum(log(1 + (aux[index.list, ])))
        }else if(length(index.list) == 1){
          log.denom <- log.denom + sum(log(1 + sum(aux[index.list, ])))
        }else{
          log.denom <- log.denom + sum(log(1 + rowSums(aux[index.list, ])))
        }
      }
    }
    # log.num - log.denom + sum(stats::dnorm(beta, mean=0, sd=hyp.parm$sigma.beta, log=T))
    # for zellner's g prior
    log.num - log.denom + sum(mvtnorm::dmvnorm(beta, rep(0,ncol(beta)), hyp.parm$sigma.beta2, log=T))
  }

  beta.curr <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  beta.prop <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  beta.curr <- beta.lj

  p <- (model.attributes$G-1) * (n.reg)

  for(l in 1:model.attributes$G){
    beta.vec <- as.vector(beta.curr[l,,])
    beta.grad <- gradient(beta.vec, l, R.it, model.attributes, parm, hyp.parm)
    beta.hessian <- hessian.beta(beta.vec, l, R.it, model.attributes, parm, hyp.parm)
    # u.chol <- matrix.sqrt(-beta.hessian) #chol(-beta.hessian)
    Z <- stats::rnorm(p, 0, 1)
    u.chol.inv <- matrix.MP.sqrt(-beta.hessian)
    cov.curr.sqrt <- (2.4/sqrt(p)) * u.chol.inv
    mean.curr <- beta.vec
    prop.unstruc <- mean.curr + cov.curr.sqrt %*% Z
    beta.prop[l,,] <- matrix(prop.unstruc, nrow = (model.attributes$G-1))
    # cat("current beta.vec = ",beta.vec,"\n")
    # cat("mean.curr = ",mean.curr,"\n")
    # cat("proposed beta.vec =",prop.unstruc,"\n")
    # cat("beta.grad current =",beta.grad,"\n")

    # mean vector and covariance matrix of the reverse step
    beta.vec <- as.vector(beta.prop[l,,])
    beta.grad <- gradient(beta.vec, l, R.it, model.attributes, parm, hyp.parm)
    beta.hessian <- hessian.beta(beta.vec, l, R.it, model.attributes, parm, hyp.parm)
    u.chol.inv <- matrix.MP.sqrt(-beta.hessian)
    cov.prop.sqrt <- (2.4/sqrt(p)) * u.chol.inv
    mean.prop <- beta.vec
    # cat("mean.prop = ",mean.prop,"\n")
    # cat("beta.grad proposed =",beta.grad,"\n")

    # compute using the fc distribution for both instead.
    log.a <- fullconditional.betalj(as.vector(beta.prop[l,,]),l, R.it, parm, hyp.parm, model.attributes)-
      fullconditional.betalj(as.vector(beta.curr[l,,]),l, R.it, parm, hyp.parm, model.attributes)
    # cat("fullconditional current: ",fullconditional.betalj(as.vector(beta.curr[l,,]),l, R.it, parm, hyp.parm, model.attributes),"\n")
    # cat("fullconditional proposed: ",fullconditional.betalj(as.vector(beta.prop[l,,]),l, R.it, parm, hyp.parm, model.attributes),"\n")
    log.a <- log.a + mvtnorm::dmvnorm(as.vector(beta.curr[l,,]), mean.prop,
                                      cov.prop.sqrt %*% t(cov.prop.sqrt), log = T)
    log.a <- log.a - mvtnorm::dmvnorm(as.vector(beta.prop[l,,]), mean.curr,
                                      cov.curr.sqrt %*% t(cov.curr.sqrt), log = T)


    if(log.a > log(stats::runif(1))){
      parm$beta.lj[l,,] <- beta.prop[l,,]
    }else{
      parm$beta.lj[l,,] <- beta.curr[l,,]
    }
  }

  # put Q together using Rit and beta
  aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
  # for(i in 1:model.attributes$S){
  for(tt in 1:model.attributes$times){
    for(l in 1:model.attributes$G){
      aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
      parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
    }
  }

  # mu.m and omega.psi from initialize.cluster.hyperparms
  parm$mu <- hyp.parm$mu.m
  parm$omega <- hyp.parm$omega.psi # empirical Bayes procedure
  # ?why do this? first diag takes the diagonal values and second diag makes a diagonal matrix again?
  # done in case the parm omega is not a diagonal matrix?
  if(model.attributes$L > 1){
    parm$omega[1,,] <- diag(diag(parm$omega[1,,]))
  }


  probs.aux<-table(hyp.parm$data.clust)
  # putting the largest cluster as the 1st cluster and set prior so it favors that.
  if (model.attributes$G > 1)
  {
    parm$init.prob <- probs.aux/sum(probs.aux)
  }else{parm$init.prob <- c(1)}

  # replicate 1s the no. of covariates times ?can this init val be anything other than 1?
  parm$sigma2 <- rep(1,model.attributes$R)
  # replicate 1s the no. of factors times
  parm$tau2 <- rep(1, model.attributes$L)

  return(parm)
}

#' Initialize parameters to run BDCFM using optim method
#'
#' @keywords internal
#' @noRd
initialize.hmm.gibbs.bdcfm.optim <- function(R.it, model.attributes, hyp.parm, intercept=T){

  if(intercept){
    n.reg <- model.attributes$n.reg + 1
  }else{
    n.reg <- model.attributes$n.reg
  }

  # if(class(R.it.temp)[1] == "data.frame"){R.it.temp <- as.matrix(R.it.temp)}
  # if(class(R.it.temp)[1] == "matrix"){
  #
  #   if((n.reg) > dim(R.it.temp)[2]){
  #     stop("number of regressors chosen is larger than available in dataset")
  #   }
  #
  #   R.it <- array(0, dim = c(model.attributes$S, model.attributes$times, dim(R.it.temp)[2]))
  #
  #   for(tt in 1:model.attributes$times){
  #     R.it[,tt,] <- matrix(as.vector(t(R.it.temp[(model.attributes$S*(tt-1)+1):(model.attributes$S*tt),])),
  #                          nrow=model.attributes$S, byrow=TRUE)
  #   }
  # }else{
  #   if((n.reg) > dim(R.it.temp)[3]){
  #     stop("number of regressors chosen is larger than available in dataset")
  #   }
  #
  #   R.it <- R.it.temp
  # }
  #
  # R.it <- array(R.it[,,1:(n.reg)],dim = c(model.attributes$S, model.attributes$times, (n.reg)))

  # init parm with X and B matrix of 0s.
  parm <- NULL

  parm$X <- array(0,c(model.attributes$S,model.attributes$L,model.attributes$times))
  parm$B<-matrix(0,model.attributes$R,model.attributes$L)

  # init Q matrix of 0s.
  parm$Q<-array(0,dim=c(model.attributes$S,model.attributes$times,model.attributes$G,model.attributes$G))

  # assign values to factor loading matrix.
  for(i in 1:model.attributes$L){
    parm$B[i,i] <-1
    parm$B[(i+1):model.attributes$R,i] <- stats::rnorm(model.attributes$R - i,mean = 0,sd = .1)
  }

  parm$Z <- hyp.parm$data.clust

  parm$beta.lj <- array(NA, dim = c(model.attributes$G,(model.attributes$G-1),(n.reg)))

  ##########################################################################################################
  beta.lj <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  for(l in 1:model.attributes$G){
    for(j in 1:(model.attributes$G-1)){
      beta.lj[l,j,] <- stats::rnorm((n.reg), 0, 1.5)
    }
  }


  fullconditional.betalj <- function(beta.vec, param){

    #assign l value
    l <- param

    # reconstruct beta.lj
    beta <- matrix(beta.vec, nrow=(model.attributes$G-1))

    R.sum <- matrix(0, nrow = (model.attributes$G-1), ncol = ncol(beta))
    for(j in 1:(model.attributes$G-1)){
      for(tt in 2:model.attributes$times){
        index.list <- which((parm$Z[,tt-1]==l)&(parm$Z[,tt]==j))
        if(length(index.list) != 0){
          if(ncol(beta) == 1 & length(index.list) > 1){
            R.sum[j,] <- R.sum[j,] + sum(R.it[index.list,tt,])
          }else if(length(index.list) == 1){
            R.sum[j,] <- R.sum[j,] + (R.it[index.list,tt,])
          }else{
            R.sum[j,] <- R.sum[j,] + colSums(R.it[index.list,tt,])
          }
        }
      }
    }
    log.num <- sum(beta*R.sum)
    log.denom <- 0
    for(tt in 2:model.attributes$times){
      index.list <- which(parm$Z[,tt-1]==l)
      if(length(index.list) != 0){
        if(model.attributes$G == 2 & length(index.list) > 1){
          log.denom <- log.denom + sum(log(1 + (exp(R.it[index.list,tt,]%*%t(beta)))))
        }else if(length(index.list) == 1){
          log.denom <- log.denom + sum(log(1 + sum(exp(R.it[index.list,tt,]%*%t(beta)))))
        }else{
          log.denom <- log.denom + sum(log(1 + rowSums(exp(R.it[index.list,tt,]%*%t(beta)))))
        }
      }
    }
    # log.num - log.denom + sum(stats::dnorm(beta, mean=0, sd=hyp.parm$sigma.beta, log=T))
    # for zellner's g prior
    log.num - log.denom + sum(mvtnorm::dmvnorm(beta, rep(0,ncol(beta)), hyp.parm$sigma.beta2, log=T))
  }


  beta.curr <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  beta.prop <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  beta.curr <- beta.lj

  for(l in 1:model.attributes$G){
    beta.vec <- as.vector(beta.curr[l,,])
    if(length(beta.vec) == 1){
      phi <- stats::optim(par = beta.vec,
                          fn = fullconditional.betalj,
                          param = l,
                          method = "Brent",
                          lower = beta.vec - 20,
                          upper = beta.vec + 20,
                          control = list(fnscale = -1),#, maxit = 10000
                          hessian = TRUE)
    }else{
      # cat("fullconditional.betalj(beta.vec, l)=",fullconditional.betalj(beta.vec, l),"\n")
      # cat("fullconditional.betalj(beta.vec-20, l)=",fullconditional.betalj(beta.vec-20, l),"\n")
      # cat("fullconditional.betalj(beta.vec+20, l)=",fullconditional.betalj(beta.vec+20, l),"\n")
      phi<-stats::optim(par=beta.vec, fn=fullconditional.betalj,
                        param=l,
                        method = "L-BFGS-B",
                        lower = beta.vec - 20,
                        upper = beta.vec + 20,
                        control=list("fnscale"=-1), hessian=TRUE)#
    }
    if(phi$convergence==1){
      cat("convergence 1 for l :", l,"\n")
    }
    beta.prop[l,,] <- matrix(mvtnorm::rmvnorm(1, phi$par, -2.5*solve(phi$hessian))
                             ,nrow=(model.attributes$G-1))

    # compute using the fc distribution for both instead.
    log.a <- fullconditional.betalj(as.vector(beta.prop[l,,]),l)-fullconditional.betalj(as.vector(beta.curr[l,,]),l)
    log.a <- log.a + mvtnorm::dmvnorm(as.vector(beta.curr[l,,]), phi$par,
                                      -2.5*solve(phi$hessian), log = T)
    - mvtnorm::dmvnorm(as.vector(beta.prop[l,,]), phi$par, -2.5*solve(phi$hessian), log = T)
    if(log.a > log(stats::runif(1))){
      parm$beta.lj[l,,] <- beta.prop[l,,]
    }else{
      parm$beta.lj[l,,] <- beta.curr[l,,]
    }
  }

  # aux<-rep(NA, (model.attributes$G-1))
  # for(i in 1:model.attributes$S){
  #   for(tt in 1:model.attributes$times){
  #     for(l in 1:model.attributes$G){
  #       for(j in 1:(model.attributes$G-1)){
  #         aux[j] <- exp(t(parm$beta.lj[l,j,])%*%R.it[i,tt,])
  #       }
  #       parm$Q[i,tt,l,] <- c(aux/(1+sum(aux)),1/(1+sum(aux)))
  #     }
  #   }
  # }
  aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
  # for(i in 1:model.attributes$S){
  for(tt in 1:model.attributes$times){
    for(l in 1:model.attributes$G){
      aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
      parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
    }
  }
  # }

  # # assign values to Q: transition matrix
  # # prob.aux11 <- stats::runif(1, 0.7, 0.8)
  # for(g in 1:model.attributes$G){
  #   alpha <- rep(1,model.attributes$G)
  #   # if(g != 1){
  #   #   prob.aux <- stats::runif(1, 0.4, 0.6);
  #   #   alpha.aux <- prob.aux*sum(alpha[-1])/(1 - prob.aux)
  #   # }else{
  #   #   alpha.aux11 <- prob.aux11*sum(alpha[-1])/(1 - prob.aux11)
  #   # }
  #   # ifelse(g == 1, alpha[g] <- alpha.aux11 ,alpha[g] <- alpha.aux)
  #   ifelse(g == 1, alpha[g] <- 10,alpha[g] <- 5)
  #   parm$Q[g,] <- rdirichlet(1,alpha)
  # }

  # mu.m and omega.psi from initialize.cluster.hyperparms
  parm$mu <- hyp.parm$mu.m
  parm$omega <- hyp.parm$omega.psi # empirical Bayes procedure
  # ?why do this? first diag takes the diagonal values and second diag makes a diagonal matrix again?
  # done in case the parm omega is not a diagonal matrix?
  if(model.attributes$L > 1){
    parm$omega[1,,] <- diag(diag(parm$omega[1,,]))
  }
  # old code:
  # rep(1/4, 4)
  # parm$init.prob <- rep(1/model.attributes$G, model.attributes$G)
  probs.aux<-table(hyp.parm$data.clust)
  # putting the largest cluster as the 1st cluster and set prior so it favors that.
  if (model.attributes$G > 1)
  {
    # aux.condition <- TRUE
    # while (aux.condition)
    # {
    # parm$init.prob <- rdirichlet(1,probs.aux + hyp.parm$init.prob.exponent)
    parm$init.prob <- probs.aux/sum(probs.aux)
    # aux <- TRUE
    # for (i in 2:length(parm$init.prob)) aux <- aux & (parm$init.prob[i-1] > parm$init.prob[i])
    # aux.condition <- !aux
    # }
  }else{parm$init.prob <- c(1)}



  # old code:
  # sample from 1:4 groups with given size and prob: parm probs(a vector of prob weights for obtaining the elements of the vector being sampled)
  # parm$Z <- matrix(sample(1:model.attributes$G,model.attributes$S*model.attributes$times,
  #                         prob=parm$probs,replace=TRUE),nrow=model.attributes$S,
  #                  ncol=model.attributes$times)

  # replicate 1s the no. of covariates times ?can this init val be anything other than 1?
  parm$sigma2 <- rep(1,model.attributes$R)
  # replicate 1s the no. of factors times
  parm$tau2 <- rep(1, model.attributes$L)

  return(parm)

}

#' Save the current Gibbs sample to the list
#'
#' @keywords internal
#' @noRd
initialize.hmmr.gibbs.results <- function(model.attributes, parm, n.iter, intercept=T){

  if(intercept){
    n.reg <- model.attributes$n.reg + 1
  }else{
    n.reg <- model.attributes$n.reg
  }
  # init empty gibbs.results
  gibbs.results = NULL
  gibbs.results$B <-array(NA,c(n.iter,model.attributes$R,model.attributes$L))

  # new Q
  # gibbs.results$Q <-array(NA,c(n.iter,model.attributes$G,model.attributes$G))
  gibbs.results$beta.lj <- array(NA,c(n.iter,model.attributes$G,(model.attributes$G-1),(n.reg)))

  gibbs.results$X <-array(NA,c(n.iter,model.attributes$S,model.attributes$L,model.attributes$times))
  gibbs.results$mu <-array(NA,c(n.iter,model.attributes$G,model.attributes$L))
  gibbs.results$Omega <- array(NA,c(n.iter,model.attributes$G,model.attributes$L,model.attributes$L))
  gibbs.results$init.prob <-matrix(NA,n.iter,model.attributes$G)
  gibbs.results$Zit <- array(NA, c(n.iter, model.attributes$S, model.attributes$times))
  gibbs.results$sigma2 <- matrix(NA, n.iter, model.attributes$R)
  gibbs.results$tau2 <- matrix(NA, n.iter, model.attributes$L)


  gibbs.results$B[1,,]<-parm$B

  # new change
  # gibbs.results$Q[1,,]<-parm$Q
  gibbs.results$beta.lj[1,,,]<-parm$beta.lj

  gibbs.results$X[1,,,]<-parm$X
  gibbs.results$mu[1,,]<-parm$mu
  gibbs.results$Omega[1,,,] <- parm$omega

  # new change
  gibbs.results$init.prob[1,]<- parm$init.prob
  # if times=1, parm Z is 1 col.

  if(model.attributes$times > 1){gibbs.results$Zit[1,,]<- parm$Z}else{
    gibbs.results$Zit[1,,1] <- as.numeric(parm$Z)
  }
  gibbs.results$sigma2[1,] <- parm$sigma2
  gibbs.results$tau2[1,] <- parm$tau2

  return(gibbs.results)

}


#' Update the current Gibbs sample to the list
#'
#' @keywords internal
#' @noRd
updated.hmm.gibbs.iteration <- function(gibbs.results, parm,g, withX=F){
  # save current values
  if(withX){
    gibbs.results$X[g,,,]<-parm$X
  }
  gibbs.results$mu[g,,]<-parm$mu
  gibbs.results$Omega[g,,,]<-parm$omega
  gibbs.results$B[g,,]<-parm$B
  # new
  gibbs.results$beta.lj[g,,,] <- parm$beta.lj

  gibbs.results$Zit[g,,]<-parm$Z

  # new
  gibbs.results$init.prob[g,]<-parm$init.prob

  gibbs.results$sigma2[g,] <- parm$sigma2
  gibbs.results$tau2[g,] <- parm$tau2

  return(gibbs.results)

}

#' Simulate a sample of initial probabilities parameter
#'
#' @keywords internal
#' @noRd
simulate.hmm.init.prob = function(model.attributes, parm, hyp.parm){
  # probs.aux<-as.numeric(table(factor(parm$Z,levels=1:model.attributes$G)))

  probs.aux<-as.numeric(table(factor(parm$Z[,1],levels=1:model.attributes$G)))

  if (model.attributes$G>1)
  {
    aux.condition <- TRUE
    while (aux.condition)
    {
      parm$init.prob <- LaplacesDemon::rdirichlet(1,probs.aux + hyp.parm$init.prob.exponent)
      aux <- TRUE
      for (i in 2:length(parm$init.prob)) aux <- aux & (parm$init.prob[i-1] > parm$init.prob[i])
      aux.condition <- !aux
    }
  } else {parm$init.prob <- c(1)}

  # parm$init.prob<-LaplacesDemon::rdirichlet(1,probs.aux + rep(hyp.parm$init.prob.exponent, model.attributes$G))
  return(parm)
}


#' Simulate sample of factor loadings, B
#'
#' @keywords internal
#' @noRd
simulate.B = function(model.attributes, parm, data){
  # Simulate b_j, j = k+1, ..., r
  XtX = matrix(0,model.attributes$L,model.attributes$L)
  XtY = matrix(0,model.attributes$L,model.attributes$R)
  for(tt in 1:model.attributes$times){
    XtX = XtX + t(parm$X[,,tt]) %*% parm$X[,,tt]
    XtY = XtY + t(parm$X[,,tt]) %*% data[,,tt]
  }

  identity.k = diag(model.attributes$L)
  # Simulate values from k + 1th row
  for(j in (model.attributes$L+1):model.attributes$R)
  {
    var.aux = solve( XtX / parm$sigma2[j] + identity.k*(1/parm$tau2))
    mean.aux = var.aux %*% XtY[,j] / parm$sigma2[j]
    chol.var.aux = chol(var.aux)
    parm$B[j,] = mean.aux + t(chol.var.aux) %*% stats::rnorm(model.attributes$L)
  }

  # Simulate values from 2nd to kth rows
  if(model.attributes$L > 1){
    for(j in 2:model.attributes$L)
    {
      XtX = matrix(0,j-1,j-1)
      XtY = matrix(0,j-1,1)
      for(tt in 1:model.attributes$times){
        XtX = XtX + t(parm$X[,1:(j-1),tt]) %*% parm$X[,1:(j-1),tt]
        XtY = XtY + t(parm$X[,1:(j-1),tt]) %*% (data[,j,tt] - parm$X[,j,tt])
      }
      var.aux = solve( XtX / parm$sigma2[j] + diag(j-1)*(1/parm$tau2[1:(j-1)]))
      mean.aux = var.aux %*% XtY / parm$sigma2[j]
      chol.var.aux = chol(var.aux)
      parm$B[j,1:(j-1)] = mean.aux + t(chol.var.aux) %*% stats::rnorm(j-1)
    }
  }


  return(parm)
}

#' Simulate sample of coefficient for transition probability, beta using MH method
#'
#' @keywords internal
#' @noRd
simulate.hmm.beta.MH <- function(model.attributes, parm, hyp.parm, R.it, intercept=T){

  S <- model.attributes$S
  times <- model.attributes$times
  G <- model.attributes$G

  if(intercept){
    n.reg <- model.attributes$n.reg + 1
  }else{
    n.reg <- model.attributes$n.reg
  }

  # if(class(R.it.temp)[1] == "data.frame"){R.it.temp <- as.matrix(R.it.temp)}
  # if(class(R.it.temp)[1] == "matrix"){
  #   if((n.reg) > dim(R.it.temp)[2]){
  #     stop("number of regressors chosen is larger than available in dataset")
  #   }
  #   R.it <- array(0, dim = c(model.attributes$S, model.attributes$times, dim(R.it.temp)[2]))
  #   for(tt in 1:model.attributes$times){
  #     R.it[,tt,] <- matrix(as.vector(t(R.it.temp[(model.attributes$S*(tt-1)+1):(model.attributes$S*tt),])),
  #                          nrow=model.attributes$S, byrow=TRUE)
  #   }
  # }else{
  #   if((n.reg) > dim(R.it.temp)[3]){
  #     stop("number of regressors chosen is larger than available in dataset")
  #   }
  #   R.it <- R.it.temp
  # }
  #
  # R.it <- array(R.it[,,1:(n.reg)],dim = c(model.attributes$S, model.attributes$times, (n.reg)))

  fullconditional.betalj <- function(beta.vec, param, R.it, parm, hyp.parm, model.attributes){

    #assign l value
    l <- param

    # reconstruct beta.lj
    beta <- matrix(beta.vec, nrow=(model.attributes$G-1))

    R.sum <- matrix(0, nrow = (model.attributes$G-1), ncol = ncol(beta))
    for(j in 1:(model.attributes$G-1)){
      for(tt in 2:model.attributes$times){
        index.list <- which((parm$Z[,tt-1]==l)&(parm$Z[,tt]==j))
        if(length(index.list) != 0){
          if(ncol(beta) == 1 & length(index.list) > 1){
            R.sum[j,] <- R.sum[j,] + sum(R.it[index.list,tt,])
          }else if(length(index.list) == 1){
            R.sum[j,] <- R.sum[j,] + (R.it[index.list,tt,])
          }else{
            R.sum[j,] <- R.sum[j,] + colSums(R.it[index.list,tt,])
          }
        }
      }
    }
    log.num <- sum(beta*R.sum)
    log.denom <- 0
    for(tt in 2:model.attributes$times){
      index.list <- which(parm$Z[,tt-1]==l)
      if(length(index.list) != 0){
        aux <- exp(R.it[,tt,]%*%t(beta))
        if(model.attributes$G == 2 & length(index.list) > 1){
          log.denom <- log.denom + sum(log(1 + (aux[index.list, ])))
        }else if(length(index.list) == 1){
          log.denom <- log.denom + sum(log(1 + sum(aux[index.list, ])))
        }else{
          log.denom <- log.denom + sum(log(1 + rowSums(aux[index.list, ])))
        }
      }
    }
    # log.num - log.denom + sum(stats::dnorm(beta, mean=0, sd=hyp.parm$sigma.beta, log=T))
    # for zellner's g prior
    log.num - log.denom + sum(mvtnorm::dmvnorm(beta, rep(0,ncol(beta)), hyp.parm$sigma.beta2, log=T))
  }

  beta.curr <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  beta.prop <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  beta.curr <- parm$beta.lj

  p <- (model.attributes$G-1) * (n.reg)

  for(l in 1:model.attributes$G){
    beta.vec <- as.vector(beta.curr[l,,])
    beta.grad <- gradient(beta.vec, l, R.it, model.attributes, parm, hyp.parm)
    beta.hessian <- hessian.beta(beta.vec, l, R.it, model.attributes, parm, hyp.parm)
    Z <- stats::rnorm(p, 0, 1)
    u.chol.inv <- matrix.MP.sqrt(-beta.hessian)
    cov.curr.sqrt <- (2.4/sqrt(p)) * u.chol.inv
    mean.curr <- beta.vec
    prop.unstruc <- mean.curr + cov.curr.sqrt %*% Z
    beta.prop[l,,] <- matrix(prop.unstruc, nrow = (model.attributes$G-1))

    beta.vec <- as.vector(beta.prop[l,,])
    beta.grad <- gradient(beta.vec, l, R.it, model.attributes, parm, hyp.parm)
    beta.hessian <- hessian.beta(beta.vec, l, R.it, model.attributes, parm, hyp.parm)
    u.chol.inv <- matrix.MP.sqrt(-beta.hessian)
    cov.prop.sqrt <- (2.4/sqrt(p)) * u.chol.inv
    mean.prop <- beta.vec

    # compute using the fc distribution for both instead.
    log.a <- fullconditional.betalj(as.vector(beta.prop[l,,]),l, R.it, parm, hyp.parm, model.attributes)-
      fullconditional.betalj(as.vector(beta.curr[l,,]),l, R.it, parm, hyp.parm, model.attributes)
    log.a <- log.a + mvtnorm::dmvnorm(as.vector(beta.curr[l,,]), mean.prop,
                                      cov.prop.sqrt %*% t(cov.prop.sqrt), log = T)
    log.a <- log.a - mvtnorm::dmvnorm(as.vector(beta.prop[l,,]), mean.curr,
                                      cov.curr.sqrt %*% t(cov.curr.sqrt), log = T)

    if(log.a > log(stats::runif(1))){
      parm$beta.lj[l,,] <- beta.prop[l,,]
    }else{
      parm$beta.lj[l,,] <- beta.curr[l,,]
    }
  }
  return(parm)
}

#' Simulate sample of coefficient for transition probability, beta using optim method
#'
#' @keywords internal
#' @noRd
simulate.hmm.beta.optim <- function(model.attributes, parm, hyp.parm, R.it, intercept=T){

  S <- model.attributes$S
  times <- model.attributes$times
  G <- model.attributes$G

  if(intercept){
    n.reg <- model.attributes$n.reg + 1
  }else{
    n.reg <- model.attributes$n.reg
  }

  # if(length(dim(R.it.temp)) < 3){
  #   if((n.reg) > dim(R.it.temp)[2]){
  #     stop("number of regressors chosen is larger than available in dataset")
  #   }
  #   R.it <- array(0, dim = c(model.attributes$S, model.attributes$times, dim(R.it.temp)[2]))
  #   for(tt in 1:model.attributes$times){
  #     R.it[,tt,] <- matrix(as.vector(t(R.it.temp[(model.attributes$S*(tt-1)+1):(model.attributes$S*tt),])),
  #                          nrow=model.attributes$S, byrow=TRUE)
  #   }
  # }else{
  #   if((n.reg) > dim(R.it.temp)[3]){
  #     stop("number of regressors chosen is larger than available in dataset")
  #   }
  #   R.it <- R.it.temp
  # }
  #
  # R.it <- array(R.it[,,1:(n.reg)],dim = c(model.attributes$S, model.attributes$times, (n.reg)))

  fullconditional.betalj <- function(beta.vec, param){

    #assign l value
    l <- param

    # reconstruct beta.lj
    beta <- matrix(beta.vec, nrow=(model.attributes$G-1))

    R.sum <- matrix(0, nrow = (model.attributes$G-1), ncol = ncol(beta))
    for(j in 1:(model.attributes$G-1)){
      for(tt in 2:model.attributes$times){
        index.list <- which((parm$Z[,tt-1]==l)&(parm$Z[,tt]==j))
        if(length(index.list) != 0){
          if(ncol(beta) == 1 & length(index.list) > 1){
            R.sum[j,] <- R.sum[j,] + sum(R.it[index.list,tt,])
          }else if(length(index.list) == 1){
            R.sum[j,] <- R.sum[j,] + (R.it[index.list,tt,])
          }else{
            R.sum[j,] <- R.sum[j,] + colSums(R.it[index.list,tt,])
          }
        }
      }
    }
    log.num <- sum(beta*R.sum)
    log.denom <- 0
    for(tt in 2:model.attributes$times){
      index.list <- which(parm$Z[,tt-1]==l)
      if(length(index.list) != 0){
        if(model.attributes$G == 2 & length(index.list) > 1){
          log.denom <- log.denom + sum(log(1 + (exp(R.it[index.list,tt,]%*%t(beta)))))
        }else if(length(index.list) == 1){
          log.denom <- log.denom + sum(log(1 + sum(exp(R.it[index.list,tt,]%*%t(beta)))))
        }else{
          log.denom <- log.denom + sum(log(1 + rowSums(exp(R.it[index.list,tt,]%*%t(beta)))))
        }
      }
    }
    # log.num - log.denom + sum(stats::norm(beta, mean=0, sd=hyp.parm$sigma.beta, log=T))
    # for zellner's g prior
    log.num - log.denom + sum(mvtnorm::dmvnorm(beta, rep(0,ncol(beta)), hyp.parm$sigma.beta2, log=T))
  }


  beta.curr <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  beta.prop <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  beta.curr <- parm$beta.lj

  for(l in 1:model.attributes$G){
    beta.vec <- as.vector(beta.curr[l,,])
    if(length(beta.vec) == 1){
      phi <- stats::optim(par = beta.vec,
                          fn = fullconditional.betalj,
                          param = l,
                          method = "Brent",
                          lower = beta.vec - 20,#1e-5
                          upper = beta.vec + 20,
                          control = list(fnscale = -1),#, maxit = 10000
                          hessian = TRUE)
    }else{
      # cat("fullconditional.betalj(beta.vec, l)=",fullconditional.betalj(beta.vec, l),"\n")
      # cat("fullconditional.betalj(beta.vec-20, l)=",fullconditional.betalj(beta.vec-20, l),"\n")
      phi<-stats::optim(par=beta.vec, fn=fullconditional.betalj,
                        param=l,
                        method = "L-BFGS-B",
                        lower = beta.vec - 20,
                        upper = beta.vec + 20,
                        control=list("fnscale"=-1), hessian=TRUE)#, maxit = 10000
    }
    if(phi$convergence==1){
      cat("convergence 1 for l :", l,"\n")
    }
    beta.prop[l,,] <- matrix(mvtnorm::rmvnorm(1, phi$par, -2.5*solve(phi$hessian))
                             ,nrow=(model.attributes$G-1))

    # compute using the fc distribution for both instead.
    log.a <- fullconditional.betalj(as.vector(beta.prop[l,,]),l)-fullconditional.betalj(as.vector(beta.curr[l,,]),l)
    log.a <- log.a + mvtnorm::dmvnorm(as.vector(beta.curr[l,,]), phi$par, -2.5*solve(phi$hessian), log = T)
    - mvtnorm::dmvnorm(as.vector(beta.prop[l,,]), phi$par, -2.5*solve(phi$hessian), log = T)
    if(log.a > log(stats::runif(1))){
      parm$beta.lj[l,,] <- beta.prop[l,,]
    }else{
      parm$beta.lj[l,,] <- beta.curr[l,,]
    }
  }

  return(parm)
}


#' Simulate sample of transition matrix, Q
#'
#' @keywords internal
#' @noRd
simulate.hmmr.Q = function(model.attributes, parm, data.rit, intercept){

  if(intercept){
    n.reg <- model.attributes$n.reg + 1
  }else{
    n.reg <- model.attributes$n.reg
  }

  aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
  # for(i in 1:model.attributes$S){
  for(tt in 1:model.attributes$times){
    for(l in 1:model.attributes$G){
      aux <- exp(data.rit[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
      parm$Q[,tt,l,] <- c(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
    }
  }
  return(parm)
}

#' Simulate a sample of group assignments, Z
#'
#' @keywords internal
#' @noRd
simulate.hmmr.Z = function(model.attributes, parm){

  logdx <- rep(NA, model.attributes$G)
  # simulate Zit at time t=1;
  tt=1
  for(i in 1:model.attributes$S){
    # Assign group based on the density
    for(l in 1:model.attributes$G){
      if(model.attributes$L > 1){logdx[l] <- mvtnorm::dmvnorm(t(parm$X[i,,tt]),parm$mu[l,],parm$omega[l,,], log = T)}else{
        logdx[l] <- stats::dnorm(parm$X[i,,tt],parm$mu[l,],sqrt(parm$omega[l,,]), log = T)}
    }
    logZit.aux <- logdx + log(parm$init.prob) + log(parm$Q[i,tt,,parm$Z[i,tt+1]])
    maxlogZit.aux <- max(logZit.aux)
    Zit.aux <- exp(logZit.aux-maxlogZit.aux)
    Zit.aux <- Zit.aux/sum(Zit.aux, na.rm = T)
    parm$Z[i,tt] <- sample(x=seq(1,model.attributes$G),size=1,prob=Zit.aux)
  }
  for(tt in 2:(model.attributes$times-1)){
    for(i in 1:model.attributes$S){
      # Assign group based on the density
      for(l in 1:model.attributes$G){
        if(model.attributes$L > 1){logdx[l] <- mvtnorm::dmvnorm(t(parm$X[i,,tt]),parm$mu[l,],parm$omega[l,,],log=T)}else{
          logdx[l] <- stats::dnorm(parm$X[i,,tt],parm$mu[l,],sqrt(parm$omega[l,,]),log = T)}
      }
      logZit.aux <- logdx + log(parm$Q[i,tt,parm$Z[i,tt-1],]) + log(parm$Q[i,tt,,parm$Z[i,tt+1]])
      Zit.aux <- exp(logZit.aux-maxlogZit.aux)
      Zit.aux <- Zit.aux/sum(Zit.aux, na.rm = T)
      parm$Z[i,tt] <- sample(x=seq(1,model.attributes$G),size=1,prob=Zit.aux)
    }
  }
  tt=model.attributes$times
  for(i in 1:model.attributes$S){
    for(l in 1:model.attributes$G){
      if(model.attributes$L > 1){logdx[l] <- mvtnorm::dmvnorm(t(parm$X[i,,tt]),parm$mu[l,],parm$omega[l,,],log=T)}else{
        logdx[l] <- stats::dnorm(parm$X[i,,tt],parm$mu[l,],sqrt(parm$omega[l,,]),log=T)}
    }
    logZit.aux <- logdx + log(parm$Q[i,tt,parm$Z[i,tt-1],])
    Zit.aux <- exp(logZit.aux-maxlogZit.aux)
    Zit.aux <- Zit.aux/sum(Zit.aux, na.rm = T)
    parm$Z[i,tt] <- sample(x=seq(1,model.attributes$G),size=1,prob=Zit.aux)
  }
  return(parm)
}

#' Simulate sample of group mean, mu
#'
#' @keywords internal
#' @noRd
simulate.mu = function(model.attributes,hyp.parm, parm) {
  for(l in 1:model.attributes$G){
    n.assigned<-sum(parm$Z==l)
    if(n.assigned > 0){
      ind <- seq(1,model.attributes$S)[parm$Z[,1]==l]
      if(length(ind)>0){
        # len <- length(parm$X[seq(1,model.attributes$S)[parm$Z[,1]==l],,1])
        # ext.len <- len %% model.attributes$L
        # parm.X <- sample(parm$X[seq(1,model.attributes$S)[parm$Z[,1]==l],,1],(len+ext.len),replace=T)
        x.selected <- matrix(parm$X[seq(1,model.attributes$S)[parm$Z[,1]==l],,1],ncol=model.attributes$L)
      }else{
        x.selected <- c()
      }
      if(model.attributes$times > 1){
        for(tt in 2:model.attributes$times){
          ind <- seq(1,model.attributes$S)[parm$Z[,tt]==l]
          if(length(ind)>0){
            x.selected <- rbind(x.selected, matrix(parm$X[seq(1,model.attributes$S)[parm$Z[,tt]==l],,tt],ncol=model.attributes$L))
          }
        }
      }

      # update mu
      mu.solve = solve(hyp.parm$mu.C[l,,])
      omega.solve = solve(parm$omega[l,,])
      mu.C.star = solve(mu.solve + n.assigned*omega.solve)
      if(model.attributes$L > 1){
        mu.m.star = mu.C.star %*% (mu.solve%*%hyp.parm$mu.m[l,] + n.assigned*omega.solve%*%apply(x.selected,2,mean))
      }
      if(model.attributes$L == 1){
        mu.m.star = mu.C.star %*% (mu.solve%*%hyp.parm$mu.m[l,] + n.assigned*omega.solve%*%mean(x.selected))
      }
    }else{
      mu.C.star = hyp.parm$mu.C[l,,]
      mu.m.star = hyp.parm$mu.m[l,]
    }

    # parm$mu[l,] <- mvtnorm::rmvnorm(1,mu.m.star,mu.C.star) CHANGE i made
    if(model.attributes$L>1){
      parm$mu[l,] <- mvtnorm::rmvnorm(1,mu.m.star,mu.C.star)
    }else{
      parm$mu[l,] <- stats::rnorm(1,mu.m.star,sqrt(mu.C.star))
    }

  }
  return(parm)
}

#' Simulate a sample of group covariance, Omega
#'
#' @keywords internal
#' @noRd
simulate.omega = function(model.attributes, hyp.parm, parm){

  X.matrix = apply(parm$X, 2, c)
  Z.vector = as.vector(parm$Z)
  Omegasum = array(0,c(model.attributes$G,model.attributes$L,model.attributes$L))

  # Simulate the Omega matrix for the first group. This is a diagonal matrix
  g = 1
  t.difference = t(X.matrix[Z.vector == g,]) - parm$mu[g,]
  sum.squares = apply(t.difference^2,1,sum)
  # if(l>1), and if(L=1), change the following line.
  if(model.attributes$L==1){
    parm$omega[g,,]<- 1 / stats::rgamma(model.attributes$L,
                                        shape=hyp.parm$omega.diag.nu + sum(Z.vector == g)/2,
                                        rate=hyp.parm$omega.diag.nu*hyp.parm$omega.psi[g,,] + sum.squares/2)
  }else{diag(parm$omega[g,,]) <- 1 / stats::rgamma(model.attributes$L,
                                                   shape=hyp.parm$omega.diag.nu + sum(Z.vector == g)/2,
                                                   rate=hyp.parm$omega.diag.nu*diag(hyp.parm$omega.psi[g,,]) + sum.squares/2)
  }

  # If there are 2 or more groups and more than 1 factor, simulate the Omega matrix for those groups
  if(model.attributes$G > 1 & model.attributes$L>1) for(g in 2:model.attributes$G){
    t.difference = t(X.matrix[Z.vector == g,]) - parm$mu[g,]
    Omegasum[g,,] = t.difference %*% t(t.difference)
    parm$omega[g,,] <- LaplacesDemon::rinvwishart(sum(Z.vector == g) + hyp.parm$omega.nu,
                                                  hyp.parm$omega.psi[g,,] + Omegasum[g,,])
  }
  if(model.attributes$G > 1 & model.attributes$L==1) for(g in 2:model.attributes$G){
    t.difference = t(X.matrix[Z.vector == g,]) - parm$mu[g,]
    Omegasum[g,,] = t.difference %*% t(t.difference)
    parm$omega[g,,] <- 1/stats::rgamma(model.attributes$L,
                                       shape=sum(Z.vector == g)/2 + hyp.parm$omega.nu,
                                       rate=hyp.parm$omega.nu*hyp.parm$omega.psi[g,,] + Omegasum[g,,]/2)
  }
  return(parm)
}

#' Simulate a sample of uniquenesses, sigma squared
#'
#' @keywords internal
#' @noRd
simulate.sigma <- function(model.attributes, hyp.parm, parm, data){
  X.matrix = apply(parm$X, 2, c)
  data.matrix = apply(data, 2, c)
  n.aux = hyp.parm$n.sigma + model.attributes$S * model.attributes$times
  difference = data.matrix - X.matrix %*% t(parm$B)
  n.s2.aux = hyp.parm$n.s2.sigma + colSums(difference^2)
  parm$sigma2 = 1 / stats::rgamma(model.attributes$R,shape=n.aux/2,rate = n.s2.aux/2)

  return(parm)
}


#' Simulate tau squared, variance of factor loadings
#'
#' @keywords internal
#' @noRd
simulate.tau <- function(model.attributes, hyp.parm, parm){
  n.aux = hyp.parm$n.tau + model.attributes$R - c(1:model.attributes$L)
  # the minus 1 is to remove the main diagonal elements that are fixed at 1
  n.s2.aux = hyp.parm$n.s2.tau + colSums(parm$B^2) - 1
  parm$tau2 = 1 / stats::rgamma(model.attributes$L,shape=n.aux/2,rate = n.s2.aux/2)
  return(parm)
}

#' Simulate a sample of common factors, X
#'
#' @keywords internal
#' @noRd
simulate.X = function(model.attributes, parm, data){

  SigmaV.inv <- diag(1/parm$sigma2)
  Omega.inv <- parm$omega
  var.aux <- parm$omega
  chol.var.aux <- parm$omega

  for(j in 1:model.attributes$G){
    Omega.inv[j,,] <- solve(parm$omega[j,,])
    var.aux[j,,] <- solve(Omega.inv[j,,] + t(parm$B) %*% SigmaV.inv %*% parm$B)
    chol.var.aux[j,,] = chol(var.aux[j,,])
  }

  for(t in 1:model.attributes$times){
    for(i in 1:model.attributes$S){
      muselect <- parm$mu[parm$Z[i,t],]
      mean.aux = var.aux[parm$Z[i,t],,] %*% (t(parm$B) %*% SigmaV.inv%*% data[i,,t] + Omega.inv[parm$Z[i,t],,]%*%muselect)
      parm$X[i,,t] = mean.aux + t(chol.var.aux[parm$Z[i,t],,]) %*% stats::rnorm(model.attributes$L)
    }
  }
  return (parm)
}

#' Gibbs sampler of BDCFMr using cpp and MH
#'
#' @useDynLib BDCFMr, .registration = TRUE
#' @importFrom Rcpp evalCpp
#'
#' @keywords internal
#' @noRd
BDCFMrMHcpp_terminal <- function(data, R.it, model.attributes, hyp.parm, n.iter, verbose=FALSE, every=1, intercept=TRUE, covariance = T, withX = F){


  if(intercept){
    n.reg <- model.attributes$n.reg + 1
  }else{
    n.reg <- model.attributes$n.reg
  }

  n.save <- floor(n.iter / every)

  parm <- NULL
  parm$X <- array(0,c(model.attributes$S,model.attributes$L,model.attributes$times))
  parm$B<-matrix(0,model.attributes$R,model.attributes$L)

  for(i in 1:model.attributes$L){
    parm$B[i,i] <-1
    parm$B[(i+1):model.attributes$R,i] <- stats::rnorm(model.attributes$R - i,mean = 0,sd = .1)
  }
  parm$mu <- hyp.parm$mu.m
  parm$omega <- hyp.parm$omega.psi # empirical Bayes procedure
  if(model.attributes$L > 1){
    parm$omega[1,,] <- diag(diag(parm$omega[1,,]))
  }
  probs.aux<-table(hyp.parm$data.clust)
  # putting the largest cluster as the 1st cluster and set prior so it favors that.
  if(model.attributes$G > 1){
    parm$init.prob <- probs.aux/sum(probs.aux)
  }else{parm$init.prob <- c(1)}
  parm$Z <- hyp.parm$data.clust
  parm$sigma2 <- rep(1,model.attributes$R)
  parm$tau <- rep(1, model.attributes$L)

  parm$beta.lj <- array(NA, dim = c(model.attributes$G,(model.attributes$G-1),(n.reg)))

  ##########################################################################################################
  beta.lj <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  for(l in 1:model.attributes$G){
    for(j in 1:(model.attributes$G-1)){
      beta.lj[l,j,] <- rep(0, n.reg)
    }
  }

  beta.curr <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  beta.prop <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  beta.curr <- beta.lj

  p <- (model.attributes$G-1) * (n.reg)

  for(l in 1:model.attributes$G){
    beta.vec <- as.vector(beta.curr[l,,])
    beta.grad <- gradient(beta.vec, l, R.it, model.attributes, parm, hyp.parm)
    beta.hessian <- hessian.beta(beta.vec, l, R.it, model.attributes, parm, hyp.parm)
    Z <- stats::rnorm(p, 0, 1)
    u.chol.inv <- matrix.MP.sqrt(-beta.hessian)
    cov.curr.sqrt <- (2.4/sqrt(p)) * u.chol.inv
    mean.curr <- beta.vec
    prop.unstruc <- mean.curr + cov.curr.sqrt %*% Z
    beta.prop[l,,] <- matrix(prop.unstruc, nrow = (model.attributes$G-1))

    # mean vector and covariance matrix of the reverse step
    beta.vec <- as.vector(beta.prop[l,,])
    beta.grad <- gradient(beta.vec, l, R.it, model.attributes, parm, hyp.parm)
    beta.hessian <- hessian.beta(beta.vec, l, R.it, model.attributes, parm, hyp.parm)
    u.chol.inv <- matrix.MP.sqrt(-beta.hessian)
    cov.prop.sqrt <- (2.4/sqrt(p)) * u.chol.inv
    mean.prop <- beta.vec

    # compute using the fc distribution for both instead.
    log.a <- fullconditional.betalj(as.vector(beta.prop[l,,]),l, R.it, parm, hyp.parm, model.attributes)-
      fullconditional.betalj(as.vector(beta.curr[l,,]),l, R.it, parm, hyp.parm, model.attributes)
    log.a <- log.a + mvtnorm::dmvnorm(as.vector(beta.curr[l,,]), mean.prop,
                                      cov.prop.sqrt %*% t(cov.prop.sqrt), log = T)
    log.a <- log.a - mvtnorm::dmvnorm(as.vector(beta.prop[l,,]), mean.curr,
                                      cov.curr.sqrt %*% t(cov.curr.sqrt), log = T)


    if(log.a > log(stats::runif(1))){
      parm$beta.lj[l,,] <- beta.prop[l,,]
    }else{
      parm$beta.lj[l,,] <- beta.curr[l,,]
    }
  }

  parm$Q<-array(0,dim=c(model.attributes$S,model.attributes$times,model.attributes$G,model.attributes$G))

  # put Q together using Rit and beta
  aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
  # for(i in 1:model.attributes$S){
  for(tt in 1:model.attributes$times){
    for(l in 1:model.attributes$G){
      aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
      parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
    }
  }

  if(withX){
    X.Gibbs <- array(NA, c(n.save, model.attributes$S, model.attributes$L, model.attributes$times))
  }
  B.Gibbs <- array(NA, c(n.save, model.attributes$R, model.attributes$L))
  mu.Gibbs <- array(NA, c(n.save, model.attributes$G, model.attributes$L))
  Omega.Gibbs <- array(NA, c(n.save, model.attributes$G, model.attributes$L, model.attributes$L))
  probs.Gibbs <- matrix(NA, n.save, model.attributes$G)
  Z.Gibbs <- array(NA, c(n.save, model.attributes$S, model.attributes$times))
  sigma2.Gibbs <- matrix(NA, n.save, model.attributes$R)
  tau.Gibbs <- matrix(NA, n.save, model.attributes$L)
  beta.Gibbs <- array(NA, c(n.save, model.attributes$G, model.attributes$G-1, n.reg))

  g.save <- 1

  for(g in 2:n.iter){
    parm$X <- simulate_X(model.attributes, parm, data)
    parm$mu <- simulate_mu(model.attributes,hyp.parm, parm)
    parm$omega <-  simulate_omega(model.attributes, hyp.parm, parm)
    parm$B <- simulate_B(model.attributes, parm, data)
    parm$sigma2 <- simulate_sigma(model.attributes, hyp.parm, parm, data)
    parm$tau <- simulate_tau(model.attributes, hyp.parm, parm)
    parm$beta.lj = simulate_hmm_beta_MH(model.attributes, parm, hyp.parm, R.it)
    Q3d = simulate_hmmr_Q(model.attributes, parm, R.it)
    # Reshape 3D cube to 4D array
    parm$Q <- array(Q3d, dim = c(model.attributes$S, model.attributes$times, model.attributes$G, model.attributes$G))
    # parm$Q = simulate_hmmr_Q(model.attributes, parm, R.it)
    if(model.attributes$G > 1){
      parm$Z <- simulate_hmmr_Z(model.attributes, parm)
      parm$init.prob <- simulate_hmm_init_prob(model.attributes, parm, hyp.parm)
    }

    if(every == 1 & g.save == 1){
      if(withX){
        X.Gibbs[g.save,,,] <- parm$X
      }
      B.Gibbs[g.save,,] <- parm$B
      mu.Gibbs[g.save,,] <- parm$mu
      Omega.Gibbs[g.save,,,] <- parm$omega
      probs.Gibbs[g.save,] <- parm$init.prob
      Z.Gibbs[g.save,,] <- parm$Z
      sigma2.Gibbs[g.save,] <- parm$sigma2
      tau.Gibbs[g.save,] <- parm$tau
      beta.Gibbs[g.save,,,] <- parm$beta.lj
      g.save <- g.save + 1
    }
    if(g %% every == 0){
      if(withX){
        X.Gibbs[g.save,,,] <- parm$X
      }
      B.Gibbs[g.save,,] <- parm$B
      mu.Gibbs[g.save,,] <- parm$mu
      Omega.Gibbs[g.save,,,] <- parm$omega
      probs.Gibbs[g.save,] <- parm$init.prob
      Z.Gibbs[g.save,,] <- parm$Z
      sigma2.Gibbs[g.save,] <- parm$sigma2
      tau.Gibbs[g.save,] <- parm$tau
      beta.Gibbs[g.save,,,] <- parm$beta.lj
      g.save <- g.save + 1
    }
    if(verbose){
      if (g %% 10000 == 0){cat("Done G = ", model.attributes$G, ", K = ", model.attributes$L, ", ",g,"th step\n")}
    }
  }
  if(withX){
    all.Gibbs <- list(X.Gibbs, mu.Gibbs, Omega.Gibbs, B.Gibbs, sigma2.Gibbs, tau.Gibbs, beta.Gibbs, Z.Gibbs, probs.Gibbs)
    names(all.Gibbs) <- c("X", "mu", "Omega", "B", "sigma2", "tau2", "beta.lj", "Zit", "init.prob")
  }else{
    all.Gibbs <- list(mu.Gibbs, Omega.Gibbs, B.Gibbs, sigma2.Gibbs, tau.Gibbs, beta.Gibbs, Z.Gibbs, probs.Gibbs)
    names(all.Gibbs) <- c("mu", "Omega", "B", "sigma2", "tau2", "beta.lj", "Zit", "init.prob")
  }
  return(all.Gibbs)
}

#' Internal Gibbs sampler of BDCFM using R and MH
#'
#' @keywords internals
#' @noRd
BDCFMrMH_R_terminal <- function(data, R.it, model.attributes, hyp.parm, n.iter, verbose=FALSE, every=1, intercept=TRUE, covariance = T, withX = F){

  parm = initialize.hmm.gibbs.bdcfm.MH(R.it, model.attributes, hyp.parm, intercept)
  n.save <- floor(n.iter / every)
  gibbs.results = initialize.hmmr.gibbs.results(model.attributes, parm, n.save, intercept)

  g.save <- 1
  if(every == 1){
    gibbs.results = updated.hmm.gibbs.iteration(gibbs.results, parm, 1, withX)
    g.save <- g.save + 1
  }

  for(g in 2:n.iter){
    ##### simulate Xs
    parm = simulate.X(model.attributes, parm, data)
    ##### Simulate mu's ####
    parm = simulate.mu(model.attributes,hyp.parm, parm)
    ##### Simulate Omega's #####
    parm = simulate.omega(model.attributes, hyp.parm, parm)
    ##### Simulate B  #####
    parm = simulate.B(model.attributes, parm, data)
    ##### Simulate sigma2's #####
    parm = simulate.sigma(model.attributes,hyp.parm, parm, data)
    ##### Simulate tau's #####
    parm = simulate.tau(model.attributes, hyp.parm, parm)
    ##### Simulate beta.lj #####
    parm = simulate.hmm.beta.MH(model.attributes, parm, hyp.parm, R.it, intercept)
    ##### Simulate Q  #####
    parm = simulate.hmmr.Q(model.attributes, parm, R.it, intercept)
    ##### Simulate Zit's and mixture probabilities #####
    parm = simulate.hmmr.Z(model.attributes, parm)
    ##### Simulate initial probabilities #####
    parm = simulate.hmm.init.prob(model.attributes,parm, hyp.parm)

    if(g %% every == 0){
      gibbs.results = updated.hmm.gibbs.iteration(gibbs.results, parm, g.save, withX)
      g.save <- g.save + 1
      if(verbose){
        cat("Done G = ", model.attributes$G, ", K = ", model.attributes$L, ", no. of regressors = ", model.attributes$n.reg, ", ",g,"th step\n")
      }}
  }
  return(gibbs.results)
}

#' Gibbs sampler of BDCFMr using cpp and optim
#'
#' @useDynLib BDCFMr, .registration = TRUE
#' @importFrom Rcpp evalCpp
#'
#' @keywords internal
#' @noRd
BDCFMroptimcpp_terminal <- function(data, R.it, model.attributes, hyp.parm, n.iter, verbose=FALSE, every=1, intercept=TRUE, covariance = T, withX = F){

  if(intercept){
    n.reg <- model.attributes$n.reg + 1
  }else{
    n.reg <- model.attributes$n.reg
  }

  n.save <- floor(n.iter / every)

  parm <- NULL
  parm$X <- array(0,c(model.attributes$S,model.attributes$L,model.attributes$times))
  parm$B<-matrix(0,model.attributes$R,model.attributes$L)

  for(i in 1:model.attributes$L){
    parm$B[i,i] <-1
    parm$B[(i+1):model.attributes$R,i] <- stats::rnorm(model.attributes$R - i,mean = 0,sd = .1)
  }
  parm$mu <- hyp.parm$mu.m
  parm$omega <- hyp.parm$omega.psi # empirical Bayes procedure
  if(model.attributes$L > 1){
    parm$omega[1,,] <- diag(diag(parm$omega[1,,]))
  }
  probs.aux<-table(hyp.parm$data.clust)
  # putting the largest cluster as the 1st cluster and set prior so it favors that.
  if (model.attributes$G > 1)
  {
    parm$init.prob <- probs.aux/sum(probs.aux)
  }else{parm$init.prob <- c(1)}
  parm$Z <- hyp.parm$data.clust
  parm$sigma2 <- rep(1,model.attributes$R)
  parm$tau <- rep(1, model.attributes$L)

  parm$beta.lj <- array(NA, dim = c(model.attributes$G,(model.attributes$G-1),(n.reg)))

  ##########################################################################################################
  beta.lj <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  for(l in 1:model.attributes$G){
    for(j in 1:(model.attributes$G-1)){
      beta.lj[l,j,] <- stats::rnorm((n.reg), 0, 1.5)
    }
  }


  fullconditional.betalj <- function(beta.vec, param){

    #assign l value
    l <- param

    # reconstruct beta.lj
    beta <- matrix(beta.vec, nrow=(model.attributes$G-1))

    R.sum <- matrix(0, nrow = (model.attributes$G-1), ncol = ncol(beta))
    for(j in 1:(model.attributes$G-1)){
      for(tt in 2:model.attributes$times){
        index.list <- which((parm$Z[,tt-1]==l)&(parm$Z[,tt]==j))
        if(length(index.list) != 0){
          if(ncol(beta) == 1 & length(index.list) > 1){
            R.sum[j,] <- R.sum[j,] + sum(R.it[index.list,tt,])
          }else if(length(index.list) == 1){
            R.sum[j,] <- R.sum[j,] + (R.it[index.list,tt,])
          }else{
            R.sum[j,] <- R.sum[j,] + colSums(R.it[index.list,tt,])
          }
        }
      }
    }
    log.num <- sum(beta*R.sum)
    log.denom <- 0
    for(tt in 2:model.attributes$times){
      index.list <- which(parm$Z[,tt-1]==l)
      if(length(index.list) != 0){
        if(model.attributes$G == 2 & length(index.list) > 1){
          log.denom <- log.denom + sum(log(1 + (exp(R.it[index.list,tt,]%*%t(beta)))))
        }else if(length(index.list) == 1){
          log.denom <- log.denom + sum(log(1 + sum(exp(R.it[index.list,tt,]%*%t(beta)))))
        }else{
          log.denom <- log.denom + sum(log(1 + rowSums(exp(R.it[index.list,tt,]%*%t(beta)))))
        }
      }
    }
    # log.num - log.denom + sum(stats::dnorm(beta, mean=0, sd=hyp.parm$sigma.beta, log=T))
    # for zellner's g prior
    log.num - log.denom + sum(mvtnorm::dmvnorm(beta, rep(0,ncol(beta)), hyp.parm$sigma.beta2, log=T))
  }


  beta.curr <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  beta.prop <- array(NA, dim=c(model.attributes$G, (model.attributes$G-1), (n.reg)))
  beta.curr <- beta.lj

  for(l in 1:model.attributes$G){
    beta.vec <- as.vector(beta.curr[l,,])
    if(length(beta.vec) == 1){
      phi <- stats::optim(par = beta.vec,
                          fn = fullconditional.betalj,
                          param = l,
                          method = "Brent",
                          lower = beta.vec - 20,
                          upper = beta.vec + 20,
                          control = list(fnscale = -1),#, maxit = 10000
                          hessian = TRUE)
    }else{
      # cat("fullconditional.betalj(beta.vec, l)=",fullconditional.betalj(beta.vec, l),"\n")
      # cat("fullconditional.betalj(beta.vec-20, l)=",fullconditional.betalj(beta.vec-20, l),"\n")
      # cat("fullconditional.betalj(beta.vec+20, l)=",fullconditional.betalj(beta.vec+20, l),"\n")
      phi<-stats::optim(par=beta.vec, fn=fullconditional.betalj,
                        param=l,
                        method = "L-BFGS-B",
                        lower = beta.vec - 20,
                        upper = beta.vec + 20,
                        control=list("fnscale"=-1), hessian=TRUE)#
    }
    if(phi$convergence==1){
      cat("convergence 1 for l :", l,"\n")
    }
    beta.prop[l,,] <- matrix(mvtnorm::rmvnorm(1, phi$par, -2.5*solve(phi$hessian))
                             ,nrow=(model.attributes$G-1))

    # compute using the fc distribution for both instead.
    log.a <- fullconditional.betalj(as.vector(beta.prop[l,,]),l)-fullconditional.betalj(as.vector(beta.curr[l,,]),l)
    log.a <- log.a + mvtnorm::dmvnorm(as.vector(beta.curr[l,,]), phi$par,
                                      -2.5*solve(phi$hessian), log = T)
    - mvtnorm::dmvnorm(as.vector(beta.prop[l,,]), phi$par, -2.5*solve(phi$hessian), log = T)
    if(log.a > log(stats::runif(1))){
      parm$beta.lj[l,,] <- beta.prop[l,,]
    }else{
      parm$beta.lj[l,,] <- beta.curr[l,,]
    }
  }

  parm$Q<-array(0,dim=c(model.attributes$S,model.attributes$times,model.attributes$G,model.attributes$G))

  # put Q together using Rit and beta
  aux<-matrix(NA, nrow = model.attributes$S, (model.attributes$G-1))
  # for(i in 1:model.attributes$S){
  for(tt in 1:model.attributes$times){
    for(l in 1:model.attributes$G){
      aux <- exp(R.it[,tt,]%*%t(matrix(parm$beta.lj[l,,], nrow=(model.attributes$G-1))))
      parm$Q[,tt,l,] <- cbind(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
    }
  }

  if(withX){
    X.Gibbs <- array(NA, c(n.save, model.attributes$S, model.attributes$L, model.attributes$times))
  }
  B.Gibbs <- array(NA, c(n.save, model.attributes$R, model.attributes$L))
  mu.Gibbs <- array(NA, c(n.save, model.attributes$G, model.attributes$L))
  Omega.Gibbs <- array(NA, c(n.save, model.attributes$G, model.attributes$L, model.attributes$L))
  probs.Gibbs <- matrix(NA, n.save, model.attributes$G)
  Z.Gibbs <- array(NA, c(n.save, model.attributes$S, model.attributes$times))
  sigma2.Gibbs <- matrix(NA, n.save, model.attributes$R)
  tau.Gibbs <- matrix(NA, n.save, model.attributes$L)
  beta.Gibbs <- array(NA, c(n.save, model.attributes$G, model.attributes$G-1, n.reg))

  g.save <- 1

  for(g in 2:n.iter){
    parm$X <- simulate_X(model.attributes, parm, data)
    parm$mu <- simulate_mu(model.attributes,hyp.parm, parm)
    parm$omega <-  simulate_omega(model.attributes, hyp.parm, parm)
    parm$B <- simulate_B(model.attributes, parm, data)
    parm$sigma2 <- simulate_sigma(model.attributes, hyp.parm, parm, data)
    parm$tau <- simulate_tau(model.attributes, hyp.parm, parm)
    parm$beta.lj = simulate_hmm_beta_optim(model.attributes, parm, hyp.parm, R.it)
    Q3d = simulate_hmmr_Q(model.attributes, parm, R.it)
    # Reshape 3D cube to 4D array
    parm$Q <- array(Q3d, dim = c(model.attributes$S, model.attributes$times, model.attributes$G, model.attributes$G))
    if(model.attributes$G > 1){
      parm$Z <- simulate_hmmr_Z(model.attributes, parm)
      parm$init.prob <- simulate_hmm_init_prob(model.attributes, parm, hyp.parm)
    }

    if(every == 1 & g.save == 1){
      if(withX){
        X.Gibbs[g.save,,,] <- parm$X
      }
      B.Gibbs[g.save,,] <- parm$B
      mu.Gibbs[g.save,,] <- parm$mu
      Omega.Gibbs[g.save,,,] <- parm$omega
      probs.Gibbs[g.save,] <- parm$init.prob
      Z.Gibbs[g.save,,] <- parm$Z
      sigma2.Gibbs[g.save,] <- parm$sigma2
      tau.Gibbs[g.save,] <- parm$tau
      beta.Gibbs[g.save,,,] <- parm$beta.lj
      g.save <- g.save + 1
    }
    if(g %% every == 0){
      if(withX){
        X.Gibbs[g.save,,,] <- parm$X
      }
      B.Gibbs[g.save,,] <- parm$B
      mu.Gibbs[g.save,,] <- parm$mu
      Omega.Gibbs[g.save,,,] <- parm$omega
      probs.Gibbs[g.save,] <- parm$init.prob
      Z.Gibbs[g.save,,] <- parm$Z
      sigma2.Gibbs[g.save,] <- parm$sigma2
      tau.Gibbs[g.save,] <- parm$tau
      beta.Gibbs[g.save,,,] <- parm$beta.lj
      g.save <- g.save + 1
    }
    if(verbose){
      if (g %% 10000 == 0){cat("Done G = ", model.attributes$G, ", K = ", model.attributes$L, ", ",g,"th step\n")}
    }
  }

  if(model.attributes$G == 1){
    Z.Gibbs <- array(1, c(n.save, model.attributes$S, model.attributes$times))
    probs.Gibbs <- matrix(1, n.save, 1)
  }

  if(withX){
    all.Gibbs <- list(X.Gibbs, mu.Gibbs, Omega.Gibbs, B.Gibbs, sigma2.Gibbs, tau.Gibbs, beta.Gibbs, Z.Gibbs, probs.Gibbs)
    names(all.Gibbs) <- c("X", "mu", "Omega", "B", "sigma2", "tau", "beta.lj", "Zit", "init.prob")
  }else{
    all.Gibbs <- list(mu.Gibbs, Omega.Gibbs, B.Gibbs, sigma2.Gibbs, tau.Gibbs, beta.Gibbs, Z.Gibbs, probs.Gibbs)
    names(all.Gibbs) <- c("mu", "Omega", "B", "sigma2", "tau", "beta.lj", "Zit", "init.prob")
  }
  return(all.Gibbs)
}

#' Internal Gibbs sampler of BDCFM using R and optim
#'
#' @keywords internals
#' @noRd
BDCFMroptim_R_terminal <- function(data, R.it, model.attributes, hyp.parm, n.iter, verbose=FALSE, every=1, intercept=TRUE, covariance = T, withX = F){

  parm = initialize.hmm.gibbs.bdcfm.optim(R.it, model.attributes, hyp.parm, intercept)
  n.save <- floor(n.iter / every)
  gibbs.results = initialize.hmmr.gibbs.results(model.attributes, parm, n.save, intercept)

  g.save <- 1
  if(every == 1){
    gibbs.results = updated.hmm.gibbs.iteration(gibbs.results, parm, 1, withX)
    g.save <- g.save + 1
  }

  for(g in 2:n.iter){
    ##### simulate Xs
    parm = simulate.X(model.attributes, parm, data)
    ##### Simulate mu's ####
    parm = simulate.mu(model.attributes,hyp.parm, parm)
    ##### Simulate Omega's #####
    parm = simulate.omega(model.attributes, hyp.parm, parm)
    ##### Simulate B  #####
    parm = simulate.B(model.attributes, parm, data)
    ##### Simulate sigma2's #####
    parm = simulate.sigma(model.attributes,hyp.parm, parm, data)
    ##### Simulate tau's #####
    parm = simulate.tau(model.attributes, hyp.parm, parm)
    ##### Simulate beta.lj #####
    parm = simulate.hmm.beta.optim(model.attributes, parm, hyp.parm, R.it, intercept)
    ##### Simulate Q  #####
    parm = simulate.hmmr.Q(model.attributes, parm, R.it, intercept)
    ##### Simulate Zit's and mixture probabilities #####
    parm = simulate.hmmr.Z(model.attributes, parm)
    ##### Simulate initial probabilities #####
    parm = simulate.hmm.init.prob(model.attributes,parm, hyp.parm)

    if(g %% every == 0){
      gibbs.results = updated.hmm.gibbs.iteration(gibbs.results, parm, g.save, withX)
      g.save <- g.save + 1
      if(verbose){
        cat("Done G = ", model.attributes$G, ", K = ", model.attributes$L, ", no. of regressors = ", model.attributes$n.reg, ", ",g,"th step\n")
      }}
  }
  return(gibbs.results)
}

#' prev Recursive log-likelihood of hidden Markov model
#'
#' @keywords internal
loglik.recur.hmmr0<-function(data, model.attributes, parm){

  # need loglstar.it instead? lstar.it value too small.
  logl.itj<-array(0,dim = c(model.attributes$S, model.attributes$times, model.attributes$G))
  # lstar.it <- matrix(NA,nrow=model.attributes$S, ncol=model.attributes$times)
  loglstar.it <- matrix(NA,nrow=model.attributes$S, ncol=model.attributes$times)
  # pi.itj<- array(0,dim = c(model.attributes$S, model.attributes$times, model.attributes$G))
  if(model.attributes$R>1){
    for(i in 1:model.attributes$S){
      for(j in 1:model.attributes$G){
        logl.itj[i,1,j] <- mvtnorm::dmvnorm(t(data[i,,1]),parm$y.mean[j,],parm$y.var[j,,],log=T)+log(parm$init.prob[j])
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
            # calculate part of equation first to simplify. Q[,,,j]
            A<-log(sum(exp(logl.itj[i,tt-1,]+log(parm$Q[,,,j]))))
            # for(l in 1:model.attributes$G){
            # sum over l.
            logl.itj[i,tt,j] <- A + mvtnorm::dmvnorm(t(data[i,,tt]),parm$y.mean[j,],parm$y.var[j,,],log = T)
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
        logl.itj[i,1,j] <- stats::dnorm(data[i,,1],parm$y.mean[j,],sqrt(parm$y.var[j,,]),log = T)+log(parm$init.prob[j])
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
            A<-log(sum(exp(logl.itj[i,tt-1,]+log(parm$Q[,,,j]))))
            # for(l in 1:model.attributes$G){
            # logl.itj[i,t,j] <- logl.itj[i,t,j] + logl.itj[i,t-1,l]*log(parm$Q[l,j])+stats::dnorm(data[i,,t],parm$y.mean[j,],sqrt(parm$y.var[j,,]),log = T)
            # }
            logl.itj[i,tt,j] <- A + stats::dnorm(data[i,,tt],parm$y.mean[j,],parm$y.var[j,,],log = T)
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


#' Recursive log-likelihood of hidden Markov model
#'
#' @keywords internal
loglik.recur.hmmr<-function(data, model.attributes, parm){

  # need loglstar.it instead? lstar.it value too small.
  logl.itj<-array(0,dim = c(model.attributes$S, model.attributes$times, model.attributes$G))
  # lstar.it <- matrix(NA,nrow=model.attributes$S, ncol=model.attributes$times)
  loglstar.it <- matrix(NA,nrow=model.attributes$S, ncol=model.attributes$times)
  # pi.itj<- array(0,dim = c(model.attributes$S, model.attributes$times, model.attributes$G))
  if(model.attributes$R>1){
    for(i in 1:model.attributes$S){
      for(j in 1:model.attributes$G){
        logl.itj[i,1,j] <- mvtnorm::dmvnorm(t(data[i,,1]),parm$y.mean[j,],parm$y.var[j,,],log=T)+log(parm$init.prob[j])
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
            # calculate part of equation first to simplify. Q[,,,j]
            A<-log(sum(exp(logl.itj[i,tt-1,]+log(parm$Q[i,tt,,j]))))
            # for(l in 1:model.attributes$G){
            # sum over l.
            logl.itj[i,tt,j] <- A + mvtnorm::dmvnorm(t(data[i,,tt]),parm$y.mean[j,],parm$y.var[j,,],log = T)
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
        logl.itj[i,1,j] <- stats::dnorm(data[i,,1],parm$y.mean[j,],sqrt(parm$y.var[j,,]),log = T)+log(parm$init.prob[j])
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
            # logl.itj[i,t,j] <- logl.itj[i,t,j] + logl.itj[i,t-1,l]*log(parm$Q[l,j])+stats::dnorm(data[i,,t],parm$y.mean[j,],sqrt(parm$y.var[j,,]),log = T)
            # }
            logl.itj[i,tt,j] <- A + stats::dnorm(data[i,,tt],parm$y.mean[j,],parm$y.var[j,,],log = T)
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

