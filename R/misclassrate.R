#' @title Computes the misclassification rate of \code{BDCFM}
#' @description It takes the latent clusters classified by \code{BDCFM}, analyzes the mean and sd of variables in the dataset under each cluster.
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param true.mean True mean of clusters in the dataset, if available.
#' @param true.cluster True cluster assignment of the dataset, if available.
#' @param burnin Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#'
#' @return  misclassification rate of \code{BDCFM}
#' @export
#'
misclassrate <- function(Gibbs, true.mean, true.cluster, burnin = NA) {


  if(length(dim(Gibbs$mu)) < 3){

    G <- dim(Gibbs$mu)[1]
    L <- dim(Gibbs$B)[2]
    S <- dim(Gibbs$Zit)[1]
    times <- dim(Gibbs$Zit)[2]

    sim.Z.mode <- Gibbs$Zit

    clusterSizes <- as.vector(table(sim.Z.mode))
    largestCluster <- as.vector(which.max(table(sim.Z.mode)))
    cat("The largest cluster is Cluster", largestCluster, "with", clusterSizes[largestCluster], "elements.\n")

    # Permutation vector for label realignment
    est.means <- Gibbs$mu

    # permutation <- max.col(t(confusionMatrix), ties.method = "first")

    dist.matrix <- as.matrix(stats::dist(rbind(true.mean, est.means)))[(G+1):(2*G),1:G]

    permutation <- as.vector(apply(dist.matrix, 2, which.min))

    confusionMatrix <- table(sim.Z.mode, true.cluster)

    confusionMatrix <- confusionMatrix[permutation, ]

    misclass <- 1-(sum(diag(confusionMatrix))/sum(confusionMatrix))

  }else{

    if(is.na(burnin)){burnin <- round(dim(Gibbs$B)[1] / 10)}

    G <- dim(Gibbs$mu)[2]
    L <- dim(Gibbs$B)[3]
    S <- dim(Gibbs$Zit)[2]
    times <- dim(Gibbs$Zit)[3]
    n.iter <- dim(Gibbs$B)[1]

    turns <- seq(burnin + 1, n.iter)

    # Identifying the largest cluster
    source("~/bdfm/HMM/hmm-regr/getmode.R")

    sim.Z.mode <- matrix(NA,S,times)
    # run each time for BCFM and BDCFM:
    for(s in 1:S){
      for(t in 1:times){
        sim.Z.mode[s,t] <- getmode(Gibbs$Zit[turns,s,t])
      }
    }
    clusterSizes <- as.vector(table(sim.Z.mode))
    largestCluster <- as.vector(which.max(table(sim.Z.mode)))
    cat("The largest cluster is Cluster", largestCluster, "with", clusterSizes[largestCluster], "elements.\n")

    # Permutation vector for label realignment
    est.means <- apply(Gibbs$mu[turns,,], c(2,3), mean)

    dist.matrix <- as.matrix(stats::dist(rbind(true.mean, est.means)))[(G+1):(2*G),1:G]

    permutation <- as.vector(apply(dist.matrix, 2, which.min))

    confusionMatrix <- table(sim.Z.mode, true.cluster)

    confusionMatrix <- confusionMatrix[permutation, ]

    misclass <- 1-(sum(diag(confusionMatrix))/sum(confusionMatrix))

  }

  return(misclass)

}
