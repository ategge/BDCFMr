#' @title Mean and standard deviation exploration of each variable
#' @description It takes the latent clusters classified by \code{BDCFM}, analyzes the mean and sd of variables in the dataset under each cluster.
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param data Dataset you want to use BDCFM model on.
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#'
#' @return  List of variable names in the dataset, cluster across timepoints, and variable means and standard deviation under clusters
#' @export
#'
data_model_exploration <- function(Gibbs, data, burnin=NA){

  n.iter <- dim(Gibbs$B)[1]
  if(is.na(burnin)){burnin <- round(n.iter / 10)}
  turns <- seq(burnin + 1, n.iter)
  S <- dim(Gibbs$Zit)[2]
  times <- dim(Gibbs$Zit)[3]
  R <- dim(Gibbs$B)[2]
  G <- dim(Gibbs$mu)[2]
  L <- dim(Gibbs$B)[3]


  names <- NA
  if(is.data.frame(data)){
    if(!is.null(names(data))){names <- names(data)}else{names <- paste0("V",1:R)}}
  else if(is.matrix(data)){
    names <- paste0("V",1:R)
    data <- as.data.frame(data)
  }else{
    names <- paste0("V",1:R)
    data.matrix = c()
    for(tt in 1:times){
      data.matrix = rbind(data.matrix,as.matrix(data[,,tt]))
    }
    data <- as.data.frame(data.matrix)
  }

  sim.Z.mode <- matrix(NA,S,times)
  # run each time for BCFM and BDCFM:
  for(s in 1:S){
    for(t in 1:times){
      sim.Z.mode[s,t] <- getmode(Gibbs$Zit[turns,s,t])
    }
  }

  analysis <- NULL
  analysis$names <- names
  analysis$group_by_time <- apply(sim.Z.mode, 2, table)

  sim.Z.mode.vec <- c()
  for(tt in 1:times){
    sim.Z.mode.vec <- c(sim.Z.mode.vec, sim.Z.mode[,tt])
  }
  data$cluster <- sim.Z.mode.vec
  analysis$table1 <- tableone::CreateTableOne(names(data), strata = "cluster",data=data)

  return(analysis)
}
