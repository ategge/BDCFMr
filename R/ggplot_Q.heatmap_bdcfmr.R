#' @title  A heatmap of group assignments, Z using ggplot2
#' @description A heatmap of group assignments, Z using ggplot2. It first sorts by the largest group with the most assigned.
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param R.it   Regressor
#' @param true.val  Table of true group assignments, if applicable
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#' @param permutation relabeling of cluster assignment
#' @param r.level vector of levels to the value of regressor
#' @param add.fig output the figure as pdf
#'
#' @importFrom grDevices dev.off pdf
#'
#' @return  A heatmap of transition matrix Q
#' @export
ggplot_Q.heatmap_bdcfmr <- function(Gibbs, R.it, true.val=NA, burnin = NA, permutation = NA, r.level, add.fig = FALSE){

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

  # # Q1 <- array(NA, dim=c(n.iter - burnin,G, G))
  # for(iter in 1:(n.iter - burnin)){
  #   for(l in 1:G){
  #     aux <- exp(c(1,1)%*%t(matrix(Gibbs$beta.lj[burnin+iter,l,,], nrow=(G-1))))
  #     Q[iter,l,,2] <- c(aux/(1+rowSums(aux)),1/(1+rowSums(aux)))
  #   }
  # }

  jamacol <- c("#374E55FF", "#DF8F44FF", "#00A1D5FF", "#B24745FF", "#79AF97FF", "#6A6599FF", "#80796BFF")

  # Posterior means
  postmean <- vector("numeric",length=length(r.level))

  if(!is.na(true.val[1])){
    group <- paste("Cluster")
  }else{
    group <- paste("Subgroup")
  }

  from <- rep(1:G, each=G)
  to <- rep(1:G, G)

  plot_list <- list()

  for(l in 1:G){
    for(j in 1:G){
      postmean <- rbind(postmean, apply(Q[,l,j,],2,mean))
    }
  }
  postmean <- postmean[-1,]
  # df <- data.frame(from=from, to=to, true=true.val, postmean)
  plot_list <- list()

  df <- data.frame("from" = from, "to" = to, "true" = true.val, round(postmean,2))
  colnames(df)[4:5] <- paste("regressor",r.level)
  colnames(postmean) <- paste("regressor",r.level)

  plot_func <- function(m){
    p <- ggplot2::ggplot(df, aes(to, from, fill = m)) +
      ggplot2::geom_tile() +
      ggplot2::scale_fill_gradient2(low = jamacol[5], mid = "white", high = jamacol[1], midpoint = 0,
                                    limits = c(0, 1),
                                    breaks = seq(0, 1, by = 0.2),
                                    labels = seq(0,1, by = 0.2)) +
      ggplot2::scale_y_reverse() +
      geom_text(aes(label = round(m,2)), fontface = "bold") +
      ggplot2::labs(title = colnames(m),
                    x = paste0("To ", group),
                    y = paste0("From ", group),
                    fill = "Posterior Mean") +
      ggplot2::theme(axis.text = element_text(size = 16),
                     axis.title = element_text(size = 18),
                     legend.text = element_text(size = 16),
                     legend.title = element_text(size = 18))
    return(p)
  }

  plot_list <- apply(postmean,2,plot_func)

  if(add.fig){

    combined_grob <- Reduce(`/`, plot_list)

    ggplot2::ggsave(paste0("Q_heatmap_g",G,"l",L,"s",S,"times",times,".pdf"),
                    plot = ggplotify::as.ggplot(combined_grob),
                    width = 7, height = 7)
  }else{
    return(Reduce(`/`, plot_list))
  }
}
