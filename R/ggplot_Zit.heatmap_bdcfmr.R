#' @title  A heatmap of group assignments, Z using ggplot2
#' @description A heatmap of group assignments, Z using ggplot2. It first sorts by the largest group with the most assigned.
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param true.val  Table of true group assignments, if applicable
#' @param permutation  relabeling of cluster assignment
#' @param maint Title of the plot
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#' @param add.fig output the figure as pdf
#'
#' @importFrom grDevices dev.off pdf
#' @importFrom tidyr "%>%" gather
#'
#' @return  A heatmap of Z
#' @export

ggplot_Zit.heatmap_bdcfmr <- function(Gibbs, true.val = NA, permutation = NA, maint = "", burnin = NA, add.fig = FALSE){#, true.val = NA

  # true.val should be the original group, ordered by the first subject's observations by all time
  if(is.null(Gibbs$Zit)){Gibbs$Zit <- Gibbs$Z}
  n.iter <- dim(Gibbs$Zit)[1]
  S <- dim(Gibbs$Zit)[2]
  times <- dim(Gibbs$Zit)[3]
  n <- dim(Gibbs$Zit)[2]
  G <- dim(Gibbs$Omega)[2]
  n.reg <- dim(Gibbs$beta.lj)[4]

  if(all(is.na(permutation))){permutation = 1:G}
  Zit <- apply(Gibbs$Zit, c(2,3), function(x){permutation[match(x, 1:G)]})

  if(!is.na(true.val[1])){
    group <- paste("Cluster")
  }else{
    group <- paste("Subgroup")
  }


  if(is.na(burnin)){burnin <- round(n.iter / 10)}
  turns <- seq(burnin + 1, n.iter)
  # a vector of SXtime Zit flattened.
  Z.long <- matrix(NA, n*times, G)
  Z.subject <- paste("S", rep(1:n, each = times), ".", rep(1:times, n), sep = "")
  Z.group <- factor(1:G)
  colnames(Z.long) <- Z.group
  rownames(Z.long) <- Z.subject

  if(is.na(true.val[1])){

    for(i in 1:n){
      for(tt in 1:times){
        current <- times*(i-1) + tt
        z.factor <- factor(Zit[turns, i, tt], levels = 1:G)
        Z.long[current,] <- table(z.factor)/length(turns)
      }
    }
    Z.long <- as.data.frame(Z.long)
    Z.long.data <- rbind(rep(NA, G))
    Z.long.subject <- c()
    Z.long$subject <- Z.subject
    # for(j in G:1){Z.long <- Z.long[order(Z.long[,j], decreasing = TRUE),]}
    Z.order <- apply(Z.long[,1:G], 1, which.max)
    #
    for(k1 in 1:G){
      Z.mat.current <- as.matrix(Z.long[Z.order == k1,1:G])
      Z.subject.current <- Z.subject[Z.order == k1]
      for(k2 in G:1){
        if(k2 == k1){next}
        Z.mat.current <- Z.mat.current[order(Z.mat.current[,k2], decreasing = TRUE),]
        Z.subject.current <- Z.subject.current[order(Z.mat.current[,k2], decreasing = TRUE)]
      }
      Z.mat.current <- Z.mat.current[order(Z.mat.current[,k1], decreasing = TRUE),]
      Z.subject.current <- Z.subject.current[order(Z.mat.current[,k1], decreasing = TRUE)]
      Z.long.data <- rbind(Z.long.data, Z.mat.current)
      Z.long.subject <- c(Z.long.subject, Z.subject.current)
    }
    Z.long.data <- Z.long.data[-1,]
    Z.long[,1:G] <- Z.long.data
    Z.long$subject <- Z.long.subject


    Z.long <- Z.long %>% gather(Subgroup, Probability, -c(subject))
    Z.long$subject <- factor(Z.long$subject, levels=(Z.long$subject)[(n*times):1])

    p <- ggplot2::ggplot(Z.long, aes(x = Subgroup, y = subject, fill = Probability)) +
      ggplot2::labs(x = group, y = "Observations") +
      ggplot2::scale_fill_gradient(name="Assignment Probability", low = "gray80", high = "black") +
      ggplot2::geom_tile() +
      ggplot2::theme(axis.ticks.y = element_blank(), axis.text.y = element_blank()) +
      ggplot2::ggtitle(maint)
  }

  if(!is.na(true.val)[1]){

    for(i in 1:n){
      for(tt in 1:times){
        current <- times*(i-1) + tt
        z.factor <- factor(Zit[turns, i, tt], levels = 1:G)
        Z.long[current,] <- table(z.factor)/length(turns)
      }
    }
    Z.long <- Z.long[order(c(t(true.val))),]
    Z.long <- as.data.frame(Z.long)
    Z.long$subject <- Z.subject[order(c(t(true.val)))]

    group.original.long <- c(t(true.val))
    start.point<-c(1,cumsum(table(group.original.long)) + 1)[-(G+1)]
    end.point <- cumsum(table(group.original.long))
    for(j in 1:G){
      correct.probs <- Z.long[seq(start.point[j], end.point[j]),j]
      Z.long[seq(start.point[j], end.point[j]),] <- Z.long[seq(start.point[j], end.point[j])[order(correct.probs, decreasing = TRUE)],]
    }
    Z.long <- Z.long %>% gather(Subgroup, Probability, -c(subject))
    Z.long$subject <- factor(Z.long$subject, levels=(Z.long$subject)[(n*times):1])
    Z.line <- data.frame(x = c(G, 0) + 0.5, y = rep(n*times - end.point, each = 2) + 0.5)

    p <- ggplot2::ggplot(Z.long) +
      ggplot2::scale_fill_gradient(name = "Assignment Probability", low = "gray80", high = "black") +
      ggplot2::geom_tile(aes(x = Subgroup, y = subject, fill = Probability)) +
      ggplot2::labs(x = group, y = "Observations", ) +
      ggplot2::theme(axis.ticks.y = element_blank(), axis.text.y = element_blank()) +
      ggplot2::ggtitle(maint) +
      ggplot2::geom_line(data = Z.line, aes(x = x, y = y, group = y), color = "blue")
  }

  if(add.fig){
    # grDevices::pdf(paste0("Zit_heatmap_g",G,"l",L,"s",S,"times",times,".pdf"))
    # print(p)
    # grDevices::dev.off()
    ggplot2::ggsave(paste0("Zit_heatmap_g",G,"l",L,"s",S,"times",times,".pdf"), plot = p, width = 7, height = 7)

    # ggplot2::ggsave(paste0("Zit_heatmap_g",G,"l",L,"s",S,"times",times,".eps"), plot = p, width = 7, height = 5)
  }else{
    (p)
  }
}

