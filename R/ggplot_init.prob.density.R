#' @title  Posterior density plot of initial probabilities parameter
#' @description It returns a density plot of initial probabilities at time 1.
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param true.val  Table of true group assignments, if applicable
#' @param permutation  relabeling of cluster assignment
#' @param add.legend Add legend to the plot or not.
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#' @param add.fig output the figure as pdf
#'
#' @importFrom grDevices dev.off pdf
#' @importFrom ggplot2 element_text
#' @return  Posterior density plot of intial probabilities at time 1.
#' @export
#'
ggplot_init.prob.density <- function(Gibbs, true.val=NA, permutation=NA, add.legend = FALSE, burnin = NA, add.fig = FALSE){

  n.iter <- dim(Gibbs$init.prob)[1]
  G <- dim(Gibbs$init.prob)[2]
  S <- dim(Gibbs$Zit)[2]
  L <- dim(Gibbs$B)[3]
  times <- dim(Gibbs$Zit)[3]

  if(is.na(permutation[1])){permutation=1:G}
  if(is.na(burnin)){burnin <- round(n.iter / 10)}
  layout.dim <- c(1,1)
  countOrder <- c("First", "Second", "Third", "Fourth", "Fifth" ,"Sixth", "Seventh")
  jamacol <- c("#374E55FF", "#DF8F44FF", "#00A1D5FF", "#B24745FF", "#79AF97FF", "#6A6599FF", "#80796BFF")
  turns <- seq(burnin + 1, n.iter)

  Density <- NULL
  probgroup <- rep(1:G, each = length(turns))

  if(add.legend){
    layout.mat <- matrix(1:((layout.dim[1]+1)*(layout.dim[2])), nrow = (layout.dim[1]+1), ncol = layout.dim[2], byrow = TRUE)
  }else{
    layout.mat <- matrix(1:prod(layout.dim), nrow = layout.dim[1], ncol = layout.dim[2], byrow = TRUE)
  }
  # plots <- list()

  prob.all <- c()
  # maint <- paste(countOrder[i], "")
  for(j in 1:G){
    prob.all <- c(prob.all,Gibbs$init.prob[turns,permutation[j]])
  }
  min_prob <- min(prob.all, na.rm = TRUE)  # Calculate the minimum value of mu, ignoring NA values
  x_min <- min_prob - 0.5  # Subtract 0.2 for buffer
  max_prob <- max(prob.all, na.rm = TRUE)  # Calculate the minimum value of mu, ignoring NA values
  x_max <- max_prob + 0.5 # Subtract 0.2 for buffer
  prob.den <- as.data.frame(cbind(prob.all, probgroup))
  prob.den$probgroup<- as.factor(prob.den$probgroup)
  plots <- ggplot2::ggplot(prob.den, aes(x=prob.all, color=probgroup)) +
    ggplot2::geom_density(adjust=4) +
    ggplot2::geom_hline(color = "darkgray", yintercept = 0) +
    ggplot2::xlim(x_min, x_max) +
    # ggplot2::labs(title = "",tag = paste("(", LETTERS[1], ")", sep = "")) +
    ggplot2::labs(x = paste0("Initial probability"), fill = probgroup) +
    ggsci::scale_color_jama() +
    ggplot2::theme(legend.position = "none", axis.title.x = element_text(size=14), axis.title.y = element_blank())
  if(!is.na(true.val[1])){
    plots <- plots + ggplot2::geom_vline(xintercept = true.val, color = jamacol[1:G], linetype = "longdash")
  }

  if(add.legend){
    if(!is.na(true.val[1])){
      legend.title <- "Clusters"
    }else{
      legend.title <- "Subgroups"
    }

    plots <- plots + ggplot2::scale_fill_manual(labels = 1:G) +
      ggplot2::theme(legend.position = "right")  +
      ggplot2::guides(color = ggplot2::guide_legend(
        title = legend.title,
        override.aes = list(
          fill = jamacol[1:G],    # your fill colors
          color = "black",        # add a black boundary
          size = 1,               # thickness of boundary
          shape = 22              # use a filled square shape
        )
      ))
  }
  # if(add.legend){
  #   if(!is.na(true.val[1])){
  #     levels(prob.den$probgroup) <- paste("Cluster", 1:G)
  #   }else{
  #     levels(prob.den$probgroup) <- paste("Subgroup", 1:G)
  #   }
  #   colnames(prob.den)[2] <- "Density"
  #   prob.plot.legend <- ggplot2::ggplot(prob.den, aes(x=prob.all, fill=Density)) + ggplot2::geom_density() + ggsci::scale_fill_jama()
  #   plots[[2]] <- ggpubr::as_ggplot(ggpubr::get_legend(prob.plot.legend))
  # }
  if(add.fig){
    # grDevices::pdf(paste0("init.prob_density_g",G,"l",L,"s",S,"times",times,".pdf"))
    # # gridExtra::grid.arrange(grobs = plots, layout_matrix = layout.mat)
    # print(plots)
    # grDevices::dev.off()
    #
    ggplot2::ggsave(paste0("init.prob_density_g",G,"l",L,"s",S,"times",times,".pdf"), plot = plots, width = 7, height = 7)
  }else{
    # gridExtra::grid.arrange(grobs = plots, layout_matrix = layout.mat)
    return(plots)
  }
}

