#' @title Heatmap of regressor coefficient to transition probability
#' @description  It returns a heatmap of regressor coefficient to transition probability, Beta.
#'
#' @param Gibbs  MCMC sample simulated from \code{BDCFM_R} or \code{BDCFM_cpp} function
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in period.
#' @param permutation relabeling of cluster assignment
#' @param true.val True values of factor loadings. If not available, NA.
#' @param intercept Boolean valued indicator of intercept
#' @param add.fig output the figure as pdf
#'
#' @importFrom grDevices dev.off pdf
#'
#' @return  Heatmap of regressor coefficient to transition probability, Beta
#' @export
#'
ggplot_beta.heatmap <- function(Gibbs, burnin = NA, permutation = NA, true.val=NA, intercept=T, add.fig = FALSE){

  if(is.na(burnin)){burnin <- round(dim(Gibbs$beta.lj)[1] / 10)}

  G <- dim(Gibbs$beta.lj)[2]
  L <- dim(Gibbs$B)[3]
  n.regs <- dim(Gibbs$beta.lj)[4]
  S <- dim(Gibbs$Zit)[2]
  times <- dim(Gibbs$Zit)[3]
  n.iter <- dim(Gibbs$B)[1]

  if(any(is.na(permutation))){permutation <- 1:G}
  turns <- seq(burnin + 1, n.iter)

  transition_matrix <- array(Gibbs$beta.lj[turns,permutation,permutation[1:(G-1)],], dim=c(length(turns),G, G-1, n.regs))

  if(!is.na(true.val[1])){
    group <- paste("Cluster")
  }else{
    group <- paste("Subgroup")
  }

  if(intercept){
    r.level <- 0:(n.regs - 1)
  }else{
    r.level <- 1:(n.regs)
  }
  # plot.row <- 1
  # # if(any(!is.na(true.val))){plot.row <- 4}
  # layout.dim <- c(plot.row,1)
  # layout.mat <- matrix(1:((layout.dim[1])*(layout.dim[2])), nrow = (layout.dim[1]), ncol = layout.dim[2], byrow = TRUE)

  jamacol <- c("#374E55FF", "#DF8F44FF", "#00A1D5FF", "#B24745FF", "#79AF97FF", "#6A6599FF", "#80796BFF")

  reg <- c()
  plot_list <- list()
  for(r in 1:(n.regs)){
    # Posterior means
    postmean.beta <- vector(mode = "numeric", length = G*(G-1))
    # lb of credible interval of 95%
    cilower.beta <- vector(mode = "numeric", length = G*(G-1))
    # ub of credible interval of 95%
    ciupper.beta <- vector(mode = "numeric", length = G*(G-1))
    from <- vector(mode="numeric", length = G*(G-1))
    to <- vector(mode="numeric", length = G*(G-1))
    list_name <- paste0("plots_", r)

    i=1
    trueval <- rep(NA, length = G*(G-1))
    for(l in 1:G){
      for(j in 1:(G-1)){
        postmean.beta[i] <- mean(transition_matrix[,l,j,r])
        # cilower.beta[i] <- quantile(transition_matrix[,l,j,r], 0.025)
        # ciupper.beta[i] <- quantile(transition_matrix[,l,j,r], 0.975)
        if(any(!is.na(true.val))){trueval[i] <- true.val[l,j,r]}
        from[i] <- l
        to[i] <- j
        reg[i] <- r
        i <- i+1
      }
    }
    df <- data.frame(fromG=from, toG=to, true=trueval, postmean=postmean.beta, lb=cilower.beta, ub=ciupper.beta)


    # Create a Heatmap using ggplot2
    p <- ggplot2::ggplot(df, aes(to, from, fill = postmean)) +
      ggplot2::geom_tile() +
      ggplot2::scale_fill_gradient2(low = jamacol[7],mid="white",high = jamacol[1],midpoint=0) +
      ggplot2::scale_y_reverse() +  # Reverse the y-axis
      ggplot2::labs(title = paste0(group, " Transition Coefficient ", r.level[r]),
                    x = paste0("To ",group), y = paste0("From ",group),
                    fill = "Posterior Mean")

    # Add plot to the list
    plot_list[[paste0("plot_", r)]] <- p

  }

  if(add.fig){

    # pdf(paste0("Beta_heatmap_g",G,"l",L,"s",S,"times",times,".pdf"))

    # for(r in 1:n.regs){
    #   arranged_plots[[r]] <- gridExtra::grid.arrange(grobs= get(paste0("plots_",r)), layout_matrix = layout.mat)
    # }
    combined_grob <- Reduce(`/`, plot_list)

    # dev.off()
    ggplot2::ggsave(paste0("Beta_heatmap_g",G,"l",L,"s",S,"times",times,".pdf"),
                    plot = ggplotify::as.ggplot(combined_grob),
                    width = 7, height = 7)

  }else{
    # for(r in 1:n.regs){
    #   arranged_plots[[r]] <- gridExtra::grid.arrange(grobs= get(paste0("plots_",r)), layout_matrix = layout.mat)
    # }
    return(Reduce(`/`, plot_list))
  }
}
