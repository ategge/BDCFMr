#' @title  Density plot of regressor coefficient to transition probability
#' @description  It returns a density plot of regressor coefficient to transition probability, Beta. The dashed lines are the true value.
#'
#' @param Gibbs  MCMC sample simulated from \code{BDCFM_R} or \code{BDCFM_cpp} function
#' @param true.val True values of factor loadings. If not available, NA.
#' @param permutation relabeling of cluster assignment
#' @param add.legend Boolean value variable to determine whether to add legend to the plot.
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in period.
#' @param add.fig output the figure as pdf
#'
#' @importFrom grDevices dev.off pdf
#'
#' @return  Density plot of regressor coefficient to transition probability, Beta
#' @export
#'
ggplot_beta.density<-function(Gibbs, true.val=NA, permutation=NA, add.legend = FALSE, burnin = NA, add.fig = FALSE){

  n.iter <- dim(Gibbs$beta.lj)[1]
  G <- dim(Gibbs$beta.lj)[2]
  G1 <- dim(Gibbs$beta.lj)[3]
  n_regs <- dim(Gibbs$beta.lj)[4]
  S <- dim(Gibbs$Zit)[2]
  L <- dim(Gibbs$B)[3]
  times <- dim(Gibbs$Zit)[3]
  # jamacolalpha <- pal_jama("default")(G)

  if(is.na(permutation[1])){permutation=1:G}
  if(is.na(burnin)){burnin <- round(n.iter / 10)}
  turns <- seq(burnin + 1, n.iter)

  sim.beta <- Gibbs$beta.lj[turns,permutation,permutation[1:(G-1)],]

  layout.dim <- c(n_regs,G1)
  countOrder <- c("First", "Second", "Third", "Fourth", "Fifth" ,"Sixth", "Seventh")
  jamacol <- c("#374E55FF", "#DF8F44FF", "#00A1D5FF", "#B24745FF", "#79AF97FF", "#6A6599FF", "#80796BFF")


  Density <- NULL
  groupchange <- rep(1:G, each = length(turns))
  if(add.legend){
    layout.mat <- matrix(1:(round((prod(layout.dim)+1)/2)*2), nrow = round((prod(layout.dim)+1)/2), ncol = 2, byrow = TRUE)
  }else{
    layout.mat <- matrix(1:prod(layout.dim), nrow = round(prod(layout.dim)/2), ncol = 2, byrow = TRUE)
  }

  plots <- list()
  i=1
  for(reg in 1:n_regs){
    for(g1 in 1:G1){

      prob.all <- c()
      maint <- paste(countOrder[i], "")
      for(j in 1:G){
        prob.all <- c(prob.all,sim.beta[,,,reg])
      }
      coef.den <- as.data.frame(cbind(prob.all, groupchange))
      coef.den$groupchange <- as.factor(coef.den$groupchange)
      min_prob <- min(prob.all, na.rm = TRUE)  # Calculate the minimum value of mu, ignoring NA values
      x_min <- min_prob - 0.5  # Subtract 0.2 for buffer
      max_prob <- max(prob.all, na.rm = TRUE)  # Calculate the minimum value of mu, ignoring NA values
      x_max <- max_prob + 0.5  # Subtract 0.2 for buffer
      plots[[i]] <- ggplot2::ggplot(coef.den, aes(x=prob.all, color=groupchange)) +
        ggplot2::geom_density(adjust=4) +
        ggplot2::geom_hline(color = "darkgray", yintercept = 0) +
        ggplot2::xlim(x_min, x_max) +
        ggplot2::labs(title = "",tag = paste("(", LETTERS[i], ")", sep = ""))
      if(reg == 1){
        plots[[i]] <- plots[[i]] +
          ggplot2::xlab(paste0("Intercept coef to G", g1))
      }else{
        plots[[i]] <- plots[[i]] +
          ggplot2::xlab(paste0("Regressor coef to G", g1))
      }
      plots[[i]] <- plots[[i]] +
        ggsci::scale_color_jama() +
        ggplot2::theme(legend.position = "none", axis.title.x = element_text(size=14), axis.title.y = element_blank())
      if(!is.na(true.val[1])){
        plots[[i]] <- plots[[i]] +
          ggplot2::geom_vline(xintercept = true.val[,g1,reg], color = jamacol[1:G], linetype = "longdash")
      }

      i = i + 1
    }
  }
  if(add.legend){
    levels(coef.den$groupchange) <- paste("Group", 1:G)
    colnames(coef.den)[2] <- "Density"
    coef.plot.legend <- ggplot2::ggplot(coef.den, aes(x=prob.all, fill=Density)) + ggplot2::geom_density() + ggsci::scale_fill_jama()
    plots[[i]] <- ggpubr::as_ggplot(ggpubr::get_legend(coef.plot.legend))
  }

  if(add.fig){
    # pdf(paste0("beta_density_g",G,"l",L,"s",S,"times",times,".pdf"))
    # grid.arrange(grobs = plots, layout_matrix = layout.mat)
    # dev.off()

    ggplot2::ggsave(paste0("beta_density_g",G,"l",L,"s",S,"times",times,".pdf"),
                    plot = gridExtra::grid.arrange(grobs = plots, layout_matrix = layout.mat),
                    width = 7, height = 7)
  }else{
    gridExtra::grid.arrange(grobs = plots, layout_matrix = layout.mat)
  }

}
