#' @title Trace plot of regressor coefficient to transition probability
#' @description  It returns a trace plot of regressor coefficient to transition probability, Beta.
#'
#' @param Gibbs  MCMC sample simulated from \code{BDCFM_R} or \code{BDCFM_cpp} function
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in period.
#' @param permutation relabeling of cluster assignment.
#' @param true.val  True values of factor loadings. If not available, NA.
#' @param add.fig output the figure as pdf
#'
#' @importFrom grDevices dev.off pdf
#'
#' @return  Trace plot of regressor coefficient to transition probability, Beta
#' @export
#'
ggplot_beta.trace <- function(Gibbs, burnin = NA, permutation = NA, true.val = NA, add.fig = FALSE){

  if(is.na(burnin)){burnin <- 0}
  n.iter <- dim(Gibbs$beta.lj)[1]
  turns <- seq(burnin + 1, n.iter)
  G <- dim(Gibbs$beta.lj)[2]
  G1 <- dim(Gibbs$beta.lj)[3]
  n_regs <- dim(Gibbs$beta.lj)[4]
  S <- dim(Gibbs$Zit)[2]
  L <- dim(Gibbs$B)[3]
  times <- dim(Gibbs$Zit)[3]

  if(any(is.na(permutation))){permutation <- 1:G}

  jamacolalpha <- ggsci::pal_jama("default")(n_regs)

  df <- expand.grid(turn = turns, G = 1:G, G1 = 1:G1, n_regs = 1:n_regs)
  df$value <- as.vector(Gibbs$beta.lj)

  # You can directly proceed to filtering and plotting:
  plots <- list()
  for(g in 1:G) {
    for(g1 in 1:G1) {
      subset_df <- df %>% dplyr::filter(G == g & G1 == g1)

      p <- ggplot2::ggplot(subset_df, aes(x = turn, y = value, group = n_regs, color = as.factor(n_regs))) +
        ggplot2::geom_line() +
        ggplot2::scale_color_manual(values = jamacolalpha) +  # Apply colors
        ggplot2::labs(title = paste("Trace Plots for G =", g, "and G1 =", g1),
             x = "Turn", y = "Value") +
        ggplot2::theme(legend.title = element_blank())

      plots[[paste("G", g, "G1", g1)]] <- p
    }
  }
  if(add.fig){
    # pdf(paste0("beta_trace_g",G,"l",L,"s",S,"times",times,".pdf"))
    # Combine and display the plots
    plot <- gridExtra::arrangeGrob(grobs = plots, ncol = G1)
    # grid::grid.draw(plot)
    # dev.off()


    ggplot2::ggsave(paste0("beta_trace_g",G,"l",L,"s",S,"times",times,".pdf"),
                    plot = grid::grid.draw(plot),
                    width = 7, height = 7)
  }else{
    # Combine and display the plots
    plot <- gridExtra::arrangeGrob(grobs = plots, ncol = G1)
  }
  return(grid::grid.draw(plot))
}
