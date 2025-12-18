#' @title  Trace plot of initial probabilities parameter
#' @description  It returns a trace plot of probabilities parameter after burn-in. Different colors represent different groups.
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function.
#' @param maint  Title of the plot
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#' @param add.fig output the figure as pdf
#'
#' @importFrom grDevices dev.off pdf
#'
#' @return  A trace plot of initial probability
#' @export

ggplot_init.prob.trace <- function(Gibbs, maint = "", burnin = NA, add.fig = FALSE){
  if(is.na(burnin)){burnin <- round(dim(Gibbs$init.prob)[1] / 10)}
  n.iter <- dim(Gibbs$init.prob)[1]
  turns <- seq(burnin + 1, n.iter)
  G <- dim(Gibbs$mu)[2]
  S <- dim(Gibbs$Zit)[2]
  k <- dim(Gibbs$B)[3]
  times <- dim(Gibbs$Zit)[3]

  jamacol <- c("#374E55FF", "#DF8F44FF", "#00A1D5FF", "#B24745FF", "#79AF97FF", "#6A6599FF", "#80796BFF")

  # Prepare the data for ggplot
  plot_data <- data.frame(
    Iteration = rep(turns, times = dim(Gibbs$init.prob)[2]),
    Probability = as.vector(Gibbs$init.prob[turns, ]),
    Group = rep(1:dim(Gibbs$init.prob)[2], each = length(turns))
  )

  # Create the ggplot
  p <- ggplot2::ggplot(plot_data, aes(x = Iteration, y = Probability, color = factor(Group))) +
    ggplot2::geom_line() +
    ggplot2::scale_color_manual(values = jamacol) +
    ggplot2::labs(
      title = maint,
      x = "Number of iterations",
      y = "Initial Probability",
      color = "Group"
    ) +
    ggplot2::ylim(0, 1)


  if(add.fig){
    # grDevices::pdf(paste0("init.prob_trace_g",G,"l",L,"s",S,"times",times,".pdf"))
    # print(p)
    # grDevices::dev.off()
    ggplot2::ggsave(paste0("init.prob_trace_g",G,"l",L,"s",S,"times",times,".pdf"),
                    plot = p,
                    width = 7, height = 7)
  }else{
    # plot(Gibbs$init.prob[turns,1], col = jamacol[1], type = "l", ylim = c(0,1), xlab = "Number of iterations", ylab = "Initial Probability",
    #      main = maint)
    # if(dim(Gibbs$init.prob)[2] > 1){
    #   for(j in seq(2,dim(Gibbs$init.prob)[2])){
    #     lines(Gibbs$init.prob[turns,j], type = "l", col = jamacol[j])
    #   }
    # }
    # Print the plot
    return(p)
  }
}
