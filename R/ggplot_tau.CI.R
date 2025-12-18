#' @title A credible interval plot of posterior of factor loadings covariance, tau
#' @description  It returns a credible interval plot of factor loadings covariance, tau. The lines are 95% intervals, while the circles are posterior mean.
#'
#' @param Gibbs  Gibbs sample from \code{BCFM} function
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in period.
#' @param true.val  True values of the taus
#' @param main.bool  Return main title
#' @param add.fig output the figure as pdf
#'
#' @importFrom grDevices dev.off pdf rgb
#'
#' @return  A credible interval plot of tau
#' @export

ggplot_tau.CI <- function(Gibbs, burnin = NA, true.val = NA, main.bool = TRUE, add.fig = FALSE){
  if(is.null(Gibbs$tau2)){Gibbs$tau2 <- Gibbs$tau}
  n.iter <- dim(Gibbs$tau2)[1]
  G <- dim(Gibbs$mu)[2]
  L <- dim(Gibbs$B)[3]
  S <- dim(Gibbs$Zit)[2]
  times <- dim(Gibbs$Zit)[3]

  n.factors <- dim(Gibbs$tau2)[2]
  if(is.na(burnin)){burnin <- round(n.iter / 10)}
  turns <- seq(burnin + 1, n.iter)

  tau2.CI <- matrix(NA, 3, n.factors)
  tau2.CI[1,] <- apply(Gibbs$tau2[turns,], 2, quantile, 0.025)
  tau2.CI[2,] <- apply(Gibbs$tau2[turns,], 2, mean)
  tau2.CI[3,] <- apply(Gibbs$tau2[turns,], 2, quantile, 0.975)

  yrange <- c(min(tau2.CI[1,]), max(tau2.CI[3,]))
  if(main.bool){maint = expression(paste(tau, " Confidence Interval"))}
  if(!main.bool){maint = ""}
  # Prepare data for ggplot
  data <- data.frame(
    Variables = 1:n.factors,
    Mean = tau2.CI[2, ],
    Lower = tau2.CI[1, ],
    Upper = tau2.CI[3, ]
  )

  # Check if true.val exists
  if (!is.na(true.val[1])) {
    true.val.data <- data.frame(
      Variables = 1:n.factors,
      TrueVal = true.val
    )
  }

  p <- ggplot2::ggplot(data, aes(x = Variables, y = Mean)) +
    ggplot2::geom_point(size = 3) + # Plot mean points
    ggplot2::geom_segment(aes(x = Variables, xend = Variables, y = Lower, yend = Upper)) + # Error bars
    ggplot2::labs(title = maint, x = "Variables", y = "") +
    ggplot2::ylim(yrange)

  # Add true values if available
  if (!is.na(true.val[1])) {
    p <- p +
      ggplot2::geom_point(data = true.val.data, aes(x = Variables, y = TrueVal),
                 shape = 17, size = 4, color = rgb(0, 0, 1, 0.5))
  }

  if(add.fig){
    # grDevices::pdf(paste0("tau_CI_g",G,"l",L,"s",S,"times",times,".pdf"))
    # # plot(tau2.CI[2,], main = maint, pch = 19, ylim = yrange, xlab = "Variables", ylab = "")
    # # for(i in 1:n.factors){lines(rep(i,2), c(tau2.CI[1,i], tau2.CI[3,i]))}
    # # if(!is.na(true.val[1])){points(1:n.factors, true.val, pch = 17, cex = 1.2, col = rgb(0,0,1,0.5))}
    # print(p)
    # grDevices::dev.off()

    ggplot2::ggsave(paste0("tau_CI_g",G,"l",L,"s",S,"times",times,".pdf"), plot = p, width = 7, height = 7)
  }else{
    # plot(tau2.CI[2,], main = maint, pch = 19, ylim = yrange, xlab = "Variables", ylab = "")
    # for(i in 1:n.factors){lines(rep(i,2), c(tau2.CI[1,i], tau2.CI[3,i]))}
    # if(!is.na(true.val[1])){points(1:n.factors, true.val, pch = 17, cex = 1.2, col = rgb(0,0,1,0.5))}
    return(p)
  }

}
