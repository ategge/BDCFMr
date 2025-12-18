#' @title  Credible interval plot for posterior of probability
#' @description  It returns a credible interval plot of cluster assignment probability, p. The lines are 95% intervals, while the circles are posterior mean. If applicable, the true values are plotted in red dashed line.
#'
#' @param Gibbs  MCMC sample simulated from \code{BCFMR} or \code{BCFMcpp} function
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in period.
#' @param permutation  Permutation order vector, if applicable
#' @param true.val  True values of observational error variance. If not available, NA.
#' @param var.names  Names of the variables. Default is NA.
#' @param add.fig  Boolean value to indicate if pdf of the plot should be generated or not. add.fig is FALSE by default.
#'
#' @importFrom grDevices dev.off pdf
#' @importFrom ggplot2 element_text
#' @return  A credible interval plot of sigma squared
#' @export

ggplot_sigma2.CI <- function(Gibbs, burnin = NA, permutation = NA, true.val = NA, var.names = NA, add.fig = FALSE) {

  Variance <- NULL

  n.iter <- dim(Gibbs$sigma2)[1]
  r <- dim(Gibbs$sigma2)[2]
  S <- dim(Gibbs$Zit)[2]
  L <- dim(Gibbs$B)[3]
  times <- dim(Gibbs$Zit)[3]

  if (is.na(burnin)) {
    burnin <- round(n.iter / 10)
  }

  turns <- seq(burnin + 1, n.iter)
  repermute <- 1:r

  if (!is.na(permutation[1])) {
    repermute <- order(permutation)
    var.names <- var.names[repermute]
  }

  sigma2.CI <- matrix(NA, r, 3)
  sigma2.CI[, 1] <- apply(Gibbs$sigma2[turns, repermute], 2, quantile, 0.025)
  sigma2.CI[, 2] <- apply(Gibbs$sigma2[turns, repermute], 2, mean)
  sigma2.CI[, 3] <- apply(Gibbs$sigma2[turns, repermute], 2, quantile, 0.975)

  sigma2.CI <- as.data.frame(sigma2.CI)
  colnames(sigma2.CI) <- c("Lower", "Mean", "Upper")

  if (all(is.na(var.names))) {
    sigma2.CI$Variance <- factor(paste("v", 1:r, sep = ""), paste("v", 1:r, sep = "")) # Adjust the variable name order
  } else {
    sigma2.CI$Variance <- var.names
  }

  # Create the plot
  sigma2plot <- ggplot2::ggplot(data = sigma2.CI, aes(x = Variance, y = Mean)) +
    ggplot2::geom_point() +  # Posterior means
    ggplot2::ylim(min(sigma2.CI$Lower), max(sigma2.CI$Upper)) +
    ggplot2::labs(x = ifelse(all(is.na(var.names)), "Variables", "Variables"),
         y = "Uniquenesses") +
    ggplot2::theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10))+
    ggplot2::scale_x_discrete(labels = function(x) sapply(x, function(y) paste(strwrap(y, width=10), collapse="\n")))

  # Adding segments
  if (all(is.na(true.val))) {
    sigma2plot <- sigma2plot +
      ggplot2::geom_segment(data = sigma2.CI, aes(x = Variance, y = Lower, xend = Variance, yend = Upper))
  } else if (all(!is.na(true.val))) {
    sigma2plot <- sigma2plot +
      ggplot2::geom_segment(data = sigma2.CI, aes(x = Variance, y = Lower, xend = Variance, yend = Upper)) +
      ggplot2::geom_hline(yintercept = true.val, linetype = "dashed", color = "red")
  }

  # Save to PDF if requested
  if (add.fig) {
    # grDevices::pdf(paste0("sigma2_CI_g", G, "l", L, "s", S, "times", times, ".pdf"))
    # print(sigma2plot)
    # grDevices::dev.off()

    ggplot2::ggsave(paste0("sigma2_CI_g", G, "l", L, "s", S, "times", times, ".pdf"), plot = sigma2plot, width = 7, height = 7)
  }

  return(sigma2plot)

}
