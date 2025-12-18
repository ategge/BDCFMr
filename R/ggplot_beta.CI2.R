#' @title credible interval of regressor coefficient that are for non-intercept to transition probability
#' @description  It returns a credible interval plot of regressor coefficient to transition probability, Beta. The lines are 95% intervals, while the circles are posterior mean.
#'
#' @param Gibbs  MCMC sample simulated from \code{BDCFM_R} or \code{BDCFM_cpp} function
#' @param true.val True values of factor loadings. If not available, NA.
#' @param permutation relabeling of cluster assignment
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in period.
#' @param print.prop Boolean valued variable to determine whether to return proportion of coverage.
#' @param add.legend Boolean value variable to determine whether to add legend to the plot.
#' @param add.fig output the figure as pdf
#'
#' @importFrom grDevices dev.off pdf
#' @import ggplot2
#'
#' @return  95% credible interval of regressor coefficient to transition probability, Beta
#' @export
#'
ggplot_beta.CI2 <- function(Gibbs, true.val=NA, permutation=NA, burnin=NA, print.prop = F, add.legend = FALSE, add.fig = FALSE){

  n.iter <- dim(Gibbs$beta.lj)[1]
  G <- dim(Gibbs$beta.lj)[2]
  S <- dim(Gibbs$Zit)[2]
  k <- dim(Gibbs$B)[3]
  times <- dim(Gibbs$Zit)[3]
  n.regs <- dim(Gibbs$beta.lj)[4]

  if(is.na(burnin)[1]){burnin <- round(n.iter / 10)}
  if(is.na(permutation)[1]){permutation=1:G}

  jamacol <- c("#374E55FF", "#DF8F44FF", "#00A1D5FF", "#B24745FF", "#79AF97FF", "#6A6599FF", "#80796BFF")
  turns <- seq(burnin + 1, n.iter)

  sim.beta <- array(Gibbs$beta.lj[turns,permutation,permutation[1:(G-1)],], dim=c(length(turns),G, G-1, n.regs))

  # Posterior means
  postmean.beta <- vector(mode = "numeric", length = G*(G-1)*(n.regs-1))
  # lb of credible interval of 95%
  cilower.beta <- vector(mode = "numeric", length = G*(G-1)*(n.regs-1))
  # ub of credible interval of 95%
  ciupper.beta <- vector(mode = "numeric", length = G*(G-1)*(n.regs-1))
  names <- vector(mode="character", length = G*(G-1)*(n.regs-1))

  trueval <- rep(NA, length = G*(G-1)*(n.regs-1))

  i <- 1

  for(r in 2:(n.regs)){
    for(l in 1:G){
      for(j in 1:(G-1)){
        postmean.beta[i] <- mean(sim.beta[,l,j,r])
        cilower.beta[i] <- quantile(sim.beta[,l,j,r], 0.025)
        ciupper.beta[i] <- quantile(sim.beta[,l,j,r], 0.975)
        names[i] <- paste(as.character(l),as.character(j),as.character(r-1))
        if(any(!is.na(true.val))){trueval[i] <- true.val[l,j,r]}
        i <- i+1
      }
    }
  }

  df <- data.frame(index=1:length(names), ljr=names, true=trueval, postmean=postmean.beta, lb=cilower.beta, ub=ciupper.beta)

  # Convert category to a factor for proper ordering on the plot
  df$ljr <- factor(df$ljr, levels = unique(df$ljr))
  df$index <- factor(df$index, levels = unique(df$index))

  if(any(!is.na(true.val))){
    tot <- (G*(G-1)*(n.regs))

    # Correct condition to strictly check if true value is outside the CI
    df$error_contains_true <- ifelse(df$lb <= df$true & df$ub >= df$true, TRUE, FALSE)

    # Calculate position for asterisks only for outliers (true value outside CI)
    df$asterisk_position <- ifelse(!df$error_contains_true, df$ub + 0.05 * (df$ub - df$lb), NA)

    # Create the plot
    p <- ggplot(df, aes(x = ljr, y = postmean)) +
      geom_point(size = 1, color = jamacol[1]) +
      geom_point(aes(y = true), shape = 17, color = jamacol[2]) +
      geom_errorbar(aes(ymin = lb, ymax = ub), width = 0.2, color = jamacol[1]) +
      # geom_text(data = subset(df, !is.na(asterisk_position)), aes(y = asterisk_position), label = "*", vjust = -0.01, color = "red") +
      labs(x = "Regressor", y = "Coefficient") +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 12))

    # Add the legend if `add.legend` is TRUE
    if(add.legend){
      p <- p +
        scale_color_manual(name = "", values = c(postmean = jamacol[1], true = jamacol[2]),
                           labels = c("posterior mean", "true value"))
    } else {
      p <- p + theme(legend.position = "none")
    }

    if(add.fig){
      pdf(paste0("beta_regressor_CI_g",G,"l",k,"s",S,"times",times,".pdf"), width = 6, height = 3)  # Set aspect ratio to 6x3
      print(p)
      dev.off()
    }

    if(print.prop){
      return(list(plots=p, error_fails_true=(tot-sum(df$error_contains_true))))
    }else{
      return(p)
    }


  } else {
    # Create the plot without true values
    p <- ggplot(df, aes(x = ljr, y = postmean)) +
      geom_point(size = 1, color = jamacol[1]) +
      geom_errorbar(aes(ymin = lb, ymax = ub), width = 0.2, color = jamacol[1]) +
      labs(x = "Regressor", y = "Coefficient") +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 12))

    # Add the legend if `add.legend` is TRUE
    if(add.legend){
      p <- p +
        scale_color_manual(name = "", values = c(postmean = jamacol[1]),
                           labels = c("posterior mean"))
    } else {
      p <- p + theme(legend.position = "none")
    }

    if(add.fig){
      pdf(paste0("beta_regressor_CI_g",G,"l",k,"s",S,"times",times,".pdf"), width = 6, height = 3)  # Set aspect ratio to 6x3
      print(p)
      dev.off()
    }

    return(p)
  }
}
