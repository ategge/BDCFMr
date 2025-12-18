#' @title  The density plot of the diagonal of group covariance, Omega, with ggplot2
#' @description  It returns multiple plots of the diagonal of group covariance, Omega using ggplot2 and gridExtra. It returns the result by each factor, different colors representing different groups
#'
#' @param Gibbs  Gibbs sample from BDCFM
#' @param group.select  Group to plot. If not specified, the first group will be used.
#' @param true.val  True values of Omega, if applicable.
#' @param maint  Title of the plot
#' @param burnin  Number of burn-in period. If not specified, the first tenths is used as burn-in.
#' @param add.fig output the figure as pdf
#'
#' @importFrom ggplot2 aes geom_density labs theme_minimal scale_color_manual theme element_blank geom_vline
#' @importFrom gridExtra grid.arrange
#' @importFrom grDevices dev.off pdf
#'
#' @return  A plot of diagonal of diagonal of group covariance, Omega
#' @export

ggplot_Omega.density <- function(Gibbs, group.select = 1, true.val = NA, maint = "", burnin = NA, add.fig = FALSE){
  n.iter <- dim(Gibbs$Omega)[1]
  G <- dim(Gibbs$Omega)[2]
  k <- dim(Gibbs$Omega)[3]
  S <- dim(Gibbs$Zit)[2]
  times <- dim(Gibbs$Zit)[3]

  if(is.na(burnin)){burnin <- round(n.iter / 10)}
  turns <- seq(burnin + 1, n.iter)
  countOrder <- c("First", "Second", "Third", "Fourth", "Fifth" ,"Sixth", "Seventh")
  colblock <- c("#374E55FF", "#DF8F44FF", "#00A1D5FF", "#B24745FF", "#79AF97FF", "#6A6599FF", "#80796BFF")[1:k]

  Density <- Group <- NULL

  Omega.diag.density <- rep(NA, length(turns) * k)
  for(j in 1:k){Omega.diag.density[(turns + (j-1)*length(turns) - burnin)] <- Gibbs$Omega[turns,group.select,j,j]}
  Omega.diag.density <- as.data.frame(cbind(rep(1:k, each = length(turns)), Omega.diag.density))
  colnames(Omega.diag.density) <- c("Group", "Density")
  Omega.diag.density$Group <- as.factor(Omega.diag.density$Group)
  min_omega <- min(Omega.diag.density$Density, na.rm = TRUE)  # Calculate the minimum value of mu, ignoring NA values
  x_min <- min_omega - 0.5  # Subtract 0.2 for buffer
  max_omega <- max(Omega.diag.density$Density, na.rm = TRUE)  # Calculate the minimum value of mu, ignoring NA values
  x_max <- max_omega + 0.5 # Subtract 0.2 for buffer
  p1 <- ggplot2::ggplot(Omega.diag.density, aes(x=Density, color=Group)) +
    ggplot2::geom_density(adjust=4) +
    ggplot2::geom_hline(color = "darkgray", yintercept = 0) +
    ggplot2::xlim(x_min, x_max) +
    ggplot2::xlab(paste0("Omega")) +
    ggplot2::scale_color_manual(values = colblock) +
    ggplot2::theme(legend.position = "none", axis.title.y = element_blank())
  if(!is.na(true.val[1])){
    p1 <- p1 + ggplot2::geom_vline(xintercept = diag(true.val[group.select,,]), color = colblock[1:k], linetype = "longdash")
  }

  # if(k == 3){
    # Omega.offdiag.density <- rep(NA, length(turns) * k)
    # offdiag.mat <- cbind(c(1,1,2),c(2,3,3))
    # for(j in 1:k){
    #   Omega.offdiag.density[(turns + (j-1)*length(turns) - burnin)] <-
    #   Gibbs$Omega[turns,group.select,offdiag.mat[j,1],offdiag.mat[j,2]]}
    # Omega.offdiag.density <- as.data.frame(cbind(rep(1:k, each = length(turns)), Omega.offdiag.density))
    # colnames(Omega.offdiag.density) <- c("Group", "Density")
    # Omega.offdiag.density$Group <- as.factor(Omega.offdiag.density$Group)
    # min_omega <- min(Omega.offdiag.density$Density, na.rm = TRUE)  # Calculate the minimum value of mu, ignoring NA values
    # x_min <- min_omega - 0.5  # Subtract 0.2 for buffer
    # max_omega <- max(Omega.offdiag.density$Density, na.rm = TRUE)  # Calculate the minimum value of mu, ignoring NA values
    # x_max <- max_omega + 0.5 # Subtract 0.2 for buffer
    # p2 <- ggplot2::ggplot(Omega.offdiag.density, aes(x=Density, color=Group)) +
    #   ggplot2::geom_density(adjust=4) +
    #   ggplot2::geom_hline(color = "darkgray", yintercept = 0) +
    #   ggplot2::xlim(x_min, x_max) +
    #   ggplot2::labs(title = maint, xlab = "Omega", tag = "(B)") +
    #   ggplot2::theme_minimal() +
    #   ggplot2::scale_color_manual(values = colblock) +
    #   ggplot2::theme(legend.position = "none", axis.title.x = element_blank(), axis.title.y = element_blank())
    # if(!is.na(true.val[1])){
    #   for(j in 1:k){p2 <- p2 + ggplot2::geom_vline(xintercept = true.val[group.select,offdiag.mat[j,1], offdiag.mat[j,2]], color = colblock[j], linetype = "longdash")}
    # }
  # }
  if(add.fig){
    # grDevices::pdf(paste0("Omega_density_g",G,"l",L,"s",S,"times",times,".pdf"))
    # gridExtra::grid.arrange(p1, ncol = 1)
    # # if(k==3){gridExtra::grid.arrange(p1,p2, ncol =2)}
    # grDevices::dev.off()

    ggplot2::ggsave(paste0("Omega_density_g",G,"l",L,"s",S,"times",times,".pdf"), plot = gridExtra::grid.arrange(p1, ncol = 1), width = 7, height = 7)
  }else{
    gridExtra::grid.arrange(p1, ncol = 1)
    # if(k==3){gridExtra::grid.arrange(p1,p2, ncol =2)}
  }

}
