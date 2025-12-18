#' @title  A heatmap of group assignments, Z using ggplot2
#' @description A heatmap of group assignments, Z using ggplot2. It first sorts by the largest group with the most assigned.
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param true.val  Table of true group assignments, if applicable
#' @param permutation relabeling of cluster assignment
#' @param add.fig output the figure as pdf
#'
#' @importFrom tidyr "%>%" gather
#' @importFrom ggplot2 as_labeller
#' @return  Alluvial plot of subjects across timepoints
#' @export
ggplot_cluster.alluvial <- function(Gibbs, true.val=NA, permutation=NA, add.fig = F){

  G <- dim(Gibbs$mu)[2]
  times <- dim(Gibbs$Zit)[3]
  S <- dim(Gibbs$Zit)[2]

  if(is.na(permutation[1])){permutation=1:G}
  new_labels = 1:G
  mapping <- stats::setNames(new_labels, permutation)

  # source("~/bdfm/HMM/hmm-regr/getmode.R")
  sim.Z.mode <- matrix(NA, S, times)
  # run each time for BCFM and BDCFM:
  for(s in 1:S){
    for(t in 1:times){
      sim.Z.mode[s,t] <- getmode(Gibbs$Zit[,s,t])
    }
  }

  # Reshape the data into long format
  long_data <- reshape2::melt(sim.Z.mode, varnames = c("Subject", "Timepoint"), value.name = "Subgroup")
  long_data$Timepoint <- as.factor(long_data$Timepoint)
  # Ensure Subgroup is treated as a factor
  long_data$Subgroup <- as.factor(long_data$Subgroup)

  jamacol <- c("#374E55FF", "#DF8F44FF", "#00A1D5FF", "#B24745FF", "#79AF97FF", "#6A6599FF", "#80796BFF")

  if(!is.na(true.val[1])){
    group <- paste("Cluster")
    trueval <- mapping[as.character(true.val)]
  }else{
    group <- paste("Subgroup")
    trueval <-matrix(NA, S, times)
  }

  # Assuming `trueval` is a matrix of true subgroup assignments with the same dimensions as `sim.Z.mode`
  # Reshape trueval into long format
  true_long_data <- reshape2::melt(trueval, varnames = c("Subject", "Timepoint"), value.name = "true.subgroup")

  true_long_data$true.subgroup <- as.factor(true_long_data$true.subgroup)

  # Merge the long_data with the true_long_data on Subject and Timepoint
  long_data <- data.frame(Subject=long_data$Subject, Timepoint=long_data$Timepoint, Subgroup=long_data$Subgroup, Subgroup.true=true_long_data$true.subgroup)

  # Function to generate additional colors by modifying the alpha channel
  extend_jamacol <- function(base_colors, additional_colors_needed) {
    if (additional_colors_needed <= 0) {
      return(base_colors)  # Return base colors if no additional colors are needed
    }

    # Generate alpha values for new colors to increase transparency
    alpha_values <- seq(0.8, 0.1, length.out = additional_colors_needed)

    # Generate lightness adjustment values for new colors
    lightness_adjustments <- seq(0.1, 0.8, length.out = additional_colors_needed)

    # Create additional colors by applying the new alpha values and lightness adjustments
    additional_colors <- sapply(seq_len(additional_colors_needed), function(i) {
      base_color_index <- (i - 1) %% length(base_colors) + 1
      base_color <- base_colors[base_color_index]

      # Convert the base color to RGB and adjust its brightness (lightness)
      rgb_val <- grDevices::col2rgb(base_color) / 255
      adjusted_rgb <- pmin(pmax(rgb_val * lightness_adjustments[i], 0), 1)  # Ensure values stay within [0,1]

      # Create the new color with adjusted brightness and alpha value
      grDevices::rgb(adjusted_rgb[1], adjusted_rgb[2], adjusted_rgb[3], alpha = alpha_values[i])
    })

    return(c(base_colors, additional_colors))
  }

  if(G > 7){
    jamacol <- extend_jamacol(jamacol, G - length(jamacol))
  }

  if(!is.na(true.val[1])){
    # Prepare data for ggalluvial by gathering into long format for faceting
    long_data <- long_data %>% gather(key = "ClusterType", value = "ClusterAssignment", Subgroup.true, Subgroup)

    p <- # Create the alluvial plot with faceting
      ggplot2::ggplot(long_data,
             aes(x = factor(Timepoint), stratum = factor(ClusterAssignment), alluvium = Subject,
                 fill = factor(ClusterAssignment), label = factor(ClusterAssignment))) +
      ggalluvial::geom_flow(stat = "alluvium", lode.guidance = "frontback") +
      ggalluvial::geom_stratum() +
      ggplot2::facet_wrap(~ ClusterType, ncol = 2, labeller = as_labeller(c(Subgroup.true = "True Cluster Assignment", Subgroup = "BDCFM Assigned Cluster"))) +
      ggplot2::scale_fill_manual(values = jamacol) +
      ggplot2::labs(title = "",
           x = "Timepoint", y = "Subjects", fill = "Cluster") +
      ggplot2::theme()
  }else{
    p <- ggplot2::ggplot(long_data,
                         aes(x = Timepoint, stratum = Subgroup, alluvium = Subject, fill = Subgroup)) +
      ggalluvial::geom_flow(stat = "alluvium", lode.guidance = "frontback") +
      ggalluvial::geom_stratum() +
      ggplot2::theme() +
      ggplot2::labs(title = "",
           x = "Timepoints", y = "Subjects", fill = group) +
      ggplot2::scale_fill_manual(values = jamacol)  # Apply the jamacol palette
  }

  if(add.fig){
    # grDevices::pdf(paste0("subject_time_alluvial_g",G,"s",S,"times",times,".pdf"))
    # print(p)
    # grDevices::dev.off()
    ggplot2::ggsave(paste0("subject_time_alluvial_g",G,"s",S,"times",times,".pdf"), plot = p, width = 7, height = 7)
  }
  return(p)
}






