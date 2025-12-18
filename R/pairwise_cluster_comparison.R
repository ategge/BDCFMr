#' @title Computes Tukey Honest Significant Differences between the means of the variables of two clusters
#' @description It takes the latent clusters classified by \code{BDCFM}, performs \code{aov} and \code{TukeyHSD} for each variable between pairs of clusters.
#'
#' @param Gibbs  Gibbs sample from \code{BDCFM} function
#' @param data Dataset you want to use BDCFM model on.
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in.
#'
#' @return  significance in the difference in variables for a pair of clusters
#' @export
#'
pairwise_cluster_comparison <- function(Gibbs, data, burnin=NA){

  n.iter <- dim(Gibbs$B)[1]
  if(is.na(burnin)){burnin <- round(n.iter / 10)}
  turns <- seq(burnin + 1, n.iter)
  S <- dim(Gibbs$Zit)[2]
  times <- dim(Gibbs$Zit)[3]
  R <- dim(Gibbs$B)[2]
  G <- dim(Gibbs$mu)[2]
  L <- dim(Gibbs$B)[3]


  names <- NA
  if(is.data.frame(data)){
    if(!is.null(names(data))){names <- names(data)}else{names <- paste0("V",1:R)}}
  else if(is.matrix(data)){
    names <- paste0("V",1:R)
    data <- as.data.frame(data)
  }else{
    names <- paste0("V",1:R)
    data.matrix = c()
    for(tt in 1:times){
      data.matrix = rbind(data.matrix,as.matrix(data[,,tt]))
    }
    data <- as.data.frame(data.matrix)
  }


  sim.Z.mode <- matrix(NA,S,times)
  # run each time for BCFM and BDCFM:
  for(s in 1:S){
    for(t in 1:times){
      sim.Z.mode[s,t] <- getmode(Gibbs$Zit[turns,s,t])
    }
  }

  analysis <- NULL
  analysis$names <- names
  analysis$group_by_time <- apply(sim.Z.mode, 2, table)

  sim.Z.mode.vec <- c()
  for(tt in 1:times){
    sim.Z.mode.vec <- c(sim.Z.mode.vec, sim.Z.mode[,tt])
  }
  data.temp <- data
  data.temp$cluster <- sim.Z.mode.vec

  # Get the unique clusters from the data
  unique_clusters <- sort(unique(data.temp$cluster))
  comparison_pairs <- utils::combn(unique_clusters, 2, function(x) paste(x[2], "-", x[1], sep = ""))


  variables <- names(data)

  data.temp$cluster <- as.factor(data.temp$cluster)
  # Initialize an empty list to store Tukey HSD results
  tukey_results <- list()

  # Perform ANOVA and Tukey HSD for each variable
  for (var in variables) {
    formula <- stats::as.formula(paste(var, "~ cluster"))
    aov_result <- stats::aov(formula, data = data.temp)
    tukey_result <- stats::TukeyHSD(aov_result)
    tukey_results[[var]] <- tukey_result$cluster
  }

  # Initialize an empty data frame with a Variable column
  formatted_results <- data.frame(Variable = variables)

  # Add columns for each dynamically created comparison pair
  for (pair in comparison_pairs) {
    formatted_results[[pair]] <- NA
  }

  # Fill in the p-values with significance codes
  for (var in variables) {
    tukey_table <- tukey_results[[var]]
    for (pair in comparison_pairs) {
      if (pair %in% rownames(tukey_table)) {
        p_value <- tukey_table[pair, "p adj"]
        # Format p-values with significance codes
        formatted_results[formatted_results$Variable == var, pair] <-
          if (p_value < 0.001) "< 0.001***" else
            if (p_value < 0.01) sprintf("%.3f**", p_value) else
              if (p_value < 0.05) sprintf("%.3f*", p_value) else sprintf("%.3f", p_value)
      }
    }
  }

  return(formatted_results)
}
