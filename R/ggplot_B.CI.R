#' @title  Build credible interval on factor loadings posterior mean plot
#' @description  The functions builds a column-wise plots of factor loadings. The parameters fixed at 1 are displayed with red dashed vertical lines.
#'
#' @param Gibbs  Result of Gibbs sampler from BDCFM function
#' @param true.val  True values of factor loadings. If not available, NA.
#' @param burnin  Number of burn-in. If not set, it uses the first tenths as burn-in period.
#' @param permutation  Permutation of variables. If not set, no permutation.
#' @param main.bool  Add title of the plots
#' @param layout.dim Dimension of plot layout
#' @param coverage Prints red asterisk if the true value is not in the credible interval.
#' @param var.names Readable names of variables in the order the variables come in the dataset.
#' @param add.fig output the figure as pdf
#'
#' @importFrom stats quantile
#' @importFrom graphics layout lines points abline
#' @import patchwork
#' @import ggplotify
#' @importFrom ggplot2 margin
#'
#' @return  Credible Interval of factor loadings plots
#'
#' @export
#'
ggplot_B.CI <- function(Gibbs, true.val = NA, burnin = NA, permutation = NA,
                        main.bool = TRUE, layout.dim = NA, coverage = FALSE,
                        var.names = NA, add.fig = FALSE){

  # deps used: ggplot2, patchwork (`/`), ggplotify
  if (is.na(burnin)) { burnin <- round(dim(Gibbs$B)[1] / 10) }
  n.iter <- dim(Gibbs$B)[1]
  r      <- dim(Gibbs$B)[2]
  G      <- dim(Gibbs$mu)[2]
  S      <- dim(Gibbs$Zit)[2]
  k      <- dim(Gibbs$B)[3]
  times  <- dim(Gibbs$Zit)[3]

  if (is.na(layout.dim[1])) { layout.dim <- c(k, 1) }

  word <- english::ordinal(1:k)
  countOrder <- paste0(toupper(substr(word, 1, 1)), substr(word, 2, nchar(word)))

  turns <- seq(burnin + 1, n.iter)
  repermute <- 1:r
  if (!is.na(permutation[1])) {
    repermute <- order(permutation)
    if (!all(is.na(var.names))) var.names <- var.names[repermute]
  }
  if (all(is.na(var.names))) var.names <- factor(paste0("v", 1:r), paste0("v", 1:r))

  # --- keep 3D with drop=FALSE so k=1 works ---
  Bslice <- Gibbs$B[turns, repermute, , drop = FALSE]

  B.Gibbs.CI <- array(NA, dim = c(r, k, 3))
  B.Gibbs.CI[,,1] <- apply(Bslice, c(2, 3), quantile, p = 0.025)
  B.Gibbs.CI[,,2] <- apply(Bslice, c(2, 3), mean)
  B.Gibbs.CI[,,3] <- apply(Bslice, c(2, 3), quantile, p = 0.975)

  # Per-panel x-axis rule: last plot in each group of 3 gets x-axis (safe for k<3)
  n_per_panel <- 3L
  last_in_panel <- c(
    if (k >= n_per_panel) seq.int(n_per_panel, k, by = n_per_panel) else integer(0),
    if (k %% n_per_panel != 0L) k else integer(0)
  )
  last_in_panel <- unique(last_in_panel)

  # Data frames for plotting
  df_list <- vector("list", k)
  for (i in 1:k) {
    df <- data.frame(
      Lower  = B.Gibbs.CI[, i, 1],
      Mean   = B.Gibbs.CI[, i, 2],
      Upper  = B.Gibbs.CI[, i, 3],
      Factor = countOrder[i]
    )
    if (!is.na(true.val[1])) {
      df$Variable <- factor(paste0("v", 1:r), paste0("v", 1:r))
      df$error_contains_true <- (df$Lower < true.val[, i] & df$Upper > true.val[, i])
    } else {
      df$Variable <- var.names
    }
    df_list[[i]] <- df
  }

  # Build plots
  plots <- vector("list", k)
  for (i in 1:k) {
    if (!coverage) {
      p <- ggplot2::ggplot(df_list[[i]], ggplot2::aes(x = Variable)) +
        ggplot2::geom_point(ggplot2::aes(y = Mean), shape = 19) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = Lower, ymax = Upper), width = 0.2) +
        ggplot2::labs(y = paste(countOrder[i], "factor loadings"),
                      x = "Variables", title = "") +
        ggplot2::geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
        ggplot2::theme(
          axis.title.y = ggplot2::element_text(size = 10, margin = ggplot2::margin(r = 15)),
          plot.margin  = ggplot2::margin(10, 10, 10, 70)
        )
    } else {
      p <- ggplot2::ggplot(df_list[[i]], ggplot2::aes(x = Variable)) +
        ggplot2::geom_point(ggplot2::aes(y = Mean), shape = 19) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = Lower, ymax = Upper), width = 0.2) +
        { if (!is.na(true.val[1])) ggplot2::geom_point(
          data = subset(df_list[[i]], !error_contains_true),
          ggplot2::aes(y = Mean), shape = 8, color = "red", size = 3
        ) else NULL } +
        ggplot2::labs(y = paste(countOrder[i], "factor loadings"),
                      x = "Variables", title = "") +
        ggplot2::geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
        ggplot2::theme(
          axis.title.y = ggplot2::element_text(size = 10, margin = ggplot2::margin(r = 15)),
          plot.margin  = ggplot2::margin(10, 10, 10, 70)
        )
    }

    if (!is.na(true.val[1])) {
      true_values <- data.frame(
        Variable = factor(paste0("v", 1:r), paste0("v", 1:r)),
        TrueVal  = true.val[, i]
      )
      p <- p + ggplot2::geom_point(data = true_values, ggplot2::aes(y = TrueVal),
                                   shape = 17, color = "blue", size = 3, alpha = 0.5)
    }

    # Per-panel x-axis visibility
    if (i %in% last_in_panel) {
      p <- p +
        ggplot2::theme(
          axis.text.x  = ggplot2::element_text(angle = 45, hjust = 1,
                                               size = if (coverage) 6 else ggplot2::rel(1)),
          axis.title.x = ggplot2::element_text()
        ) +
        ggplot2::scale_x_discrete(labels = function(x)
          sapply(x, function(y) paste(strwrap(y, width = 10), collapse = "\n")))
    } else {
      p <- p +
        ggplot2::theme(
          axis.text.x  = ggplot2::element_blank(),
          axis.title.x = ggplot2::element_blank()
        )
    }

    plots[[i]] <- p
  }

  # ---- Paginate: max 3 plots per page/panel ----
  n_per_page <- 3L
  page_indices <- split(seq_len(k), ceiling(seq_along(plots) / n_per_page))
  page_combined <- lapply(page_indices, function(idx) Reduce(`/`, plots[idx]))

  if (add.fig) {
    fname <- paste0("B_CI_g", G, "l", k, "s", S, "times", times, ".pdf")
    grDevices::pdf(file = fname, width = 7, height = 7)
    on.exit(grDevices::dev.off(), add = TRUE)
    for (pw in page_combined) print(pw)  # each print => new page
    invisible(fname)
  } else {
    if (length(page_combined) == 1L) {
      return(page_combined[[1]])  # k=1 or k=2 => one panel
    } else {
      return(page_combined)       # list of panels
    }
  }
}
