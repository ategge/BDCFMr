#' @title Trace plot for posterior of factor loadings
#' @description  It returns a trace plot of factor loadings, B.
#'
#' @param Gibbs  MCMC sample simulated from \code{BDCFM_R} or \code{BDCFM_cpp} function
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths sample as burn-in period.
#' @param true.val  True values of factor loadings. If not available, NA.
#' @param variable  The index of variable to plot.
#' @param add.fig output the figure as pdf
#'
#' @importFrom grDevices dev.off pdf
#'
#' @return  Trace plot of factor loadings, B
#' @export

ggplot_B.trace <- function(Gibbs, burnin = NA, true.val = NA, variable = 1, add.fig = FALSE){
  # deps: ggplot2, gridExtra, grid, ggsci

  n.iter <- dim(Gibbs$B)[1]
  if (is.na(burnin)) burnin <- round(n.iter / 10)
  turns <- seq(burnin + 1, n.iter)

  r     <- dim(Gibbs$B)[2]
  G     <- dim(Gibbs$mu)[2]
  S     <- dim(Gibbs$Zit)[2]
  k     <- dim(Gibbs$B)[3]
  times <- dim(Gibbs$Zit)[3]

  # safe slice (keep 3D)
  B <- Gibbs$B[turns, , , drop = FALSE]

  # palette long enough and stable
  pal <- ggsci::pal_jco()(max(4L, k))

  # Build individual trace plots
  plots <- vector("list", k)
  for (f in seq_len(k)) {
    df <- data.frame(
      Recorded = seq_len(dim(B)[1]),
      Value    = B[, variable, f]
    )
    p <- ggplot2::ggplot(df, ggplot2::aes(x = Recorded, y = Value)) +
      ggplot2::geom_line(color = pal[f]) +
      ggplot2::labs(
        title = paste("Variable", variable, "| Factor", f),
        x = "Iteration", y = "Sampled Value"
      )

    if (!is.null(true.val) && !is.na(true.val[1])) {
      p <- p + ggplot2::geom_hline(yintercept = true.val[variable, f],
                                   color = "red", linetype = "dashed")
    }
    plots[[f]] <- p
  }

  # ---- Paneling: max 4 plots per panel (2x2) ----
  n_per_panel <- 4L
  idx_split <- split(seq_len(k), ceiling(seq_along(seq_len(k)) / n_per_panel))
  # sanity print
  for (pi in seq_along(idx_split)) message("Panel ", pi, ": factors ", paste(idx_split[[pi]], collapse = ", "))

  make_panel <- function(idx) {
    nplots <- length(idx)
    if (nplots == 1L) {
      layout_mat <- matrix(1, nrow = 1, ncol = 1)
      grob_list  <- list(plots[[idx[1]]])
    } else if (nplots == 2L) {
      layout_mat <- matrix(c(1, 2), nrow = 1, ncol = 2, byrow = TRUE)
      grob_list  <- list(plots[[idx[1]]], plots[[idx[2]]])
    } else {
      layout_mat <- matrix(c(1, 2, 3, 4), nrow = 2, ncol = 2, byrow = TRUE)
      grob_list <- vector("list", 4)
      # fill existing plots
      for (i in seq_len(nplots)) grob_list[[i]] <- plots[[idx[i]]]
      # fill remaining with empty grobs
      if (nplots < 4L) for (i in (nplots + 1L):4L) grob_list[[i]] <- grid::nullGrob()
    }
    gridExtra::arrangeGrob(grobs = grob_list, layout_matrix = layout_mat)
  }

  panels <- lapply(idx_split, make_panel)

  if (add.fig) {
    fname <- paste0("B_trace_g", G, "l", k, "s", S, "times", times, ".pdf")
    grDevices::pdf(fname, width = 8, height = 6)
    on.exit(grDevices::dev.off(), add = TRUE)
    for (pg in panels) { grid::grid.newpage(); grid::grid.draw(pg) }
    message("Saved multi-page PDF: ", fname)
    invisible(panels)
  } else {
    for (pg in panels) { grid::grid.newpage(); grid::grid.draw(pg) }
    invisible(panels)
  }
}
