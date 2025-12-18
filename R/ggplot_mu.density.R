#' @title  Density of group means mu using ggplot2
#' @description  The function returns multiple density plots of group mean parameter mu.
#'
#' @param Gibbs  The Gibbs sample from BDCFM function
#' @param true.val  The true value of mu, if applicable
#' @param permutation relabeling of cluster assignment
#' @param add.legend  Add legend on extra pane
#' @param burnin  Number of burn-in period. If not specified, it uses the first tenths as burn-in.
#' @param layout.dim  Dimension of panes. If not specified, the plots are in one column.
#' @param add.fig output the figure as pdf
#'
#' @importFrom ggsci scale_fill_jama
#' @importFrom ggpubr as_ggplot get_legend
#' @importFrom grDevices dev.off pdf
#' @importFrom ggplot2 element_text xlim
#'
#' @return  Plots of posterior density of group mean, mu
#' @export

ggplot_mu.density <- function(Gibbs, true.val = NA, permutation = NA,
                              add.legend = TRUE, burnin = NA,
                              layout.dim = NA, add.fig = FALSE){

  # pkgs used: ggplot2, gridExtra, ggpubr, grid, ggsci
  n.iter <- dim(Gibbs$mu)[1]
  G      <- dim(Gibbs$mu)[2]
  k      <- dim(Gibbs$mu)[3]
  S      <- dim(Gibbs$X)[2]
  times  <- dim(Gibbs$X)[4]

  if (is.na(burnin)) burnin <- round(n.iter / 10)
  if (is.na(permutation[1])) permutation <- 1:G

  # Labels and palette
  word       <- english::ordinal(1:k)
  countOrder <- paste0(toupper(substr(word, 1, 1)), substr(word, 2, nchar(word)))
  jamacol    <- c("#374E55FF", "#DF8F44FF", "#00A1D5FF", "#B24745FF",
                  "#79AF97FF", "#6A6599FF", "#80796BFF")
  turns <- seq(burnin + 1, n.iter)

  group_label   <- if (!is.na(true.val[1])) "Cluster" else "Subgroup"
  legend_labels <- paste(group_label, 1:G)

  # Build plots (no legends inside)
  mu.plots <- vector("list", k)
  for (i in 1:k) {
    mu.all   <- unlist(lapply(1:G, function(j) Gibbs$mu[turns, permutation[j], i]))
    mu.group <- rep(1:G, each = length(turns))
    mu.den   <- data.frame(mu.all = mu.all,
                           mu.group = factor(mu.group, levels = 1:G, labels = legend_labels))

    x_min <- min(mu.all, na.rm = TRUE) - 0.5
    x_max <- max(mu.all, na.rm = TRUE) + 0.5

    p <- ggplot2::ggplot(mu.den, ggplot2::aes(x = mu.all, color = mu.group)) +
      ggplot2::geom_density(adjust = 4) +
      ggplot2::geom_hline(yintercept = 0, color = "darkgray") +
      ggplot2::xlim(x_min, x_max) +
      ggplot2::labs(title = paste(countOrder[i], "Factor"), x = "mu", y = NULL) +
      ggplot2::scale_color_manual(values = jamacol[seq_len(min(G, length(jamacol)))],
                                  drop = FALSE) +
      ggplot2::theme(legend.position = "none",
                     axis.title.x = ggplot2::element_text(size = 14),
                     axis.title.y = ggplot2::element_blank())

    if (!is.na(true.val[1])) {
      tv <- data.frame(x = true.val[, i],
                       lab = factor(legend_labels, levels = legend_labels))
      p <- p + ggplot2::geom_vline(data = tv,
                                   ggplot2::aes(xintercept = x, color = lab),
                                   linetype = "longdash", linewidth = 0.5)
    }
    mu.plots[[i]] <- p
  }

  # Legend grob (JAMA fill "Density" style), used in the legend tile
  if (add.legend) {
    leg_turns <- max(50L, length(turns))  # small but smooth
    leg_df <- data.frame(
      mu.all  = stats::rnorm(leg_turns * G),
      Density = factor(rep(legend_labels, each = leg_turns), levels = legend_labels)
    )
    mu.plot.legend <- ggplot2::ggplot(leg_df, ggplot2::aes(x = mu.all, fill = Density)) +
      ggplot2::geom_density() +
      ggsci::scale_fill_jama(name = "Density") +
      ggplot2::theme(legend.position = "right")
    legend_grob  <- ggpubr::get_legend(mu.plot.legend)
    legend_plot  <- ggpubr::as_ggplot(legend_grob)
  }

  # ---- Pagination: max 3 plots per panel; legend occupies "next slot" ----
  idx_split  <- split(seq_len(k), ceiling(seq_along(seq_len(k)) / 3))
  pages <- lapply(idx_split, function(idx){
    nplots <- length(idx)

    # choose layout based on how many plots are on this panel
    if (nplots == 1) {
      # 1×2: plot, legend
      layout_mat <- matrix(c(1, 2), nrow = 1, ncol = 2, byrow = TRUE)
      grob_list  <- list(mu.plots[[idx[1]]],
                         if (add.legend) legend_plot else grid::nullGrob())
    } else if (nplots == 2) {
      # 2×2: plots in 1–2, legend in 3, slot 4 empty
      layout_mat <- matrix(c(1, 2, 3, 4), nrow = 2, ncol = 2, byrow = TRUE)
      grob_list  <- list(mu.plots[[idx[1]]],
                         mu.plots[[idx[2]]],
                         if (add.legend) legend_plot else grid::nullGrob(),
                         grid::nullGrob())
    } else {
      # nplots == 3: full panel 2×2, legend in 4
      layout_mat <- matrix(c(1, 2, 3, 4), nrow = 2, ncol = 2, byrow = TRUE)
      grob_list  <- list(mu.plots[[idx[1]]],
                         mu.plots[[idx[2]]],
                         mu.plots[[idx[3]]],
                         if (add.legend) legend_plot else grid::nullGrob())
    }

    gridExtra::arrangeGrob(grobs = grob_list, layout_matrix = layout_mat)
  })

  # Output
  if (add.fig) {
    fname <- paste0("mu_density_g", G, "l", k, "s", S, "times", times, ".pdf")
    grDevices::pdf(fname, width = 8, height = 6)
    on.exit(grDevices::dev.off(), add = TRUE)
    for (pg in pages) {
      grid::grid.newpage()
      grid::grid.draw(pg)
    }
    message("Saved multi-page PDF: ", fname)
    invisible(pages)
  } else {
    for (pg in pages) {
      grid::grid.newpage()
      grid::grid.draw(pg)
    }
    invisible(pages)
  }
}

