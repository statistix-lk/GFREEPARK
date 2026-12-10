# Plot aggregate coefficients. This function does not calculate correlations or P values.
# Required columns are variable, target, domain and rho. Additional columns are retained.
plot_correlation_map <- function(z, title, row_order, row_labels,
                                 target_labels, domain_order, domain_labels = domain_order,
                                 label_threshold = .20, max_size = 10.5,
                                 label_size = 2.1, label_nudge = .17) {
  stopifnot(is.data.frame(z), nrow(z) > 0L,
            all(c("variable", "target", "domain", "rho") %in% names(z)),
            is.numeric(z$rho), all(is.na(z$rho) | (is.finite(z$rho) & abs(z$rho) <= 1)),
            !anyDuplicated(z[c("variable", "target")]),
            !anyNA(z[c("variable", "target", "domain")]),
            !anyDuplicated(row_order), !anyDuplicated(names(target_labels)),
            all(z$variable %in% row_order), all(z$variable %in% names(row_labels)),
            all(z$target %in% names(target_labels)), all(z$domain %in% domain_order))
  if (is.null(names(domain_labels))) names(domain_labels) <- domain_order
  stopifnot(all(z$domain %in% names(domain_labels)))
  z$row <- factor(z$variable, levels = rev(row_order))
  z$target <- factor(z$target, levels = names(target_labels))
  z$domain <- factor(z$domain, levels = domain_order)
  z$direction <- factor(ifelse(z$rho < 0, "Negative", "Positive"),
                        levels = c("Negative", "Positive"))
  z$abs_rho <- abs(z$rho)
  p <-
  ggplot2::ggplot(z, ggplot2::aes(x = target, y = row)) +
    ggplot2::geom_point(ggplot2::aes(size = abs_rho, colour = direction), na.rm = TRUE) +
    ggplot2::geom_text(data = z[!is.na(z$abs_rho) & z$abs_rho >= label_threshold, , drop = FALSE], ggplot2::aes(label = sprintf("%.2f", rho)),
              colour = "#333333", size = label_size, nudge_x = label_nudge, hjust = 0) +
    ggplot2::facet_grid(domain ~ ., scales = "free_y", space = "free_y", switch = "y",
      labeller = ggplot2::labeller(domain = domain_labels)) +
    ggplot2::scale_size_area(max_size = max_size, limits = c(0, 1), breaks = c(.1, .2, .3, .4), name = expression(abs(rho))) +
    ggplot2::scale_colour_manual(values = c(Negative = "#c0392b", Positive = "#2c5f8a"), name = "Direction", drop = FALSE, na.translate = FALSE) +
    ggplot2::scale_x_discrete(labels = target_labels, expand = ggplot2::expansion(add = .5)) +
    ggplot2::scale_y_discrete(labels = row_labels, expand = ggplot2::expansion(add = .5)) +
    ggplot2::guides(colour = ggplot2::guide_legend(order = 1, override.aes = list(size = 3)),
           size = ggplot2::guide_legend(order = 2, override.aes = list(colour = "#444444"))) +
    ggplot2::labs(title = title, x = NULL, y = NULL) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(panel.grid.major = ggplot2::element_line(colour = "grey92", linewidth = .3),
          panel.grid.minor = ggplot2::element_blank(), panel.border = ggplot2::element_rect(colour = "grey65", linewidth = .45),
          axis.ticks = ggplot2::element_blank(), axis.text = ggplot2::element_text(colour = "#333333"),
          axis.text.x = ggplot2::element_text(size = 8.5, lineheight = 1.1),
          axis.text.y = ggplot2::element_text(size = 8.5),
          strip.placement = "outside", strip.background = ggplot2::element_blank(),
          strip.text.y.left = ggplot2::element_text(angle = 90, size = 8, colour = "grey40"),
          panel.spacing.y = grid::unit(2.5, "mm"),
          plot.title = ggplot2::element_text(size = 11, face = "plain", margin = ggplot2::margin(b = 8)),
          legend.title = ggplot2::element_text(size = 9), legend.text = ggplot2::element_text(size = 8),
          legend.key.height = grid::unit(7, "mm"),
          plot.margin = ggplot2::margin(6, 8, 6, 8))
  # Missing estimates remain visible. Exact zero has a hollow marker.
  if (anyNA(z$rho)) {
    p <- p + ggplot2::geom_point(data = z[is.na(z$rho), , drop = FALSE],
                                shape = 4, size = 1.5, colour = "grey65")
  }
  if (any(z$rho == 0, na.rm = TRUE)) {
    p <- p + ggplot2::geom_point(data = z[!is.na(z$rho) & z$rho == 0, , drop = FALSE],
                                shape = 1, size = 1.2, colour = "grey50")
  }
  p
}
