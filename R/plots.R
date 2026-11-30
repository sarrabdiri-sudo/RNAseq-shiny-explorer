# =====================================================================
# Plot helpers (ggplot2 / plotly)
# =====================================================================

vline <- function(x, col = "black", w = 1, dash = "dash")
  list(type = "line", x0 = x, x1 = x, y0 = 0, y1 = 1, yref = "paper",
       line = list(dash = dash, color = col, width = w))
hline <- function(y, col = "black", w = 1, dash = "dash")
  list(type = "line", x0 = 0, x1 = 1, xref = "paper", y0 = y, y1 = y,
       line = list(dash = dash, color = col, width = w))

# Export button of the plotly toolbar: high-resolution PNG with a clear name
plotly_export <- function(p, name, format = "png") {
  plotly::config(p, displaylogo = FALSE,
                 toImageButtonOptions = list(format = format, filename = name,
                                             scale = 2))
}

status_colors <- function(lab) {
  setNames(c("red", "blue", "grey70"), unname(lab[c("Up", "Down", "NS")]))
}

# Dot plot of the top enriched terms (built from the result table)
enrichment_plot <- function(df, n = 15, labels = list(ratio = "Gene ratio",
                                                       count = "Gene count")) {
  d <- utils::head(df[order(df$p.adjust), ], n)
  d$ratio <- ratio_to_num(d$GeneRatio)
  d$Description <- factor(d$Description, levels = rev(unique(d$Description)))
  ggplot2::ggplot(d, ggplot2::aes(ratio, Description, size = Count,
                                  colour = p.adjust)) +
    ggplot2::geom_point() +
    ggplot2::scale_colour_gradient(low = "red", high = "blue") +
    ggplot2::labs(x = labels$ratio, y = NULL, size = labels$count,
                  colour = "padj") +
    ggplot2::theme_minimal(base_size = 13)
}

# Static volcano and MA plots (used by the HTML report)
volcano_static <- function(res, padj_cut, lfc_cut) {
  d <- res
  d$nlp <- -log10(pmax(d$padj, 1e-300))
  ggplot2::ggplot(d, ggplot2::aes(log2FoldChange, nlp, colour = status)) +
    ggplot2::geom_point(alpha = 0.6, size = 1.2) +
    ggplot2::scale_colour_manual(values = c(Up = "red", Down = "blue", NS = "grey70")) +
    ggplot2::geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
    ggplot2::geom_hline(yintercept = -log10(padj_cut), linetype = "dashed") +
    ggplot2::labs(x = "log2 Fold Change", y = "-log10(padj)", colour = NULL) +
    ggplot2::theme_minimal(base_size = 13)
}

ma_static <- function(res, lfc_cut) {
  d <- res
  d$lbm <- log10(d$baseMean + 1)
  ggplot2::ggplot(d, ggplot2::aes(lbm, log2FoldChange, colour = status)) +
    ggplot2::geom_point(alpha = 0.6, size = 1.2) +
    ggplot2::scale_colour_manual(values = c(Up = "red", Down = "blue", NS = "grey70")) +
    ggplot2::geom_hline(yintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
    ggplot2::labs(x = "log10(mean expression + 1)", y = "log2 Fold Change",
                  colour = NULL) +
    ggplot2::theme_minimal(base_size = 13)
}

pca_static <- function(pca, meta, cond) {
  d <- pca$df
  d$grp <- as.character(meta[d$name, cond])
  ggplot2::ggplot(d, ggplot2::aes(PC1, PC2, colour = grp, label = name)) +
    ggplot2::geom_point(size = 3) +
    ggplot2::labs(x = paste0("PC1 : ", pca$pv[1], "%"),
                  y = paste0("PC2 : ", pca$pv[2], "%"), colour = cond) +
    ggplot2::theme_minimal(base_size = 13)
}
