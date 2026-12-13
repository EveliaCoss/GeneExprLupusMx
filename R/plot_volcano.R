#' Volcano plot of a differential expression table
#'
#' Plots every gene by its log2 fold change (x axis) and its significance
#' (\eqn{-log_{10}} \code{padj}, y axis), colored with
#' \code{\link{classify_degs}()}, with dashed lines at the thresholds and the
#' names of the most significant genes of each direction.
#'
#' @param res A data frame with the columns \code{gene}, \code{log2FoldChange}
#'   and \code{padj}, such as the tables of \code{\link{de_results}}, or the
#'   output of \code{DESeq2::results()}. If there is no \code{gene} column,
#'   the gene names are taken from the row names.
#' @param title Character. Plot title. Default \code{NULL}, no title.
#' @inheritParams classify_degs
#' @param n_labels Integer, \code{>= 0}. Number of genes to label in each
#'   direction (\code{0}, no labels), the
#'   ones with the lowest \code{padj} (ties broken by the largest absolute
#'   log2 fold change). Default \code{5}.
#'
#' @return A \code{ggplot} object. Add layers with \code{+}, for example
#'   \code{+ ggplot2::labs(color = "DEG")} to change the legend title.
#'
#' @details Requires the packages \pkg{ggplot2} and \pkg{ggrepel}.
#'
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE) &&
#'     requireNamespace("ggrepel", quietly = TRUE)) {
#'   print(plot_volcano(de_results$monocyte, title = "monocyte\nSLE vs Ctrl"))
#'
#'   # DESeq2::results() keeps the genes in the row names instead of a
#'   # `gene` column; plot_volcano() takes them from there
#'   res <- de_results$monocyte
#'   rownames(res) <- res$gene
#'   res$gene <- NULL
#'   plot_volcano(res, n_labels = 3)
#' }
#'
#' @export
plot_volcano <- function(
  res,
  title = NULL,
  lfc_threshold = 1,
  padj_threshold = 0.05,
  n_labels = 5
) {
  rlang::check_installed(
    c("ggplot2", "ggrepel"),
    reason = "to use `plot_volcano()`."
  )
  # DESeq2::results() keeps the genes in the row names
  if (
    !"gene" %in% colnames(res) &&
      !is.null(rownames(res)) &&
      !identical(rownames(res), as.character(seq_len(nrow(res))))
  ) {
    res$gene <- rownames(res)
  }
  check_columns(res, c("gene", "log2FoldChange", "padj"), "res")
  if (
    !is.numeric(n_labels) ||
      length(n_labels) != 1 ||
      is.na(n_labels) ||
      n_labels < 0
  ) {
    stop("`n_labels` must be a single number >= 0.", call. = FALSE)
  }
  df <- as.data.frame(classify_degs(res, lfc_threshold, padj_threshold))

  directions <- c("Up-regulated", "Down-regulated")
  n_degs <- vapply(directions, function(d) sum(df$Expression == d), integer(1))
  df$DEG <- factor(
    df$Expression,
    levels = c(directions, "Unchanged"),
    labels = c(paste0(directions, " (", n_degs, ")"), "Unchanged")
  )
  deg_colors <- stats::setNames(
    c("firebrick3", "dodgerblue3", "gray50"),
    levels(df$DEG)
  )

  # genes to label: the most significant of each direction
  top_genes <- do.call(
    rbind,
    lapply(sort(directions), function(d) {
      x <- df[df$Expression == d, , drop = FALSE]
      utils::head(
        x[order(x$padj, -abs(x$log2FoldChange)), , drop = FALSE],
        n_labels
      )
    })
  )

  ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$log2FoldChange, y = -log10(.data$padj))
  ) +
    ggplot2::geom_point(ggplot2::aes(color = .data$DEG), size = 0.7) +
    ggplot2::geom_vline(
      xintercept = c(-lfc_threshold, lfc_threshold),
      linetype = "dashed",
      alpha = 0.5
    ) +
    ggplot2::geom_hline(
      yintercept = -log10(padj_threshold),
      linetype = "dashed",
      alpha = 0.5
    ) +
    ggrepel::geom_label_repel(
      data = top_genes,
      ggplot2::aes(label = .data$gene),
      size = 3,
      max.overlaps = Inf
    ) +
    ggplot2::scale_color_manual(values = deg_colors) +
    ggplot2::guides(
      color = ggplot2::guide_legend(override.aes = list(size = 1.5))
    ) +
    ggplot2::labs(
      title = title,
      color = "DEG",
      x = expression("log"[2] * "FC"),
      y = expression("-log"[10] * "p-adj")
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "top",
      legend.direction = "vertical"
    )
}
