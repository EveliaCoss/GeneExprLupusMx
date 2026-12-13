#' Dot plot of gene expression by group
#'
#' For each gene and group of samples (for example, group and cell type),
#' draws a dot whose color is the mean expression of the gene in the group and
#' whose size is the percentage of samples with expression above zero. With
#' Z-scores (for example, \code{\link{zscore_mat}}), above zero means above the
#' gene's average across all samples.
#'
#' @param mat A numeric matrix (or data frame) of Z-scores, with genes in rows
#'   and samples in columns, such as \code{\link{zscore_mat}} or the output
#'   of \code{\link{get_heatmap_mat}()}. Other values (for example, VST) do
#'   not fit the fixed color scale or the "above zero" size.
#' @param genes Character vector of genes (row names of \code{mat}), in the
#'   order they are shown on the x axis.
#' @param sample_info A data frame with one row per sample: the sample IDs
#'   (column \code{sample_col}, matching the column names of \code{mat}) and
#'   the columns in \code{group_cols}. Default \code{\link{metadata_cleaned}}.
#' @param group_cols Character vector of columns of \code{sample_info} that
#'   define the groups (rows of the plot). Their values are joined with
#'   \code{"_"}, for example \code{"SLE_moDC"}. Default
#'   \code{c("Group", "Cell_type")}.
#' @param group_levels Character vector with the order of the groups, from
#'   bottom to top. It must contain every group in the data. Default
#'   \code{NULL}, alphabetical order.
#' @param gene_groups Optional named vector (or factor) that assigns each gene
#'   (names, every gene in \code{genes}) to a panel (values), for example the
#'   cell types where it changes.
#'   If it is a factor, its levels give the order of the panels. Default
#'   \code{NULL}, a single panel.
#' @param x_label Character. Title of the x axis. Default \code{NULL}, no
#'   title.
#' @param sample_col Character. Column of \code{sample_info} with the sample
#'   IDs. Default \code{"sample_ID"}.
#'
#' @return A \code{ggplot} object. Add layers with \code{+}, for example
#'   \code{+ ggplot2::labs(size = "...")} to change the legend titles.
#'
#' @details The color scale is fixed, so the same Z-score has the same color in
#'   every plot: white at 0, blue below the average and red above it, from -2
#'   to 2. Means outside that range get the color of the closest end.
#'
#'   Requires the packages \pkg{ggplot2} and \pkg{scales}.
#'
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE) &&
#'     requireNamespace("scales", quietly = TRUE)) {
#'   # small simulated Z-score matrix: 4 genes x the 99 samples
#'   # (with the lesson data: zscore_mat <- download_data("zscore_mat"))
#'   set.seed(1)
#'   samples <- as.character(metadata_cleaned$sample_ID)
#'   mat <- matrix(rnorm(4 * 99), nrow = 4,
#'                 dimnames = list(c("IFI27", "ISG15", "OAS1", "LBH"), samples))
#'   genes <- c("IFI27", "ISG15", "OAS1", "LBH")
#'   print(plot_gene_dots(mat, genes,
#'                        gene_groups = c(IFI27 = "UP", ISG15 = "UP",
#'                                        OAS1 = "UP", LBH = "DOWN")))
#'
#'   # order of the groups, from bottom to top (it must include all six)
#'   plot_gene_dots(mat, genes,
#'                  group_levels = c("SLE_tolDC", "Ctrl_tolDC", "SLE_moDC",
#'                                   "Ctrl_moDC", "SLE_monocyte",
#'                                   "Ctrl_monocyte"))
#' }
#'
#' @export
plot_gene_dots <- function(
  mat,
  genes,
  sample_info = GeneExprLupusMx::metadata_cleaned,
  group_cols = c("Group", "Cell_type"),
  group_levels = NULL,
  gene_groups = NULL,
  x_label = NULL,
  sample_col = "sample_ID"
) {
  rlang::check_installed(
    c("ggplot2", "scales"),
    reason = "to use `plot_gene_dots()`."
  )
  if (is.data.frame(mat)) {
    mat <- as.matrix(mat)
  }
  if (!is.matrix(mat) || !is.numeric(mat)) {
    stop(
      "`mat` must be a numeric matrix or data frame ",
      "(genes in rows, samples in columns).",
      call. = FALSE
    )
  }
  if (!is.null(gene_groups)) {
    missing_genes <- setdiff(genes, names(gene_groups))
    if (length(missing_genes) > 0) {
      stop(
        "`gene_groups` must assign every gene in `genes` to a panel. Missing: ",
        toString(missing_genes),
        ".",
        call. = FALSE
      )
    }
  }
  check_columns(sample_info, c(sample_col, group_cols), "sample_info")
  check_genes(genes, mat)
  info <- sample_info[
    match(colnames(mat), as.character(sample_info[[sample_col]])),
    ,
    drop = FALSE
  ]
  if (anyNA(info[[sample_col]])) {
    stop(
      "Some column names of `mat` are not in `sample_info$",
      sample_col,
      "`.",
      call. = FALSE
    )
  }
  group <- do.call(
    paste,
    c(lapply(group_cols, function(g) as.character(info[[g]])), sep = "_")
  )

  # one row per group and gene: mean expression and % of samples above zero
  sub_mat <- mat[genes, , drop = FALSE]
  dots_df <- do.call(
    rbind,
    lapply(split(seq_along(group), group), function(idx) {
      x <- sub_mat[, idx, drop = FALSE]
      data.frame(
        group = group[idx[1]],
        gene = genes,
        mean_expression = rowMeans(x),
        pct_expressed = 100 * rowMeans(x > 0)
      )
    })
  )
  if (!is.null(group_levels)) {
    check_levels(group_levels, group, "group_levels")
  }
  dots_df$group <- factor(
    dots_df$group,
    levels = if (is.null(group_levels)) {
      sort(unique(group))
    } else {
      group_levels
    }
  )
  dots_df$gene <- factor(dots_df$gene, levels = unique(genes))
  if (!is.null(gene_groups)) {
    panel <- gene_groups[match(as.character(dots_df$gene), names(gene_groups))]
    dots_df$gene_group <- factor(
      panel,
      levels = if (is.factor(gene_groups)) {
        levels(gene_groups)
      } else {
        unique(gene_groups)
      }
    )
  }

  p <- ggplot2::ggplot(
    dots_df,
    ggplot2::aes(
      x = .data$gene,
      y = .data$group,
      color = .data$mean_expression,
      size = .data$pct_expressed
    )
  ) +
    ggplot2::geom_point(alpha = 0.8) +
    ggplot2::scale_color_gradientn(
      colors = c("darkblue", "dodgerblue", "white", "red", "darkred"),
      values = scales::rescale(c(-2, -1, 0, 1, 2)),
      limits = c(-2, 2),
      oob = scales::squish
    ) +
    ggplot2::labs(
      x = x_label,
      y = NULL,
      color = "Mean expression\nin the group (z-score)",
      size = "% of samples\nabove average"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      legend.position = "top",
      legend.box = "vertical",
      strip.text.x = ggplot2::element_text(face = "bold"),
      strip.clip = "off",
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      plot.margin = ggplot2::margin(5.5, 40, 5.5, 5.5)
    ) # so the last label is not cut off

  if (!is.null(gene_groups)) {
    p <- p +
      ggplot2::facet_grid(
        cols = ggplot2::vars(.data$gene_group),
        scales = "free_x",
        space = "free_x"
      )
  }
  p
}
