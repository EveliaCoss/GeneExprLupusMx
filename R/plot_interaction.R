#' Interaction plot of one gene
#'
#' Plots the mean expression of a gene (for example, its Z-score) in each
#' group (lines) across a second variable (x axis), with error bars of one
#' standard error. Parallel lines mean that the difference between the groups
#' is the same in every condition; lines with different slopes suggest an
#' interaction.
#'
#' @param mat A numeric matrix (or data frame) of expression values (e.g.,
#'   \code{\link{zscore_mat}}), with genes in rows and samples in columns.
#' @param gene Character. A single gene (row name of \code{mat}). To compare
#'   several genes, call the function once per gene.
#' @param sample_info A data frame with one row per sample: the sample IDs
#'   (column \code{sample_col}, matching the column names of \code{mat}) and
#'   the columns \code{x} and \code{group}. Default
#'   \code{\link{metadata_cleaned}}.
#' @param x Character. Column of \code{sample_info} for the x axis. Default
#'   \code{"Cell_type"}.
#' @param group Character. Column of \code{sample_info} for the lines. Default
#'   \code{"Group"}.
#' @param x_levels Order of the values of \code{x}. It must contain every
#'   value of \code{x} in the data. Default \code{NULL}, the levels of the
#'   factor (or alphabetical order).
#' @param colors Optional named vector with one color per group (names: every
#'   value of \code{group} in the data). Default
#'   \code{NULL}, the \pkg{ggplot2} colors.
#' @param sample_col Character. Column of \code{sample_info} with the sample
#'   IDs. Default \code{"sample_ID"}.
#'
#' @return A \code{ggplot} object. Add layers with \code{+}, for example
#'   \code{+ ggplot2::labs(x = "...")} to change the axis titles.
#'
#' @details Samples of \code{sample_info} that are not columns of \code{mat}
#'   are ignored. Requires the package \pkg{ggplot2}.
#'
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   # small simulated Z-score matrix: 1 gene x the 99 samples
#'   # (with the lesson data: zscore_mat <- download_data("zscore_mat"))
#'   set.seed(1)
#'   samples <- as.character(metadata_cleaned$sample_ID)
#'   mat <- matrix(rnorm(99), nrow = 1, dimnames = list("ISG15", samples))
#'   plot_interaction(mat, "ISG15", x_levels = c("monocyte", "moDC", "tolDC"),
#'                    colors = c(Ctrl = "#96d4ccff", SLE = "#b493b4ff"))
#' }
#'
#' @export
plot_interaction <- function(
  mat,
  gene,
  sample_info = GeneExprLupusMx::metadata_cleaned,
  x = "Cell_type",
  group = "Group",
  x_levels = NULL,
  colors = NULL,
  sample_col = "sample_ID"
) {
  rlang::check_installed("ggplot2", reason = "to use `plot_interaction()`.")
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
  if (!is.character(gene) || length(gene) != 1) {
    stop(
      "`gene` must be a single gene name. To compare several genes, call ",
      "plot_interaction() once per gene.",
      call. = FALSE
    )
  }
  check_columns(sample_info, c(sample_col, x, group), "sample_info")
  check_genes(gene, mat)
  ids <- as.character(sample_info[[sample_col]])
  info <- sample_info[ids %in% colnames(mat), , drop = FALSE]
  if (nrow(info) == 0) {
    stop(
      "No column names of `mat` are in `sample_info$",
      sample_col,
      "`.",
      call. = FALSE
    )
  }

  zscore <- mat[gene, as.character(info[[sample_col]])]
  if (!is.null(x_levels)) {
    check_levels(x_levels, info[[x]], "x_levels")
  }
  x_values <- factor(
    info[[x]],
    levels = if (is.null(x_levels)) {
      if (is.factor(info[[x]])) levels(info[[x]]) else sort(unique(info[[x]]))
    } else {
      x_levels
    }
  )
  keys <- unique(data.frame(group = info[[group]], x = x_values))
  summary_df <- do.call(
    rbind,
    lapply(seq_len(nrow(keys)), function(i) {
      z <- zscore[info[[group]] == keys$group[i] & x_values == keys$x[i]]
      data.frame(
        keys[i, ],
        mean_z = mean(z),
        se = stats::sd(z) / sqrt(length(z))
      )
    })
  )

  p <- ggplot2::ggplot(
    summary_df,
    ggplot2::aes(
      x = .data$x,
      y = .data$mean_z,
      color = .data$group,
      group = .data$group
    )
  ) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_point(size = 3) +
    ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = .data$mean_z - .data$se,
        ymax = .data$mean_z + .data$se
      ),
      width = 0.1
    ) +
    ggplot2::labs(
      title = gene,
      x = gsub("_", " ", x),
      y = "Mean z-score (\u00b1 standard error)",
      color = group
    ) +
    ggplot2::theme_classic(base_size = 12)
  if (!is.null(colors)) {
    missing_groups <- setdiff(
      unique(as.character(info[[group]])),
      names(colors)
    )
    if (length(missing_groups) > 0) {
      stop(
        "`colors` must be a named vector with one color per group. Missing: ",
        toString(missing_groups),
        ".",
        call. = FALSE
      )
    }
    p <- p + ggplot2::scale_color_manual(values = colors)
  }
  p
}
