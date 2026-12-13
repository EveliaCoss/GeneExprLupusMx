#' Create a gene expression heatmap with a colored side bar
#'
#' Generates a heatmap of gene expression (Z-scores, genes in rows and samples
#' in columns) using the \pkg{ComplexHeatmap} package, with a single-color
#' bar on the right. Designed to stack several heatmaps (for example, one per
#' cell type, each with its own color) with consistent formatting. For other
#' kinds of heatmaps, use \code{ComplexHeatmap::Heatmap()} directly.
#'
#' @param mat A numeric matrix (or data frame) of expression values (e.g.,
#'   Z-scores from
#'   \code{\link{get_heatmap_mat}()}), with genes in rows and samples in
#'   columns.
#' @param color A single color for the side bar (e.g., \code{"black"},
#'   \code{"gold1"}). Required.
#' @param split A factor, character vector or data frame used to split the
#'   columns of the heatmap (for example, by group), with one value (or row)
#'   per column of \code{mat}. Default \code{NULL}, no split.
#' @param use_raster_flag Logical. If \code{TRUE}, rasterization is enabled for
#'   faster rendering of large matrices (requires the \pkg{magick} package and a
#'   working Cairo/X11 installation). Default \code{FALSE}.
#'
#' @return A \code{Heatmap} object from \pkg{ComplexHeatmap}, ready to be
#'   combined or drawn.
#'
#' @details Requires the Bioconductor package \pkg{ComplexHeatmap}, which is
#'   not installed with GeneExprLupusMx. If it is missing, the function offers
#'   to
#'   install it (in interactive sessions) or stops. You can install it with:
#'   \preformatted{pak::pak("ComplexHeatmap")}
#'
#' @examples
#' if (requireNamespace("ComplexHeatmap", quietly = TRUE)) {
#'   # small simulated Z-score matrix: 50 genes x 20 samples
#'   # (with the lesson data: zscore_mat <- download_data("zscore_mat"))
#'   set.seed(1)
#'   mat <- t(scale(t(matrix(rnorm(50 * 20), nrow = 50))))
#'   ht <- create_expression_heatmap(mat, color = "black")
#'   ComplexHeatmap::draw(ht)
#'
#'   # split the columns by group: one value per column of mat
#'   ht <- create_expression_heatmap(mat, color = "gold1",
#'                                   split = rep(c("Ctrl", "SLE"), each = 10))
#'   ComplexHeatmap::draw(ht)
#' }
#'
#' @export
create_expression_heatmap <- function(
  mat,
  color,
  split = NULL,
  use_raster_flag = FALSE
) {
  rlang::check_installed(
    "ComplexHeatmap",
    reason = "to use `create_expression_heatmap()`."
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
  if (!is.character(color) || length(color) != 1 || is.na(color)) {
    stop(
      "`color` must be a single color, for example \"black\" or \"gold1\".",
      call. = FALSE
    )
  }
  if (!is.null(split)) {
    n_split <- if (is.data.frame(split)) nrow(split) else length(split)
    if (n_split != ncol(mat)) {
      stop(
        "`split` must have one value per column of `mat` (",
        ncol(mat),
        "), not ",
        n_split,
        ".",
        call. = FALSE
      )
    }
  }
  if (
    !is.logical(use_raster_flag) ||
      length(use_raster_flag) != 1 ||
      is.na(use_raster_flag)
  ) {
    stop("`use_raster_flag` must be TRUE or FALSE.", call. = FALSE)
  }
  ha <- ComplexHeatmap::rowAnnotation(
    m = rep("1", nrow(mat)),
    show_legend = FALSE,
    col = list(m = c("1" = color)),
    show_annotation_name = FALSE,
    annotation_label = NULL
  )

  ComplexHeatmap::Heatmap(
    mat,
    show_row_names = FALSE,
    show_column_names = FALSE,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_heatmap_legend = TRUE,
    name = "Normalized gene\nexpression (Z-score)",
    heatmap_legend_param = list(direction = "horizontal"),
    column_split = split,
    right_annotation = ha,
    use_raster = use_raster_flag
  )
}
