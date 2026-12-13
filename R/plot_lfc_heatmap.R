#' Heatmap of log2 fold changes across comparisons
#'
#' Draws the log2 fold change (LFC) of a set of genes in several comparisons,
#' with one row per comparison and one column per gene. The genes can be split
#' into blocks, for example by biological process. Genes that are missing in a
#' comparison (\code{NA}) are shown in gray.
#'
#' @param lfc_mat A numeric matrix (or data frame) of LFCs, with genes in rows
#'   and comparisons
#'   in columns. The rows of the heatmap follow the order of its columns.
#' @param genes Character vector of genes (row names of \code{lfc_mat}), in the
#'   order they are shown. Default, all the rows of \code{lfc_mat}.
#' @param process Optional vector with one value per gene in \code{genes}, used
#'   to split the columns into blocks. Default \code{NULL}, no blocks.
#' @param process_levels Order of the blocks. It must contain every value of
#'   \code{process}. Default, the order in which they appear in
#'   \code{process}.
#' @param row_annotation Optional annotation of the comparisons made with
#'   \code{ComplexHeatmap::rowAnnotation()}, with one row per comparison
#'   (column of \code{lfc_mat}), drawn on the left (for example,
#'   group and cell type). If \code{NULL} (default), the names of the
#'   comparisons are shown instead.
#' @param row_split Optional vector with one value per comparison (column of
#'   \code{lfc_mat}), used to split the rows. Default \code{NULL}.
#' @param col Color function made with \code{circlize::colorRamp2()}, or a
#'   character vector of colors. By default, from dark blue (LFC -5) to white
#'   (0) to dark red (5).
#' @param title Character vector with the title of the heatmap (length 1) or
#'   one title per block (the length of \code{process_levels}), shown below
#'   the genes. Default \code{NULL}.
#' @param title_rot Numeric. Rotation of the titles, in degrees. Default
#'   \code{90}.
#'
#' @return A \code{Heatmap} object from \pkg{ComplexHeatmap}; draw it with
#'   \code{ComplexHeatmap::draw()}.
#'
#' @details Requires the Bioconductor package \pkg{ComplexHeatmap} and the
#'   package \pkg{circlize}.
#'
#' @examples
#' if (requireNamespace("ComplexHeatmap", quietly = TRUE) &&
#'     requireNamespace("circlize", quietly = TRUE)) {
#'   genes <- c("CD14", "CD1A", "CD80", "CD86", "CD163")
#'   lfc_mat <- sapply(de_celltype_results, function(df)
#'     df$log2FoldChange[match(genes, df$gene)])
#'   rownames(lfc_mat) <- genes
#'   process <- c("Monocyte", "DC", "DC", "DC", "Tolerance")
#'   ht <- plot_lfc_heatmap(lfc_mat, process = process)
#'   ComplexHeatmap::draw(ht)
#'
#'   # order of the blocks (it must include all of them), one title per block
#'   # and other colors, with white at LFC 0
#'   blocks <- c("DC", "Monocyte", "Tolerance")
#'   blue_white_red <- circlize::colorRamp2(
#'     c(-3, 0, 3), c("dodgerblue", "white", "firebrick")
#'   )
#'   ht <- plot_lfc_heatmap(lfc_mat, process = process, process_levels = blocks,
#'                          title = blocks, title_rot = 0, col = blue_white_red)
#'   ComplexHeatmap::draw(ht)
#' }
#'
#' @export
plot_lfc_heatmap <- function(
  lfc_mat,
  genes = rownames(lfc_mat),
  process = NULL,
  process_levels = unique(process),
  row_annotation = NULL,
  row_split = NULL,
  col = NULL,
  title = NULL,
  title_rot = 90
) {
  rlang::check_installed(
    c("ComplexHeatmap", "circlize"),
    reason = "to use `plot_lfc_heatmap()`."
  )
  if (is.data.frame(lfc_mat)) {
    lfc_mat <- as.matrix(lfc_mat)
  }
  if (!is.matrix(lfc_mat) || !is.numeric(lfc_mat)) {
    stop(
      "`lfc_mat` must be a numeric matrix or data frame ",
      "(genes in rows, comparisons in columns).",
      call. = FALSE
    )
  }
  check_genes(genes, lfc_mat)
  if (!is.null(process)) {
    if (length(process) != length(genes)) {
      stop(
        "`process` must have one value per gene (",
        length(genes),
        "), not ",
        length(process),
        ".",
        call. = FALSE
      )
    }
    check_levels(process_levels, process, "process_levels")
  }
  if (
    !is.null(row_annotation) && !inherits(row_annotation, "HeatmapAnnotation")
  ) {
    stop(
      "`row_annotation` must be made with ComplexHeatmap::rowAnnotation().",
      call. = FALSE
    )
  }
  if (!is.null(row_split) && length(row_split) != ncol(lfc_mat)) {
    stop(
      "`row_split` must have one value per comparison (column of `lfc_mat`, ",
      ncol(lfc_mat),
      "), not ",
      length(row_split),
      ".",
      call. = FALSE
    )
  }
  if (!is.null(col) && !is.function(col) && !is.character(col)) {
    stop(
      "`col` must be a color function made with circlize::colorRamp2() or a ",
      "character vector of colors.",
      call. = FALSE
    )
  }
  n_blocks <- if (is.null(process)) 1 else length(process_levels)
  if (!is.null(title) && !length(title) %in% c(1, n_blocks)) {
    stop(
      "`title` must have length 1 or one title per block (",
      n_blocks,
      "), not ",
      length(title),
      ".",
      call. = FALSE
    )
  }
  if (!is.numeric(title_rot) || length(title_rot) != 1 || is.na(title_rot)) {
    stop("`title_rot` must be a single number (degrees).", call. = FALSE)
  }
  if (is.null(col)) {
    col <- circlize::colorRamp2(
      c(-5, -1, 0, 1, 5),
      c("darkblue", "dodgerblue", "white", "red", "darkred")
    )
  }

  mat <- t(lfc_mat[genes, , drop = FALSE]) # rows = comparisons
  ComplexHeatmap::Heatmap(
    mat,
    name = "log2FC",
    col = col,
    na_col = "gray",
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = is.null(row_annotation),
    row_names_side = "left",
    column_names_gp = grid::gpar(fontsize = 8),
    left_annotation = row_annotation,
    row_split = row_split,
    row_title = NULL,
    column_split = if (is.null(process)) {
      NULL
    } else {
      factor(process, levels = process_levels)
    },
    column_title = title,
    column_title_rot = title_rot,
    column_title_side = "bottom",
    column_title_gp = grid::gpar(fontsize = 9),
    column_gap = grid::unit(2, "mm"),
    heatmap_legend_param = list(direction = "horizontal")
  )
}
