#' Classify genes as up-regulated, down-regulated or unchanged
#'
#' Labels each gene of a differential expression table according to two
#' thresholds: statistical significance (\code{padj}) and magnitude of change
#' (\code{log2FoldChange}). Genes without \code{padj} (filtered out by
#' \pkg{DESeq2}) are removed.
#'
#' @param res A data frame (or \code{DESeqResults} object) with the columns
#'   \code{log2FoldChange} and \code{padj}, such as the tables of
#'   \code{\link{de_results}}.
#' @param lfc_threshold Numeric, \code{>= 0}. Minimum absolute log2 fold
#'   change. Default \code{1} (at least double or half). Use \code{0} to
#'   classify by significance and sign only.
#' @param padj_threshold Numeric, greater than 0 and up to 1. Maximum adjusted
#'   p-value. Default \code{0.05}.
#'
#' @return \code{res} without the genes with \code{NA} in \code{padj}, and a
#'   new column \code{Expression}: \code{"Up-regulated"} if
#'   \code{padj < padj_threshold} and \code{log2FoldChange >= lfc_threshold},
#'   \code{"Down-regulated"} if \code{padj < padj_threshold} and
#'   \code{log2FoldChange <= -lfc_threshold}, and \code{"Unchanged"} otherwise.
#'
#' @seealso \code{\link{plot_volcano}()} to plot the classification.
#'
#' @examples
#' monocyte <- classify_degs(de_results$monocyte)
#' table(monocyte$Expression)
#'
#' # a more permissive threshold
#' table(classify_degs(de_results$monocyte, lfc_threshold = 0.5)$Expression)
#'
#' @export
classify_degs <- function(res, lfc_threshold = 1, padj_threshold = 0.05) {
  check_columns(res, c("log2FoldChange", "padj"), "res")
  if (
    !is.numeric(lfc_threshold) ||
      length(lfc_threshold) != 1 ||
      is.na(lfc_threshold) ||
      lfc_threshold < 0
  ) {
    stop("`lfc_threshold` must be a single number >= 0.", call. = FALSE)
  }
  if (
    !is.numeric(padj_threshold) ||
      length(padj_threshold) != 1 ||
      is.na(padj_threshold) ||
      padj_threshold <= 0 ||
      padj_threshold > 1
  ) {
    stop("`padj_threshold` must be a single number in (0, 1].", call. = FALSE)
  }
  num_cols <- c("log2FoldChange", "padj")
  not_numeric <- num_cols[
    !vapply(num_cols, function(col) is.numeric(res[[col]]), logical(1))
  ]
  if (length(not_numeric) > 0) {
    stop(
      "Column(s) of `res` must be numeric: ",
      toString(not_numeric),
      ".",
      call. = FALSE
    )
  }
  res <- res[!is.na(res$padj), , drop = FALSE]
  sig <- res$padj < padj_threshold
  res$Expression <- ifelse(
    sig & res$log2FoldChange >= lfc_threshold,
    "Up-regulated",
    ifelse(
      sig & res$log2FoldChange <= -lfc_threshold,
      "Down-regulated",
      "Unchanged"
    )
  )
  res
}

# Error if `df` lacks any of the columns `cols`; `arg` is the argument name
#' @noRd
check_columns <- function(df, cols, arg) {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    stop(
      "`",
      arg,
      "` must have the column(s): ",
      toString(missing),
      ".",
      call. = FALSE
    )
  }
}

# Error if any of `genes` is not a row name of `mat`
#' @noRd
check_genes <- function(genes, mat) {
  missing <- setdiff(genes, rownames(mat))
  if (length(missing) > 0) {
    stop(
      "Gene(s) not found in the row names of the matrix: ",
      toString(missing),
      ".",
      call. = FALSE
    )
  }
}

# Error if `levels` are not exactly the categories in `values`; `arg` is the
# argument name
#' @noRd
check_levels <- function(levels, values, arg) {
  categories <- sort(unique(as.character(values)))
  if (!setequal(levels, categories)) {
    stop(
      "`",
      arg,
      "` must contain exactly the categories in the data, ",
      "in the order to plot them: ",
      toString(categories),
      ".",
      call. = FALSE
    )
  }
}
