#' Generate a heatmap-ready matrix from a DESeq2 object
#'
#' Applies the variance stabilizing transformation (VST) to a
#' \code{DESeqDataSet},
#' removes genes with zero variance, converts each gene to Z-scores across
#' samples and orders the columns.
#'
#' @param dds_object A \code{DESeqDataSet} (for example, the samples of a
#'   single cell type), such as \code{download_data("dds")}. A count matrix
#'   is not accepted: create the object first with
#'   \code{DESeq2::DESeqDataSetFromMatrix()}.
#' @param sample_order Character vector with the sample IDs (column names of
#'   \code{dds_object}) in the order in which the columns should appear. It can
#'   be a subset of the samples, but the Z-scores are always computed with all
#'   the samples of \code{dds_object}: to compute them within a subset, subset
#'   \code{dds_object} first. By default, all the samples, in the order of
#'   \code{dds_object}.
#'
#' @return A numeric matrix of Z-scores (genes in rows, samples in columns).
#'
#' @details The transformation uses the design of \code{dds_object}
#'   (\code{blind = FALSE}). It uses \code{DESeq2::vst()}, or
#'   \code{DESeq2::varianceStabilizingTransformation()} when \code{dds_object}
#'   has fewer than 1000 genes, the minimum of \code{vst()}.
#'
#'   Requires the Bioconductor packages \pkg{DESeq2} and
#'   \pkg{SummarizedExperiment}.
#'
#' @examples
#' \donttest{
#' # Takes about 5 seconds, mostly to load DESeq2
#' if (requireNamespace("DESeq2", quietly = TRUE)) {
#'   # small simulated DESeqDataSet: 1,200 genes x 6 samples
#'   # (with the lesson data: dds <- download_data("dds"))
#'   set.seed(1)
#'   counts <- matrix(rnbinom(1200 * 6, mu = 100, size = 10), ncol = 6,
#'                    dimnames = list(paste0("gene", 1:1200), paste0("S", 1:6)))
#'   col_data <- data.frame(Group = factor(rep(c("Ctrl", "SLE"), each = 3)),
#'                          row.names = colnames(counts))
#'   sim_dds <- DESeq2::DESeqDataSetFromMatrix(counts, col_data,
#'                                             design = ~ Group)
#'   sim_mat <- get_heatmap_mat(sim_dds)
#'   print(dim(sim_mat))
#'
#'   # only some samples, in a new order (the Z-scores still use all 6)
#'   sim_mat2 <- get_heatmap_mat(sim_dds, sample_order = c("S6", "S1", "S2"))
#'   colnames(sim_mat2)
#' }
#' }
#'
#' @export
get_heatmap_mat <- function(dds_object, sample_order = colnames(dds_object)) {
  rlang::check_installed(
    c("DESeq2", "SummarizedExperiment"),
    reason = "to use `get_heatmap_mat()`."
  )
  if (!inherits(dds_object, "DESeqDataSet")) {
    stop(
      "`dds_object` must be a DESeqDataSet, not a ",
      class(dds_object)[1],
      ". Create it with DESeq2::DESeqDataSetFromMatrix().",
      call. = FALSE
    )
  }
  missing_ids <- setdiff(sample_order, colnames(dds_object))
  if (length(missing_ids) > 0) {
    stop(
      "Sample(s) in `sample_order` not found in the column names of ",
      "`dds_object`: ",
      toString(missing_ids),
      ".",
      call. = FALSE
    )
  }
  # vst() needs at least 1000 genes; with fewer, use the full transformation
  vst_fun <- if (nrow(dds_object) < 1000) {
    DESeq2::varianceStabilizingTransformation
  } else {
    DESeq2::vst
  }
  vsd <- vst_fun(dds_object, blind = FALSE)
  mat <- SummarizedExperiment::assay(vsd)
  # filter out genes with zero variance
  mat <- mat[apply(mat, 1, stats::var) != 0, , drop = FALSE]
  zscores <- t(scale(t(mat)))
  zscores[, sample_order, drop = FALSE]
}
