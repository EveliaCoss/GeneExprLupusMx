# Pruebas de get_heatmap_mat() y create_expression_heatmap()

# DESeqDataSet pequeño y simulado: 1,200 genes por defecto (vst() necesita al
# menos 1,000) y un gen sin cuentas, que tiene varianza cero y debe eliminarse
make_small_dds <- function(n_genes = 1200) {
  withr::local_seed(1)
  counts <- matrix(stats::rnbinom(n_genes * 6, mu = 100, size = 10), ncol = 6,
                   dimnames = list(paste0("gene", seq_len(n_genes)), paste0("S", 1:6)))
  counts["gene1", ] <- 0L
  col_data <- data.frame(Group = factor(rep(c("Ctrl", "SLE"), each = 3)),
                         row.names = colnames(counts))
  suppressMessages(
    DESeq2::DESeqDataSetFromMatrix(counts, col_data, design = ~ Group)
  )
}

# Matriz pequeña de Z-scores simulados: 50 genes x 20 muestras
make_small_zscores <- function() {
  withr::local_seed(1)
  mat <- matrix(stats::rnorm(50 * 20), nrow = 50,
                dimnames = list(paste0("gene", 1:50), metadata_cleaned$sample_ID[1:20]))
  t(scale(t(mat)))
}

test_that("get_heatmap_mat returns Z-scores and drops zero-variance genes", {
  skip_if_not_installed("DESeq2")
  skip_if_not_installed("SummarizedExperiment")
  small_dds <- make_small_dds()
  mat <- suppressMessages(get_heatmap_mat(small_dds))

  expect_true(is.matrix(mat))
  expect_identical(colnames(mat), colnames(small_dds))
  expect_disjoint(rownames(mat), "gene1")
  expect_shape(mat, nrow = 1199L)
  expect_lt(max(abs(rowMeans(mat))), 1e-8)
  expect_equal(unname(apply(mat, 1, stats::sd)), rep(1, nrow(mat)), tolerance = 1e-8)
})

test_that("get_heatmap_mat works with fewer than 1000 genes", {
  skip_if_not_installed("DESeq2")
  skip_if_not_installed("SummarizedExperiment")
  small_dds <- make_small_dds(n_genes = 500)
  mat <- suppressMessages(get_heatmap_mat(small_dds))
  expect_shape(mat, dim = c(499L, 6L))
  expect_lt(max(abs(rowMeans(mat))), 1e-8)
})

test_that("get_heatmap_mat orders the columns with sample_order", {
  skip_if_not_installed("DESeq2")
  skip_if_not_installed("SummarizedExperiment")
  small_dds <- make_small_dds()
  new_order <- rev(colnames(small_dds))
  mat <- suppressMessages(get_heatmap_mat(small_dds, sample_order = new_order))
  expect_identical(colnames(mat), new_order)
})

test_that("get_heatmap_mat works on one cell type of dds", {
  skip_if_not_installed("DESeq2")
  skip_if_not_installed("SummarizedExperiment")
  skip_if_offline()
  dds <- download_data("dds")
  mo <- dds[, dds$Cell_type == "monocyte"]
  DESeq2::design(mo) <- ~ Group
  mat <- suppressMessages(get_heatmap_mat(mo))
  expect_shape(mat, ncol = 33L)
  expect_in(rownames(mat), rownames(dds))
})

test_that("create_expression_heatmap returns a ComplexHeatmap object", {
  skip_if_not_installed("ComplexHeatmap")
  mat <- make_small_zscores()
  ht <- create_expression_heatmap(mat, color = "black")

  expect_s4_class(ht, "Heatmap")
  expect_identical(dim(ht@matrix), dim(mat))
  expect_identical(ht@name, "Normalized gene\nexpression (Z-score)")
  expect_s4_class(ht@right_annotation, "HeatmapAnnotation")
})

test_that("create_expression_heatmap splits columns and can be drawn and stacked", {
  skip_if_not_installed("ComplexHeatmap")
  mat <- make_small_zscores()
  group <- metadata_cleaned$Group[1:20]
  ht_mo <- create_expression_heatmap(mat, color = "black", split = group)
  ht_dc <- create_expression_heatmap(mat, color = "palevioletred", split = group)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(ComplexHeatmap::draw(ht_mo))
  # todos los heatmaps comparten el mismo nombre de leyenda; ComplexHeatmap avisa
  expect_no_error(suppressWarnings(ComplexHeatmap::draw(ComplexHeatmap::`%v%`(ht_mo, ht_dc))))
})

test_that("create_expression_heatmap works with a matrix without row names", {
  skip_if_not_installed("ComplexHeatmap")
  mat <- unname(make_small_zscores())
  ht <- create_expression_heatmap(mat, color = "black")
  expect_identical(ht@right_annotation@anno_list$m@fun@n, 50L)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(ComplexHeatmap::draw(ht))
})

test_that("create_heatmap is a deprecated alias", {
  skip_if_not_installed("ComplexHeatmap")
  mat <- make_small_zscores()
  expect_warning(ht <- create_heatmap(mat, color = "black", common_names = rownames(mat)),
                 "create_expression_heatmap")
  expect_s4_class(ht, "Heatmap")
})

test_that("get_heatmap_mat checks dds_object and sample_order", {
  skip_if_not_installed("DESeq2")
  skip_if_not_installed("SummarizedExperiment")
  small_dds <- make_small_dds()
  expect_snapshot(error = TRUE, {
    get_heatmap_mat(matrix(1:4, 2))
    get_heatmap_mat(small_dds, sample_order = c("S1", "S9"))
  })
})

test_that("create_expression_heatmap checks its arguments", {
  skip_if_not_installed("ComplexHeatmap")
  mat <- make_small_zscores()
  expect_snapshot(error = TRUE, {
    create_expression_heatmap(list(1, 2), color = "black")
    create_expression_heatmap(mat, color = c("red", "blue"))
    create_expression_heatmap(mat, color = "black", split = 1:3)
    create_expression_heatmap(mat, color = "black", use_raster_flag = "yes")
  })
  # un data frame numérico se convierte en matriz
  expect_s4_class(create_expression_heatmap(as.data.frame(mat), color = "black"), "Heatmap")
})
