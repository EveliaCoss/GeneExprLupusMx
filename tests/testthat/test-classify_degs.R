# Pruebas de classify_degs() y plot_volcano()

small_res <- function() {
  data.frame(gene = paste0("g", 1:6),
             log2FoldChange = c(2, 1, -1.5, 3, 0.2, -4),
             padj = c(0.01, 0.04, 0.001, 0.2, 0.01, NA))
}

test_that("classify_degs labels genes with both thresholds and drops NA padj", {
  res <- classify_degs(small_res())
  expect_identical(res$gene, paste0("g", 1:5))
  expect_identical(res$Expression,
                   c("Up-regulated", "Up-regulated", "Down-regulated", "Unchanged", "Unchanged"))
})

test_that("classify_degs uses lfc_threshold and padj_threshold", {
  expect_identical(classify_degs(small_res(), lfc_threshold = 0)$Expression[5], "Up-regulated")
  expect_identical(classify_degs(small_res(), padj_threshold = 0.02)$Expression[2], "Unchanged")
})

test_that("classify_degs gives the DEGs of lesson 3", {
  counts <- vapply(de_results, function(df) {
    e <- classify_degs(df)$Expression
    c(up = sum(e == "Up-regulated"), down = sum(e == "Down-regulated"))
  }, integer(2))
  expect_identical(unname(counts), matrix(c(37L, 0L, 4L, 40L, 4L, 12L), nrow = 2))
})

test_that("classify_degs requires log2FoldChange and padj", {
  expect_error(classify_degs(data.frame(padj = 0.01)), "must have the column\\(s\\): log2FoldChange")
})

test_that("plot_volcano returns a ggplot with the DEGs and labels", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrepel")
  p <- plot_volcano(small_res(), title = "test", n_labels = 1)
  expect_s3_class(p, "ggplot")
  expect_identical(levels(p$data$DEG),
                   c("Up-regulated (2)", "Down-regulated (1)", "Unchanged"))
  # una etiqueta por dirección: el gen con menor padj
  expect_setequal(p$layers[[4]]$data$gene, c("g1", "g3"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(print(p))
})

test_that("plot_volcano takes the genes from the row names, as in DESeq2::results()", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrepel")
  res <- small_res()
  rownames(res) <- res$gene
  res$gene <- NULL
  p <- plot_volcano(res, n_labels = 1)
  expect_setequal(p$layers[[4]]$data$gene, c("g1", "g3"))

  # sin columna gene ni nombres de fila: error
  expect_error(plot_volcano(small_res()[, -1]), "must have the column\\(s\\): gene")
})

test_that("classify_degs checks the thresholds and the column types", {
  expect_snapshot(error = TRUE, {
    classify_degs(small_res(), lfc_threshold = -1)
    classify_degs(small_res(), lfc_threshold = c(1, 2))
    classify_degs(small_res(), padj_threshold = 0)
    classify_degs(small_res(), padj_threshold = 2)
  })
  res <- small_res()
  res$log2FoldChange <- as.character(res$log2FoldChange)
  expect_snapshot(classify_degs(res), error = TRUE)
})

test_that("plot_volcano checks n_labels", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrepel")
  expect_snapshot(error = TRUE, {
    plot_volcano(small_res(), n_labels = -1)
    plot_volcano(small_res(), n_labels = "a")
  })
})
