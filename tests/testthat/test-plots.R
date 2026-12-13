# Pruebas de plot_gene_dots(), plot_lfc_heatmap() y plot_interaction()

# Matriz simulada: 3 genes x las 99 muestras de metadata_cleaned
make_sample_mat <- function() {
  withr::local_seed(1)
  ids <- as.character(metadata_cleaned$sample_ID)
  matrix(stats::rnorm(3 * 99), nrow = 3, dimnames = list(c("A", "B", "C"), ids))
}

draws_without_error <- function(p) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(print(p))
}

test_that("plot_gene_dots summarizes each gene by group", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("scales")
  mat <- make_sample_mat()
  p <- plot_gene_dots(mat, c("B", "A"))
  expect_s3_class(p, "ggplot")
  expect_shape(p$data, nrow = 2L * 6L) # 2 genes x 6 grupos (Group x Cell_type)
  expect_identical(levels(p$data$gene), c("B", "A"))

  sle_mo <- metadata_cleaned$Group == "SLE" & metadata_cleaned$Cell_type == "monocyte"
  row <- p$data[p$data$group == "SLE_monocyte" & p$data$gene == "A", ]
  expect_equal(row$mean_expression, mean(mat["A", sle_mo]))
  expect_equal(row$pct_expressed, 100 * mean(mat["A", sle_mo] > 0))
  draws_without_error(p)
})

test_that("plot_gene_dots orders groups and splits genes into panels", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("scales")
  levels <- c("SLE_tolDC", "Ctrl_tolDC", "SLE_moDC", "Ctrl_moDC", "SLE_monocyte", "Ctrl_monocyte")
  p <- plot_gene_dots(make_sample_mat(), c("A", "B", "C"), group_levels = levels,
                      gene_groups = factor(c(A = "UP", B = "DOWN", C = "UP"), levels = c("UP", "DOWN")))
  expect_identical(levels(p$data$group), levels)
  expect_identical(levels(p$data$gene_group), c("UP", "DOWN"))
  draws_without_error(p)
})

test_that("plot_gene_dots checks the genes and the samples", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("scales")
  mat <- make_sample_mat()
  expect_error(plot_gene_dots(mat, "Z"), "not found in the row names of the matrix: Z")
  colnames(mat)[1] <- "unknown"
  expect_error(plot_gene_dots(mat, "A"), "not in `sample_info\\$sample_ID`")
})

test_that("plot_lfc_heatmap has one row per comparison and one column per gene", {
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")
  lfc_mat <- matrix(c(1, -2, NA, 3, 0.5, -1), nrow = 3,
                    dimnames = list(c("A", "B", "C"), c("comp1", "comp2")))
  ht <- plot_lfc_heatmap(lfc_mat, genes = c("C", "A"), process = c("p1", "p2"))
  expect_s4_class(ht, "Heatmap")
  expect_identical(dimnames(ht@matrix), list(c("comp1", "comp2"), c("C", "A")))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(ComplexHeatmap::draw(ht))
  expect_error(plot_lfc_heatmap(lfc_mat, process = "p1"), "one value per gene \\(3\\), not 1")
})

test_that("plot_interaction shows the mean and standard error of each group", {
  skip_if_not_installed("ggplot2")
  mat <- make_sample_mat()
  p <- plot_interaction(mat, "A", x_levels = c("monocyte", "moDC", "tolDC"),
                        colors = c(Ctrl = "blue", SLE = "red"))
  expect_s3_class(p, "ggplot")
  expect_shape(p$data, nrow = 6L)
  expect_identical(levels(p$data$x), c("monocyte", "moDC", "tolDC"))

  z <- mat["A", metadata_cleaned$Group == "Ctrl" & metadata_cleaned$Cell_type == "moDC"]
  row <- p$data[p$data$group == "Ctrl" & p$data$x == "moDC", ]
  expect_equal(row$mean_z, mean(z))
  expect_equal(row$se, stats::sd(z) / sqrt(length(z)))
  expect_identical(p$labels$x, "Cell type")
  draws_without_error(p)
})

test_that("plot_interaction ignores samples that are not in the matrix", {
  skip_if_not_installed("ggplot2")
  mat <- make_sample_mat()[, metadata_cleaned$Cell_type == "monocyte"]
  p <- plot_interaction(mat, "B")
  expect_shape(p$data, nrow = 2L)
  expect_error(plot_interaction(mat, "Z"), "not found in the row names")
})

test_that("plot_gene_dots and plot_interaction check the order of the groups", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("scales")
  mat <- make_sample_mat()
  levels <- c("SLE_tolDC", "Ctrl_tolDC", "SLE_moDC", "ctrl_moDC", "SLE_monocyte", "Ctrl_monocyte")
  expect_snapshot(error = TRUE, {
    plot_gene_dots(mat, "A", group_levels = levels) # errata
    plot_gene_dots(mat, "A", group_levels = levels[-4]) # falta un grupo
    plot_interaction(mat, "A", x_levels = c("monocyte", "moDc", "tolDC"))
    plot_interaction(mat, "A", x_levels = c("monocyte", "moDC"))
  })
})

test_that("plot_gene_dots and plot_interaction check mat, gene and the colors", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("scales")
  mat <- make_sample_mat()
  expect_snapshot(error = TRUE, {
    plot_gene_dots(matrix(as.character(mat), 3, dimnames = dimnames(mat)), "A")
    plot_gene_dots(mat, c("A", "B"), gene_groups = c(A = "UP"))
    plot_interaction(matrix(as.character(mat), 3, dimnames = dimnames(mat)), "A")
    plot_interaction(mat, c("A", "B"))
    plot_interaction(mat, "A", colors = c(SLE = "red"))
  })
  # un data frame numérico se convierte en matriz
  expect_identical(plot_interaction(as.data.frame(mat), "A")$data,
                   plot_interaction(mat, "A")$data)
  expect_identical(plot_gene_dots(as.data.frame(mat), "A")$data,
                   plot_gene_dots(mat, "A")$data)
})

test_that("plot_lfc_heatmap checks its arguments", {
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")
  lfc_mat <- matrix(c(1, -2, NA, 3, 0.5, -1), nrow = 3,
                    dimnames = list(c("A", "B", "C"), c("x", "y")))
  expect_snapshot(error = TRUE, {
    plot_lfc_heatmap(list(1, 2))
    plot_lfc_heatmap(lfc_mat, process = c("p1", "p2", "p2"), process_levels = "p1")
    plot_lfc_heatmap(lfc_mat, row_annotation = "x")
    plot_lfc_heatmap(lfc_mat, row_split = c("a", "b", "c"))
    plot_lfc_heatmap(lfc_mat, col = 1:3)
    plot_lfc_heatmap(lfc_mat, process = c("p1", "p2", "p2"), title = c("a", "b", "c"))
    plot_lfc_heatmap(lfc_mat, title_rot = "90")
  })
  expect_s4_class(plot_lfc_heatmap(as.data.frame(lfc_mat)), "Heatmap")
  expect_s4_class(plot_lfc_heatmap(lfc_mat, col = c("blue", "white", "red")), "Heatmap")
})

test_that("plot_gene_dots uses a fixed color scale centered at zero", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("scales")
  dot_colors <- function(p) {
    b <- ggplot2::ggplot_build(p)
    stats::setNames(b$data[[1]]$colour, paste(p$data$group, p$data$gene))
  }
  mat <- make_sample_mat()
  sle_mo <- as.character(metadata_cleaned$sample_ID[metadata_cleaned$Group == "SLE" &
                                                      metadata_cleaned$Cell_type == "monocyte"])
  # solo medias positivas (como los ISG en monocitos de pacientes): todas rojas
  pos <- abs(mat[, sle_mo]) + 0.5
  info <- metadata_cleaned[metadata_cleaned$sample_ID %in% sle_mo, ]
  p <- plot_gene_dots(pos, c("A", "B", "C"), sample_info = info)
  rgb <- grDevices::col2rgb(dot_colors(p))
  expect_true(all(rgb["red", ] > rgb["blue", ]))

  # el mismo z-score tiene el mismo color con otros genes en la gráfica
  mat["C", ] <- mat["C", ] * 10
  c_ab <- dot_colors(plot_gene_dots(mat, c("A", "B")))
  c_abc <- dot_colors(plot_gene_dots(mat, c("A", "B", "C")))
  expect_identical(c_abc[names(c_ab)], c_ab)
})
