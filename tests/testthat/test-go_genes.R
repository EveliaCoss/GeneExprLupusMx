# Pruebas de expand_go_genes() y gene_processes()

small_go <- function() {
  data.frame(query = c("q1", "q1", "q2"), source = c("REAC", "GO:BP", "REAC"),
             term_name = c("small", "bp", "big"), term_size = c(5L, 50L, 100L),
             intersection = c("A,B", "A", "B,C"))
}

test_that("expand_go_genes gives one row per term and gene", {
  long <- expand_go_genes(small_go())
  expect_identical(long$gene, c("A", "B", "A", "B", "C"))
  expect_identical(long$term_name, c("small", "small", "bp", "big", "big"))
  expect_disjoint(names(long), "intersection")
  expect_identical(expand_go_genes(small_go(), sources = "GO:BP")$gene, "A")
})

test_that("gene_processes picks the smallest and the largest term of each gene", {
  res <- gene_processes(small_go(), sources = "REAC")
  expect_identical(res$gene, c("A", "B", "C"))
  expect_identical(res$specific_process, c("small", "small", "big"))
  expect_identical(res$parent_process, c("small", "big", "big"))
})

test_that("gene_processes summarizes separately by the columns in `by`", {
  res <- gene_processes(small_go(), by = "source")
  expect_identical(res$source, c("GO:BP", "REAC", "REAC", "REAC"))
  expect_identical(res$gene, c("A", "A", "B", "C"))
})

test_that("gene_processes keeps the first term when two tie", {
  go <- small_go()
  go$term_size <- 10L
  expect_identical(gene_processes(go, sources = "REAC")$parent_process, c("small", "small", "big"))
})

test_that("expand_go_genes and gene_processes check the columns", {
  expect_error(expand_go_genes(data.frame(source = "REAC")), "intersection")
  expect_error(gene_processes(small_go(), by = "Group"), "Group")
})

test_that("expand_go_genes warns about sources that are not in go_res", {
  expect_snapshot(long <- expand_go_genes(small_go(), sources = c("REAC", "GO:BPP")))
  expect_identical(unique(long$source), "REAC")
})
