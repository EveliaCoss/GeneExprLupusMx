# Funciones y objetos auxiliares de las pruebas. testthat carga los archivos
# helper-*.R antes de las pruebas, así cada archivo test-*.R solo tiene
# bloques test_that().

# --- classify_degs() y plot_volcano() (test-classify_degs.R)

small_res <- function() {
  data.frame(gene = paste0("g", 1:6),
             log2FoldChange = c(2, 1, -1.5, 3, 0.2, -4),
             padj = c(0.01, 0.04, 0.001, 0.2, 0.01, NA))
}

# --- datos del paquete (test-datasets.R)

sample_ids <- as.character(metadata_cleaned$sample_ID)

# genes de filtered_txi, en el mismo orden (las tablas de DE se calcularon con todos)
all_genes <- de_results$monocyte$gene

# --- download_data() (test-download_data.R)

# file:// URL de un .rds local con `x`
local_release <- function(x, env = parent.frame()) {
  f <- withr::local_tempfile(fileext = ".rds", .local_envir = env)
  saveRDS(x, f)
  path <- normalizePath(f, winslash = "/")
  paste0("file://", if (.Platform$OS.type == "windows") "/", path)
}

cache_file <- function(name) {
  file.path(tools::R_user_dir("GeneExprLupusMx", "cache"), "v0.1.0", paste0(name, ".rds"))
}

# --- expand_go_genes() y gene_processes() (test-go_genes.R)

small_go <- function() {
  data.frame(query = c("q1", "q1", "q2"), source = c("REAC", "GO:BP", "REAC"),
             term_name = c("small", "bp", "big"), term_size = c(5L, 50L, 100L),
             intersection = c("A,B", "A", "B,C"))
}

# --- get_heatmap_mat() y create_expression_heatmap() (test-heatmap.R)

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

# --- plot_gene_dots(), plot_lfc_heatmap() y plot_interaction() (test-plots.R)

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

# --- process_go() y reduce_go_terms() (test-reduce_go_terms.R)

skip_if_no_go_pkgs <- function() {
  for (p in c("rrvgo", "GOSemSim", "org.Hs.eg.db", "GO.db", "treemap", "dplyr", "ggplot2")) {
    skip_if_not_installed(p)
  }
}

# Guarda una tabla de enriquecimiento con las columnas que espera process_go()
save_go_file <- function(dir, file, n = 60) {
  d <- go_celltype_results[go_celltype_results$query == "SLE_UP_moDC" &
                             go_celltype_results$source == "GO:BP", ]
  d <- utils::head(d[order(d$p_value), ], n)
  go_table <- data.frame(go_id = d$term_id, term = d$term_name, p.adjust = d$p_value)
  path <- file.path(dir, file)
  save(go_table, file = path)
  path
}

local_dirs <- function(env = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = env)
  dirs <- file.path(root, c("in", "out", "fig"))
  for (d in dirs) dir.create(d)
  stats::setNames(as.list(dirs), c("indir", "outdir", "figdir"))
}
