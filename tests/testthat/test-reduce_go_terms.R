# Pruebas de process_go() y reduce_go_terms()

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

test_that("process_go reduces GO terms and saves results and plots", {
  skip_if_no_go_pkgs()
  dirs <- local_dirs()
  f <- save_go_file(dirs$indir, "UP_GO_SLE_moDC.RData")

  res <- suppressMessages(process_go(f, "UP", dirs$outdir, dirs$figdir))
  expect_null(res)
  expect_setequal(list.files(dirs$outdir),
                  c("reducedTerms_simMatrix_UP_SLE_moDC.RData",
                    "geneListAndGOterms_UP_SLE_moDC.RData"))
  expect_setequal(list.files(dirs$figdir),
                  c("GOTerm_UP_Treemap_SLE_moDC.png", "GOTerm_UP_ReducedBar_SLE_moDC.png"))

  env <- new.env()
  load(file.path(dirs$outdir, "reducedTerms_simMatrix_UP_SLE_moDC.RData"), envir = env)
  expect_true(is.matrix(env$simMatrix))
  expect_all_true(env$reducedTerms$size > 0)
  load(file.path(dirs$outdir, "geneListAndGOterms_UP_SLE_moDC.RData"), envir = env)
  expect_false(anyNA(env$joined_data$parentTerm))
  expect_contains(names(env$joined_data), c("go_id", "term", "p.adjust", "parentTerm"))
})

test_that("process_go validates direction and the file contents", {
  skip_if_no_go_pkgs()
  dirs <- local_dirs()
  f <- save_go_file(dirs$indir, "UP_GO_x.RData")
  expect_error(process_go(f, "LEFT", dirs$outdir, dirs$figdir), "should be one of")

  a <- data.frame(go_id = "GO:0006955")
  b <- a
  two <- file.path(dirs$indir, "UP_GO_two.RData")
  save(a, b, file = two)
  expect_error(suppressMessages(process_go(two, "UP", dirs$outdir, dirs$figdir)),
               "exactly one object")
})

test_that("process_go checks the file, the folders and the numbers", {
  skip_if_no_go_pkgs()
  dirs <- local_dirs()
  f <- save_go_file(dirs$indir, "UP_GO_x.RData")
  expect_snapshot(error = TRUE, {
    process_go("missing.RData", "UP", dirs$outdir, dirs$figdir)
    process_go(f, "UP", "missing_dir", dirs$figdir)
    process_go(f, "UP", dirs$outdir, "missing_dir")
    process_go(f, "UP", dirs$outdir, dirs$figdir, min_terms = 0)
    process_go(f, "UP", dirs$outdir, dirs$figdir, dpi = "high")
    process_go(f, "UP", dirs$outdir, dirs$figdir, threshold = 2)
  })
})

test_that("reduce_go_terms checks indir and tells when there are no files", {
  skip_if_no_go_pkgs()
  dirs <- local_dirs()
  expect_snapshot(reduce_go_terms("missing_dir", dirs$outdir, dirs$figdir), error = TRUE)
  expect_snapshot(res <- reduce_go_terms(dirs$indir, dirs$outdir, dirs$figdir),
                  transform = function(x) gsub(dirs$indir, "<indir>", x, fixed = TRUE))
  expect_null(res)
})

test_that("process_go skips files without the required columns or with few GO terms", {
  skip_if_no_go_pkgs()
  dirs <- local_dirs()
  no_id <- data.frame(term = "immune response", p.adjust = 0.01)
  not_df <- c("GO:0006955", "GO:0045087")
  f_not_df <- file.path(dirs$indir, "UP_GO_notdf.RData")
  save(not_df, file = f_not_df)
  expect_snapshot(
    process_go(f_not_df, "UP", dirs$outdir, dirs$figdir),
    transform = function(x) gsub(dirs$indir, "<indir>", x, fixed = TRUE)
  )
  f_no_id <- file.path(dirs$indir, "UP_GO_noid.RData")
  save(no_id, file = f_no_id)
  expect_snapshot(
    res <- process_go(f_no_id, "UP", dirs$outdir, dirs$figdir),
    transform = function(x) gsub(dirs$indir, "<indir>", x, fixed = TRUE)
  )
  expect_null(res)

  f_few <- save_go_file(dirs$indir, "DOWN_GO_few.RData", n = 10)
  expect_snapshot(process_go(f_few, "DOWN", dirs$outdir, dirs$figdir))
  expect_length(list.files(dirs$outdir), 0)
  expect_length(list.files(dirs$figdir), 0)
})

test_that("process_go uses min_terms, threshold and the plot size", {
  skip_if_no_go_pkgs()
  dirs <- local_dirs()
  f <- save_go_file(dirs$indir, "UP_GO_small.RData", n = 10)
  # con min_terms = 5, un archivo con 10 términos ya no se omite
  suppressMessages(process_go(f, "UP", dirs$outdir, dirs$figdir, min_terms = 5,
                              threshold = 0.9, width = 10, height = 8, dpi = 72))
  expect_length(list.files(dirs$outdir), 2)
  bar <- file.path(dirs$figdir, "GOTerm_UP_ReducedBar_small.png")
  expect_true(file.exists(bar))
  # 10 x 8 cm a 72 dpi: unos 283 x 227 píxeles (ancho y alto están en los
  # bytes 17 a 24 del encabezado del PNG)
  hdr <- as.integer(readBin(bar, "raw", 24))
  px <- c(sum(hdr[17:20] * 256^(3:0)), sum(hdr[21:24] * 256^(3:0)))
  expect_equal(px, round(c(10, 8) / 2.54 * 72), tolerance = 0.01)
})

test_that("process_go skips GO IDs that are not in org.Hs.eg.db", {
  skip_if_no_go_pkgs()
  dirs <- local_dirs()
  bad <- data.frame(go_id = sprintf("GO:99%05d", 1:45), term = paste("term", 1:45),
                    p.adjust = 0.01)
  f <- file.path(dirs$indir, "UP_GO_bad.RData")
  save(bad, file = f)
  # rrvgo avisa "No terms were found in orgdb for BP" porque los GO IDs no existen
  expect_snapshot(suppressWarnings(process_go(f, "UP", dirs$outdir, dirs$figdir)))
  expect_length(list.files(dirs$outdir), 0)
})

test_that("reduce_go_terms processes every UP_GO_ and DOWN_GO_ file in a folder", {
  skip_if_no_go_pkgs()
  dirs <- local_dirs()
  save_go_file(dirs$indir, "UP_GO_first.RData", n = 10)
  save_go_file(dirs$indir, "DOWN_GO_second.RData", n = 10)
  save_go_file(dirs$indir, "other_file.RData", n = 10)

  # el snapshot muestra que se procesan first y second, pero no other_file
  expect_snapshot(res <- reduce_go_terms(dirs$indir, dirs$outdir, dirs$figdir))
  expect_null(res)
})

test_that("processGO and Reduce_GOTerm are deprecated aliases", {
  skip_if_no_go_pkgs()
  dirs <- local_dirs()
  f <- save_go_file(dirs$indir, "UP_GO_old.RData", n = 10)
  expect_warning(suppressMessages(processGO(f, "UP", dirs$outdir, dirs$figdir)),
                 "process_go")
  expect_warning(suppressMessages(Reduce_GOTerm(dirs$indir, dirs$outdir, dirs$figdir)),
                 "reduce_go_terms")
})

test_that("reduce_go_similarity returns NULL with a message if rrvgo fails", {
  skip_if_no_go_pkgs()
  bar_data <- data.frame(go_id = c("GO:0006955", "GO:0045087"), p.adjust = c(0.01, 0.02))

  local_mocked_bindings(calculateSimMatrix = function(...) stop("boom"), .package = "rrvgo")
  expect_snapshot(res <- reduce_go_similarity(bar_data, "test", semdata = "mocked"))
  expect_null(res)
})

test_that("reduce_go_similarity returns NULL with a message if the reduction fails", {
  skip_if_no_go_pkgs()
  bar_data <- data.frame(go_id = c("GO:0006955", "GO:0045087"), p.adjust = c(0.01, 0.02))
  sim <- matrix(c(1, 0, 0, 1), 2, dimnames = list(bar_data$go_id, bar_data$go_id))

  local_mocked_bindings(calculateSimMatrix = function(...) sim,
                        reduceSimMatrix = function(...) stop("boom"), .package = "rrvgo")
  expect_snapshot(res <- reduce_go_similarity(bar_data, "test", semdata = "mocked"))
  expect_null(res)
})

test_that("process_go joins by GO ID and keeps terms whose name differs from GO.db", {
  skip_if_no_go_pkgs()
  dirs <- local_dirs()
  f <- save_go_file(dirs$indir, "UP_GO_names.RData")
  load(f)
  # el nombre de g:Profiler no siempre coincide con el de GO.db
  go_table$term[1] <- "a term name that is not in GO.db"
  save(go_table, file = f)
  suppressMessages(suppressWarnings(process_go(f, "UP", dirs$outdir, dirs$figdir)))
  env <- new.env()
  load(file.path(dirs$outdir, "geneListAndGOterms_UP_names.RData"), envir = env)
  expect_contains(env$joined_data$go_id, go_table$go_id[1])
  expect_contains(env$joined_data$term, "a term name that is not in GO.db")
  expect_false(anyNA(env$joined_data$parentTerm))
})

test_that("process_go reuses semdata and gives the same result", {
  skip_if_no_go_pkgs()
  dirs <- local_dirs()
  f <- save_go_file(dirs$indir, "UP_GO_sem.RData")
  semdata <- suppressMessages(GOSemSim::godata(annoDb = "org.Hs.eg.db", ont = "BP"))
  read_reduced <- function() {
    env <- new.env()
    load(file.path(dirs$outdir, "reducedTerms_simMatrix_UP_sem.RData"), envir = env)
    env$reducedTerms
  }
  suppressMessages(suppressWarnings(process_go(f, "UP", dirs$outdir, dirs$figdir)))
  computed <- read_reduced()
  suppressMessages(suppressWarnings(
    process_go(f, "UP", dirs$outdir, dirs$figdir, semdata = semdata)
  ))
  expect_identical(read_reduced(), computed)
  expect_snapshot(process_go(f, "UP", dirs$outdir, dirs$figdir, semdata = "x"), error = TRUE)
})

test_that("options(GeneExprLupusMx.quiet = TRUE) silences the messages", {
  skip_if_no_go_pkgs()
  dirs <- local_dirs()
  withr::local_options(GeneExprLupusMx.quiet = TRUE)
  save_go_file(dirs$indir, "UP_GO_quiet.RData")
  expect_no_message(suppressWarnings(reduce_go_terms(dirs$indir, dirs$outdir, dirs$figdir)))
  expect_length(list.files(dirs$outdir), 2)
  expect_length(list.files(dirs$figdir), 2)
  empty <- withr::local_tempdir()
  expect_no_message(reduce_go_terms(empty, dirs$outdir, dirs$figdir))
})
