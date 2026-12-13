# --------- process_go (function) / REDUCE GO TERMS by file -----------------
#' Process GO Enrichment Result from a Single File
#'
#' Load and analyze a single \code{.RData} file containing GO enrichment results
#' from either UP or DOWN regulated genes. Includes validation, semantic
#' similarity reduction, merging metadata, and plotting.
#'
#' @param f Character. Path to the \code{.RData} file (must include full or
#'   relative path), named \code{UP_GO_<name>.RData} or
#'   \code{DOWN_GO_<name>.RData}; \code{<name>} is used in the output files.
#'   The file must contain exactly one data frame with the columns
#'   \code{go_id}, \code{term} and \code{p.adjust}; otherwise it is skipped
#'   with a message.
#' @param direction Character. Either \code{"UP"} or \code{"DOWN"} to specify
#'   the type of enrichment.
#' @param outdir Character. Existing directory to save the \code{.RData}
#'   output files.
#' @param figdir Character. Existing directory to save the PNG plots.
#' @param min_terms Integer, \code{> 0}. Minimum number of unique GO terms;
#'   datasets with fewer terms are skipped. Default \code{40}.
#' @param threshold Numeric between 0 and 1. Similarity threshold passed to
#'   \code{rrvgo::reduceSimMatrix()}; higher values group fewer terms. Default
#'   \code{0.7}.
#' @param width,height Numeric, \code{> 0}. Size of the bar plot, in
#'   centimeters. Default \code{30} x \code{25}.
#' @param dpi Numeric, \code{> 0}. Resolution of the bar plot, in dots per
#'   inch. Default \code{300}.
#' @param semdata Optional information content of GO:BP, made with
#'   \code{GOSemSim::godata(annoDb = "org.Hs.eg.db", ont = "BP")}. It takes
#'   several seconds to compute and is always the same, so pass it when you call
#'   \code{process_go()} several times (\code{\link{reduce_go_terms}()} does
#'   it for you). Default \code{NULL}, computed for each file.
#'
#' @details Requires the Bioconductor packages \pkg{rrvgo}, \pkg{GOSemSim} and
#'   \pkg{org.Hs.eg.db}. Datasets with fewer than \code{min_terms} unique GO
#'   terms are skipped. The input table is joined with the output of
#'   \pkg{rrvgo} by GO ID, so terms whose name differs between your table and
#'   \pkg{GO.db} are kept.
#'
#' @section Messages:
#'   The function reports each step with messages. To silence them (including
#'   those of \pkg{rrvgo} and \pkg{GOSemSim}), set
#'   \code{options(GeneExprLupusMx.quiet = TRUE)}. Warnings and errors are
#'   still shown.
#'
#' @return Invisibly, \code{NULL}. Saves four files, where \code{<name>} comes
#'   from the name of \code{f}:
#'   \itemize{
#'     \item In \code{outdir},
#'     \code{reducedTerms_simMatrix_<direction>_<name>.RData}:
#'       the objects \code{reducedTerms} (output of
#'       \code{rrvgo::reduceSimMatrix()}) and \code{simMatrix}.
#'     \item In \code{outdir},
#'     \code{geneListAndGOterms_<direction>_<name>.RData}:
#'       the object \code{joined_data}, the input table with the parent term
#'       of each GO term.
#'     \item In \code{figdir}, \code{GOTerm_<direction>_Treemap_<name>.png}:
#'       treemap of the parent terms.
#'     \item In \code{figdir}, \code{GOTerm_<direction>_ReducedBar_<name>.png}:
#'       bar plot with the number of terms of the 50 largest parent terms.
#'   }
#'   Skipped datasets save nothing.
#'
#' @seealso \code{\link{reduce_go_terms}} for batch processing of multiple
#'   enrichment files.
#'
#' @examples
#' \donttest{
#' if (all(vapply(c("rrvgo", "org.Hs.eg.db", "dplyr", "ggplot2"),
#'                requireNamespace, logical(1), quietly = TRUE))) {
#'   # Enrichment table with the columns go_id, term and p.adjust
#'   go_bp <- go_celltype_results[go_celltype_results$query == "SLE_UP_moDC" &
#'                                  go_celltype_results$source == "GO:BP", ]
#'   go_bp <- head(go_bp[order(go_bp$p_value), ], 60)
#'   go_table <- data.frame(go_id = go_bp$term_id, term = go_bp$term_name,
#'                          p.adjust = go_bp$p_value)
#'
#'   go_dir <- file.path(tempdir(), "process_go_example")
#'   dir.create(go_dir, showWarnings = FALSE)
#'   f <- file.path(go_dir, "UP_GO_SLE_moDC.RData")
#'   save(go_table, file = f)
#'
#'   process_go(f, direction = "UP", outdir = go_dir, figdir = go_dir)
#'   list.files(go_dir)
#' }
#' }
#'
#' @export
process_go <- function(
  f,
  direction = c("UP", "DOWN"),
  outdir,
  figdir,
  min_terms = 40,
  threshold = 0.7,
  width = 30,
  height = 25,
  dpi = 300,
  semdata = NULL
) {
  rlang::check_installed(
    c("rrvgo", "GOSemSim", "org.Hs.eg.db", "dplyr", "ggplot2"),
    reason = "to use `process_go()`."
  )
  direction <- match.arg(direction)
  if (!is.character(f) || length(f) != 1 || !file.exists(f)) {
    stop(
      "`f` must be the path of an existing .RData file. Not found: ",
      toString(f),
      ".",
      call. = FALSE
    )
  }
  for (d in c("outdir", "figdir")) {
    path <- get(d)
    if (!is.character(path) || length(path) != 1 || !dir.exists(path)) {
      stop(
        "`",
        d,
        "` must be an existing directory. Not found: ",
        toString(path),
        ". Create it with dir.create().",
        call. = FALSE
      )
    }
  }
  for (arg in c("min_terms", "width", "height", "dpi")) {
    x <- get(arg)
    if (!is.numeric(x) || length(x) != 1 || is.na(x) || x <= 0) {
      stop("`", arg, "` must be a single number > 0.", call. = FALSE)
    }
  }
  if (
    !is.numeric(threshold) ||
      length(threshold) != 1 ||
      is.na(threshold) ||
      threshold < 0 ||
      threshold > 1
  ) {
    stop("`threshold` must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!is.null(semdata) && !inherits(semdata, "GOSemSimDATA")) {
    stop(
      "`semdata` must be made with ",
      "GOSemSim::godata(annoDb = \"org.Hs.eg.db\", ont = \"BP\").",
      call. = FALSE
    )
  }
  plot_name <- gsub(
    paste0("^", direction, "_GO_(.+)\\.RData$"),
    "\\1",
    basename(f)
  )

  # options(GeneExprLupusMx.quiet = TRUE) silences all the messages of the steps
  run <- if (isTRUE(getOption("GeneExprLupusMx.quiet"))) {
    suppressMessages
  } else {
    force
  }
  run({
    message("\n------------------------------------")
    message("Dataset: ", plot_name)
    message("------------------------------------")

    bar_data <- read_go_file(f, min_terms)
    reduced <- if (!is.null(bar_data)) {
      reduce_go_similarity(bar_data, plot_name, threshold, semdata)
    }
    if (!is.null(reduced)) {
      save_reduced_go(bar_data, reduced, direction, plot_name, outdir)
      plot_reduced_go(
        reduced$reducedTerms,
        direction,
        plot_name,
        figdir,
        width = width,
        height = height,
        dpi = dpi
      )
    }
  })
  invisible(NULL)
}

# Carga un .RData con una sola tabla de enriquecimiento y quita los go_id
# vacíos o repetidos. Regresa NULL (con un mensaje) si no se puede analizar.
#' @noRd
read_go_file <- function(f, min_terms = 40) {
  env <- new.env() # entorno aparte, sin contaminar el resto
  load(f, envir = env)
  obj_names <- ls(env)
  if (length(obj_names) != 1) {
    stop(
      "The file must contain exactly one object. Found: ",
      toString(obj_names),
      call. = FALSE
    )
  }

  bar_data <- env[[obj_names]]
  if (!is.data.frame(bar_data)) {
    message("The object in the file is not a data frame. Skipping file: ", f)
    return(NULL)
  }
  missing_cols <- setdiff(c("go_id", "term", "p.adjust"), colnames(bar_data))
  if (length(missing_cols) > 0) {
    message(
      "Missing column(s) ",
      toString(missing_cols),
      ". Skipping file: ",
      f
    )
    return(NULL)
  }

  bar_data <- bar_data[!is.na(bar_data$go_id) & !duplicated(bar_data$go_id), ]
  if (nrow(bar_data) < min_terms) {
    message("Dataset has fewer than ", min_terms, " unique GO terms. Skipping.")
    return(NULL)
  }
  bar_data
}

# Agrupa los términos GO por similitud semántica (rrvgo). Regresa
# list(simMatrix, reducedTerms) o NULL (con un mensaje) si falla.
#' @noRd
reduce_go_similarity <- function(
  bar_data,
  plot_name,
  threshold = 0.7,
  semdata = NULL
) {
  message("Create simMatrix")
  if (is.null(semdata)) {
    semdata <- GOSemSim::godata(annoDb = "org.Hs.eg.db", ont = "BP")
  }
  simMatrix <- tryCatch(
    rrvgo::calculateSimMatrix(
      bar_data$go_id,
      orgdb = "org.Hs.eg.db",
      ont = "BP",
      method = "Rel",
      semdata = semdata
    ),
    error = function(e) {
      message("Failed to calculate simMatrix: ", e$message)
      NULL
    }
  )
  if (!is.matrix(simMatrix)) {
    message("Invalid simMatrix structure. Skipping dataset: ", plot_name)
    return(NULL)
  }

  message("Reduce semantic similarity")
  scores <- stats::setNames(-log10(bar_data$p.adjust), bar_data$go_id)
  reducedTerms <- tryCatch(
    rrvgo::reduceSimMatrix(
      simMatrix,
      scores,
      threshold = threshold,
      orgdb = "org.Hs.eg.db"
    ),
    error = function(e) {
      message("reduceSimMatrix() failed: ", e$message)
      NULL
    }
  )
  if (is.null(reducedTerms)) {
    message("No reduced terms could be computed.")
    return(NULL)
  }
  list(
    simMatrix = simMatrix,
    reducedTerms = reducedTerms[reducedTerms$size != 0, ]
  )
}

# Guarda los términos reducidos y su unión con la tabla original
#' @noRd
save_reduced_go <- function(bar_data, reduced, direction, plot_name, outdir) {
  reducedTerms <- reduced$reducedTerms
  simMatrix <- reduced$simMatrix
  suffix <- paste0(direction, "_", plot_name, ".RData")
  save(
    reducedTerms,
    simMatrix,
    file = file.path(outdir, paste0("reducedTerms_simMatrix_", suffix))
  )

  message("Merge metadata")
  # join by GO ID: the term names of g:Profiler and GO.db do not always match;
  # the name kept is the one of the input table
  joined_data <- dplyr::left_join(
    bar_data,
    reducedTerms[, names(reducedTerms) != "term"],
    by = c("go_id" = "go")
  )
  joined_data <- joined_data[!is.na(joined_data$parentTerm), ]
  save(
    joined_data,
    file = file.path(outdir, paste0("geneListAndGOterms_", suffix))
  )
}

# Guarda el treemap y la gráfica de barras de los términos padre
#' @noRd
plot_reduced_go <- function(
  reducedTerms,
  direction,
  plot_name,
  figdir,
  width = 30,
  height = 25,
  dpi = 300
) {
  message("Save treemap plot")
  save_treemap(
    reducedTerms,
    file.path(
      figdir,
      paste0("GOTerm_", direction, "_Treemap_", plot_name, ".png")
    )
  )

  df <- dplyr::summarise(
    dplyr::group_by(reducedTerms, parentTerm),
    count = dplyr::n()
  )
  df <- dplyr::arrange(df, dplyr::desc(count))

  bar_plot <- ggplot2::ggplot(
    utils::head(df, 50),
    ggplot2::aes(x = stats::reorder(parentTerm, count), y = count)
  ) +
    ggplot2::geom_bar(
      stat = "identity",
      fill = if (direction == "UP") "firebrick" else "dodgerblue"
    ) +
    ggplot2::labs(x = "Parent Terms", y = "Number of similar terms") +
    ggplot2::coord_flip() +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white"),
      panel.background = ggplot2::element_rect(fill = "white")
    )

  ggplot2::ggsave(
    filename = file.path(
      figdir,
      paste0("GOTerm_", direction, "_ReducedBar_", plot_name, ".png")
    ),
    plot = bar_plot,
    width = width,
    height = height,
    units = "cm",
    dpi = dpi
  )
}

# Dibuja el treemap de rrvgo en un PNG; el dispositivo se cierra aunque falle
#' @noRd
save_treemap <- function(reducedTerms, path) {
  grDevices::png(filename = path)
  on.exit(grDevices::dev.off(), add = TRUE)
  rrvgo::treemapPlot(reducedTerms)
}


# --------- reduce_go_terms (function) / REDUCE GO TERMS----------------------
#' Batch Reduce and Visualize GO Terms Across Multiple Datasets
#'
#' Applies semantic similarity reduction to GO enrichment results from a batch
#' of \code{.RData} files (both UP and DOWN regulated genes). For each dataset,
#' it invokes \code{\link{process_go}} to reduce redundancy, merge metadata, and
#' generate visualizations.
#'
#' This wrapper function automates analysis across multiple files following the
#' naming pattern \code{UP_GO_<name>.RData} or \code{DOWN_GO_<name>.RData},
#' typically produced by GO enrichment pipelines.
#'
#' @param indir Character. Existing input directory containing GO enrichment
#'   \code{.RData} files. Expected filenames follow the pattern
#'   \code{UP_GO_<name>.RData} and \code{DOWN_GO_<name>.RData}; other files
#'   are ignored.
#' @param outdir Character. Existing output directory to save reduced GO term
#'   \code{.RData} files.
#' @param figdir Character. Existing directory to save output plots (treemaps
#'   and bar plots).
#' @inheritParams process_go
#'
#' @details For each file, the function:
#' \itemize{
#'   \item Loads the GO enrichment result.
#'   \item Filters invalid, duplicated, or missing GO IDs.
#'   \item Skips datasets with fewer than \code{min_terms} unique GO terms
#'     (40 by default).
#'   \item Computes semantic similarity with \code{rrvgo::calculateSimMatrix()}
#'     using the "Rel" method.
#'   \item Reduces terms via \code{rrvgo::reduceSimMatrix()} with a similarity
#'     \code{threshold} (0.7 by default).
#'   \item Saves both the reduced term object and merged gene-GO mapping.
#'   \item Generates treemap and bar plots showing parent GO categories.
#' }
#' Internal errors in similarity computation are caught with \code{tryCatch()}
#' to allow uninterrupted batch processing across datasets.
#'
#' The information content of GO:BP (\code{GOSemSim::godata()}), which takes
#' several seconds, is computed once and reused for every file.
#'
#' Requires the Bioconductor packages \pkg{rrvgo}, \pkg{GOSemSim} and
#' \pkg{org.Hs.eg.db}.
#'
#' @section Messages:
#'   To silence the messages of every step, set
#'   \code{options(GeneExprLupusMx.quiet = TRUE)}. Warnings and errors are
#'   still shown.
#'
#' @return Invisibly, \code{NULL}. Saves four files per dataset in
#'   \code{outdir} and \code{figdir} (see \code{\link{process_go}()}). If
#'   \code{indir} has no \code{UP_GO_*.RData} or \code{DOWN_GO_*.RData} files,
#'   it shows a message and saves nothing.
#'
#' @seealso \code{\link{process_go}} for analyzing individual files.
#'
#' @examples
#' \donttest{
#' if (all(vapply(c("rrvgo", "org.Hs.eg.db", "dplyr", "ggplot2"),
#'                requireNamespace, logical(1), quietly = TRUE))) {
#'   indir <- file.path(tempdir(), "reduce_go_terms_example")
#'   dir.create(indir, showWarnings = FALSE)
#'
#'   # One file per enrichment result, named UP_GO_<name>.RData or
#'   # DOWN_GO_<name>.RData
#'   for (q in c("SLE_UP_moDC", "SLE_DOWN_moDC")) {
#'     go_bp <- go_celltype_results[go_celltype_results$query == q &
#'                                    go_celltype_results$source == "GO:BP", ]
#'     go_bp <- head(go_bp[order(go_bp$p_value), ], 60)
#'     go_table <- data.frame(go_id = go_bp$term_id, term = go_bp$term_name,
#'                            p.adjust = go_bp$p_value)
#'     direction <- if (grepl("_UP_", q, fixed = TRUE)) "UP" else "DOWN"
#'     f <- file.path(indir, paste0(direction, "_GO_moDC.RData"))
#'     save(go_table, file = f)
#'   }
#'
#'   # outdir and figdir must exist
#'   outdir <- file.path(tempdir(), "reduce_go_terms_results")
#'   dir.create(outdir, showWarnings = FALSE)
#'   reduce_go_terms(indir = indir, outdir = outdir, figdir = outdir)
#'   list.files(outdir) # four files per dataset
#' }
#' }
#'
#' @export
reduce_go_terms <- function(
  indir,
  outdir,
  figdir,
  min_terms = 40,
  threshold = 0.7,
  width = 30,
  height = 25,
  dpi = 300
) {
  if (!is.character(indir) || length(indir) != 1 || !dir.exists(indir)) {
    stop(
      "`indir` must be an existing directory. Not found: ",
      toString(indir),
      ".",
      call. = FALSE
    )
  }
  files_up <- list.files(
    indir,
    pattern = "^UP_GO_(.+)\\.RData$",
    full.names = TRUE
  )
  files_down <- list.files(
    indir,
    pattern = "^DOWN_GO_(.+)\\.RData$",
    full.names = TRUE
  )
  run <- if (isTRUE(getOption("GeneExprLupusMx.quiet"))) {
    suppressMessages
  } else {
    force
  }
  if (length(files_up) + length(files_down) == 0) {
    run(message(
      "No UP_GO_*.RData or DOWN_GO_*.RData files found in ",
      indir,
      "."
    ))
    return(invisible(NULL))
  }
  rlang::check_installed(
    c("rrvgo", "GOSemSim", "org.Hs.eg.db", "dplyr", "ggplot2"),
    reason = "to use `reduce_go_terms()`."
  )
  # computed once: it takes several seconds and is the same for every file
  semdata <- run(GOSemSim::godata(annoDb = "org.Hs.eg.db", ont = "BP"))

  # Process both UP and DOWN datasets using process_go()
  for (f in files_up) {
    process_go(
      f = f,
      direction = "UP",
      outdir = outdir,
      figdir = figdir,
      min_terms = min_terms,
      threshold = threshold,
      width = width,
      height = height,
      dpi = dpi,
      semdata = semdata
    )
  }
  for (f in files_down) {
    process_go(
      f = f,
      direction = "DOWN",
      outdir = outdir,
      figdir = figdir,
      min_terms = min_terms,
      threshold = threshold,
      width = width,
      height = height,
      dpi = dpi,
      semdata = semdata
    )
  }
  invisible(NULL)
}

utils::globalVariables(c("parentTerm", "count"))
