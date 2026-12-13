#' One row per gene and term of an enrichment table
#'
#' \pkg{gprofiler2} enrichment tables (such as \code{\link{go_results}}) have
#' one row per term, and the genes of each term in a single column
#' (\code{intersection}), separated by commas. This function splits that column
#' to get one row per term and gene, to go from "term -> genes" to "gene ->
#' terms".
#'
#' @param go_res A data frame with the columns \code{source} and
#'   \code{intersection}, as returned by \code{gprofiler2::gost(evcodes =
#'   TRUE)}.
#' @param sources Optional character vector of databases (values of
#'   \code{source}) to keep, for example \code{"REAC"} or \code{"GO:BP"}. A
#'   warning lists the ones that are not in \code{go_res}. Default
#'   \code{NULL}, all.
#'
#' @return A data frame with the columns of \code{go_res}, except
#'   \code{intersection}, and a new column \code{gene}.
#'
#' @seealso \code{\link{gene_processes}()} to summarize the terms of each gene.
#'
#' @examples
#' # databases available in the table, the values accepted by `sources`
#' unique(go_results$source)
#'
#' reac <- expand_go_genes(go_results, sources = "REAC")
#' head(reac[, c("query", "term_name", "gene")])
#'
#' @export
expand_go_genes <- function(go_res, sources = NULL) {
  check_columns(go_res, c("source", "intersection"), "go_res")
  if (!is.null(sources)) {
    missing_sources <- setdiff(sources, go_res$source)
    if (length(missing_sources) > 0) {
      warning(
        "Source(s) not found in `go_res$source`: ",
        toString(missing_sources),
        ". Available: ",
        toString(sort(unique(go_res$source))),
        ".",
        call. = FALSE
      )
    }
    go_res <- go_res[go_res$source %in% sources, , drop = FALSE]
  }
  genes <- strsplit(as.character(go_res$intersection), ",", fixed = TRUE)
  out <- go_res[
    rep(seq_len(nrow(go_res)), lengths(genes)),
    setdiff(colnames(go_res), "intersection"),
    drop = FALSE
  ]
  out$gene <- unlist(genes)
  rownames(out) <- NULL
  out
}

#' Specific and parent process of each gene
#'
#' A gene can be in many enriched terms. This function summarizes them in two:
#' the \strong{specific process}, the term with the fewest genes (minimum
#' \code{term_size}), the most concrete; and the \strong{parent process}, the
#' term with the most genes (maximum \code{term_size}), the most general. If
#' two terms tie, the first one in \code{go_res} is used.
#'
#' @inheritParams expand_go_genes
#' @param go_res A data frame with the columns \code{source},
#'   \code{intersection}, \code{term_name} and \code{term_size}, as returned
#'   by \code{gprofiler2::gost(evcodes = TRUE)}.
#' @param by Optional character vector of columns of \code{go_res} to
#'   summarize separately, for example \code{"source"} (one row per database
#'   and gene) or a column with the group. Default \code{NULL}, one row per
#'   gene.
#'
#' @return A data frame with the columns in \code{by}, \code{gene},
#'   \code{specific_process} and \code{parent_process}, sorted by those
#'   columns.
#'
#' @seealso \code{\link{expand_go_genes}()}
#'
#' @examples
#' processes <- gene_processes(go_results, sources = c("REAC", "GO:BP"),
#'                             by = "source")
#' processes[processes$gene %in% c("ISG15", "OAS1"), ]
#'
#' @export
gene_processes <- function(go_res, sources = NULL, by = NULL) {
  check_columns(go_res, c("term_name", "term_size", by), "go_res")
  long <- expand_go_genes(go_res, sources)
  key <- do.call(
    paste,
    c(lapply(long[c(by, "gene")], as.character), sep = "\r")
  )
  # sorting is stable, so among tied terms the first one in go_res wins
  first_min <- order(key, long$term_size, method = "radix")
  first_min <- first_min[!duplicated(key[first_min])]
  first_max <- order(key, -long$term_size, method = "radix")
  first_max <- first_max[!duplicated(key[first_max])]

  out <- long[first_min, c(by, "gene"), drop = FALSE]
  out$specific_process <- long$term_name[first_min]
  out$parent_process <- long$term_name[first_max]
  rownames(out) <- NULL
  out
}
