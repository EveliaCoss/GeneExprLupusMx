#' Download and load the large data objects of the package
#'
#' The three largest objects (\code{\link{filtered_txi}}, \code{\link{dds}} and
#' \code{\link{zscore_mat}}) are not installed with the package, to keep it
#' small. Use this function to load them, in every R session where you need
#' them: the first time, it downloads the object from the v0.1.0 GitHub release
#' of the package (the data of the article and the lessons) and saves a copy on
#' your computer; later calls, even in new sessions, load that copy, so no
#' internet connection is needed.
#'
#' @param name Name of the object: \code{"filtered_txi"}, \code{"dds"} or
#'   \code{"zscore_mat"}.
#'
#' @return The requested object. Assign it to use it, for example
#'   \code{filtered_txi <- download_data("filtered_txi")}.
#'
#' @details Files are saved in \code{tools::R_user_dir("GeneExprLupusMx",
#'   "cache")}. Delete that folder to free space or to download them again.
#'   The first download needs about 46 MB in total.
#'
#' @note Several other packages (e.g., \pkg{FedData}, \pkg{admixr} and
#'   \pkg{tidyfinance}) also have a function called \code{download_data()}. If
#'   you load one of them together with GeneExprLupusMx, the one loaded last is
#'   used. To make sure you use this one, call it as
#'   \code{GeneExprLupusMx::download_data()}.
#'
#' @seealso \code{\link{filtered_txi}}, \code{\link{dds}},
#'   \code{\link{zscore_mat}}
#'
#' @examplesIf interactive()
#' filtered_txi <- download_data("filtered_txi")
#' dim(filtered_txi$counts)
#'
#' @export
download_data <- function(name = c("filtered_txi", "dds", "zscore_mat")) {
  name <- match.arg(name)
  path <- file.path(
    tools::R_user_dir("GeneExprLupusMx", "cache"),
    data_tag,
    paste0(name, ".rds")
  )
  if (!file.exists(path)) {
    url <- release_url(name)
    message("Downloading ", name, " (only the first time)...")
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    tmp <- tempfile(fileext = ".rds")
    on.exit(unlink(tmp), add = TRUE)
    old <- options(timeout = max(600, getOption("timeout")))
    on.exit(options(old), add = TRUE)
    ok <- tryCatch(
      utils::download.file(url, tmp, mode = "wb", quiet = TRUE) == 0,
      error = function(e) FALSE,
      warning = function(w) FALSE
    )
    if (!ok) {
      stop(
        "Could not download '",
        name,
        "' from ",
        url,
        ". Check your internet connection and try again.",
        call. = FALSE
      )
    }
    # copy only complete downloads, so a failed download is never cached;
    # if the cache folder is not writable (e.g., on a server), our warning
    # replaces file.copy()'s ("cannot create file ... Permission denied") and
    # the download is read anyway
    if (!suppressWarnings(file.copy(tmp, path, overwrite = TRUE))) {
      warning(
        "Could not save '",
        name,
        "' in the cache folder ",
        dirname(path),
        " (no write permission?). It will be downloaded again next time.",
        call. = FALSE
      )
      return(readRDS(tmp))
    }
  }
  readRDS(path)
}

# GitHub release with the data of the article and the lessons. The data do not
# change between versions of the package, so all versions use this release.
data_tag <- "v0.1.0"

# URL of a file of the data release (separate function so the tests can use a
# local file instead)
#' @noRd
release_url <- function(name) {
  paste0(
    "https://github.com/EveliaCoss/GeneExprLupusMx/releases/download/",
    data_tag,
    "/",
    name,
    ".rds"
  )
}
