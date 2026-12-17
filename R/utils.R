`%||%` <- function(x, y) if (is.null(x)) y else x

.require_optional <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install optional packages with BiocManager::install(): ",
                            paste(missing, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}
