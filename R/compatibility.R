# Deprecated aliases. Each forwards to its replacement with a deprecation
# warning. They will be removed in a future release.

#' Deprecated function names
#'
#' These functions were renamed. They still work but warn, and will be removed
#' in a future release.
#'
#' * `truseq_cutoffs_from_hdf5_hist()`: use [coverage_cutoffs_from_hist()].
#'
#' @param h5_file Path to the HDF5 file.
#' @param sample_ids Sample IDs, or `NULL` for all.
#' @param lo.count,hi.count,lo.perc,hi.perc Passed to
#'   [coverage_cutoffs_from_hist()].
#'
#' @return The value of the replacement function.
#' @name methylTarget-deprecated
#' @keywords internal
#' @export
truseq_cutoffs_from_hdf5_hist <- function(h5_file, sample_ids = NULL, lo.count = NULL,
                                          hi.count = NULL, lo.perc = NULL, hi.perc = NULL) {
  .Deprecated("coverage_cutoffs_from_hist", package = "methylTarget")
  coverage_cutoffs_from_hist(h5_file, sample_ids, lo.count, hi.count, lo.perc, hi.perc)
}
