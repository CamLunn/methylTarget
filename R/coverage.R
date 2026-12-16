# Coverage histograms and per-sample coverage cutoffs.
#
# The HDF5 file stores, for each sample, how many target CpGs have coverage
# exactly 1, 2, 3, ... Quantiles of a sample's coverage can be computed from
# these counts without reading the coverage matrix.

# Samples x coverage bins; column v counts CpGs with coverage exactly v.
.hist_matrix <- function(h5) {
  ids <- as.character(rhdf5::h5read(h5, "sample_id"))
  n_bins <- .h5_dims(h5, "coverage_histogram/coverage_values")[1L]
  if (n_bins == 0) return(matrix(0, length(ids), 0, dimnames = list(ids, NULL)))
  x <- rhdf5::h5read(h5, "coverage_histogram/counts", bit64conversion = "double")
  if (is.null(dim(x))) dim(x) <- c(n_bins, length(ids))
  x <- matrix(as.numeric(x), nrow(x), ncol(x))
  # h5py writes samples x bins, which rhdf5 shows as bins x samples.
  if (!.rows_are(dim(x), length(ids), n_bins, tie = FALSE)) x <- t(x)
  rownames(x) <- ids
  x
}

# stats::quantile(type = 7) where counts[v] is the number of values equal to v.
.quantile_type7_hist <- function(counts, prob) {
  n <- sum(counts)
  if (n == 0) return(NA_real_)
  h <- (n - 1) * prob + 1
  j <- floor(h)
  gamma <- h - j
  cumulative <- cumsum(counts)
  order_stat <- function(k) which(cumulative >= k)[1L]
  (1 - gamma) * order_stat(j) + gamma * order_stat(min(j + 1, n))
}

#' Per-sample coverage cutoffs from the stored histograms
#'
#' Computes each sample's coverage percentiles over all of its target CpGs
#' with at least one read, without reading the coverage matrix. The result is
#' the same as `stats::quantile(type = 7)` on the sample's coverage after
#' dropping values below `lo.count` and above `hi.count`, which is how
#' `methylomeTools::mask_matrices_by_coverage()` computes its percentile
#' limits.
#'
#' @inheritParams target_h5_info
#' @param samples Sample IDs. `NULL` uses every sample.
#' @param lo.count,hi.count Optional coverage limits (inclusive) applied before
#'   the percentiles are computed.
#' @param lo.perc,hi.perc Optional percentiles (0 to 100).
#'
#' @return A data frame with one row per sample: `sample_id`,
#'   `sample_lo_cut_raw` and `sample_hi_cut_raw` (the percentiles), and
#'   `sample_lo_cut` and `sample_hi_cut` (rounded up and down to whole
#'   coverages). Percentiles not requested are `NA`.
#' @seealso [apply_sample_coverage_cutoffs()]
#' @export
#' @examples
#' h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#' coverage_cutoffs_from_hist(h5, lo.count = 1, hi.perc = 75)
coverage_cutoffs_from_hist <- function(h5, samples = NULL, lo.count = NULL, hi.count = NULL,
                                       lo.perc = NULL, hi.perc = NULL) {
  h5 <- .check_h5(h5)
  for (p in list(lo.perc, hi.perc)) {
    if (!is.null(p) && (length(p) != 1L || is.na(p) || p < 0 || p > 100))
      stop("lo.perc and hi.perc must be single values in [0, 100].", call. = FALSE)
  }
  hist <- .hist_matrix(h5)
  samples <- samples %||% rownames(hist)
  bad <- setdiff(samples, rownames(hist))
  if (length(bad)) stop("Sample(s) not in the file: ", paste(bad, collapse = ", "), call. = FALSE)
  rows <- lapply(samples, function(s) {
    counts <- hist[s, ]
    if (!is.null(lo.count) && lo.count > 1)
      counts[seq_len(min(length(counts), ceiling(lo.count) - 1))] <- 0
    if (!is.null(hi.count) && hi.count < length(counts))
      counts[(floor(hi.count) + 1):length(counts)] <- 0
    lo_raw <- if (is.null(lo.perc)) NA_real_ else .quantile_type7_hist(counts, lo.perc / 100)
    hi_raw <- if (is.null(hi.perc)) NA_real_ else .quantile_type7_hist(counts, hi.perc / 100)
    data.frame(sample_id = s, sample_lo_cut_raw = lo_raw, sample_hi_cut_raw = hi_raw,
               sample_lo_cut = ceiling(lo_raw), sample_hi_cut = floor(hi_raw),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Apply per-sample coverage limits to count matrices
#'
#' Keeps an entry when its coverage lies between the sample's lower and upper
#' limit, where the lower limit is the larger of `lo.count` and the sample's
#' `sample_lo_cut`, and the upper limit the smaller of `hi.count` and
#' `sample_hi_cut`. Other entries with reads are set to `fill` in both
#' matrices.
#'
#' Because the cutoffs come from all of a sample's target CpGs, the limits do
#' not change when only some CpGs or regions were read. On a matrix of all
#' target CpGs the result matches `methylomeTools::mask_matrices_by_coverage()`
#' with the same `lo.count`, `hi.count`, `lo.perc` and `hi.perc`.
#'
#' @param x List from [read_target_counts()].
#' @param cutoffs Optional data frame from [coverage_cutoffs_from_hist()].
#' @param lo.count,hi.count Optional fixed coverage limits (inclusive).
#' @param fill `"NA"` or `"zero"`: the value given to entries outside the
#'   limits.
#'
#' @return `x` with `meth` and `cov` filtered.
#' @export
#' @examples
#' h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#' x <- read_target_counts(h5)
#' cut <- coverage_cutoffs_from_hist(h5, hi.perc = 50)
#' apply_sample_coverage_cutoffs(x, cut)$cov
apply_sample_coverage_cutoffs <- function(x, cutoffs = NULL, lo.count = NULL, hi.count = NULL,
                                          fill = c("NA", "zero")) {
  fill <- match.arg(fill)
  if (!is.list(x) || !all(c("meth", "cov") %in% names(x)))
    stop("x must be the list returned by read_target_counts().", call. = FALSE)
  value <- if (fill == "zero") 0L else NA_integer_
  if (!is.null(cutoffs)) {
    missing_samples <- setdiff(colnames(x$cov), cutoffs$sample_id)
    if (length(missing_samples))
      stop("No cutoffs for sample(s): ", paste(missing_samples, collapse = ", "), call. = FALSE)
  }
  for (j in seq_len(ncol(x$cov))) {
    lo <- lo.count
    hi <- hi.count
    if (!is.null(cutoffs)) {
      row <- cutoffs[match(colnames(x$cov)[j], cutoffs$sample_id), ]
      lo <- suppressWarnings(max(c(lo, row$sample_lo_cut), na.rm = TRUE))
      hi <- suppressWarnings(min(c(hi, row$sample_hi_cut), na.rm = TRUE))
    }
    lo <- lo %||% -Inf
    hi <- hi %||% Inf
    cov <- x$cov[, j]
    drop <- !is.na(cov) & cov > 0L & (cov < lo | cov > hi)
    x$meth[drop, j] <- value
    x$cov[drop, j] <- value
  }
  x
}

#' Coverage histograms as a list
#'
#' @inheritParams target_h5_info
#' @return A named list with one numeric vector per sample; element `v` is
#'   the number of target CpGs with coverage exactly `v`. Trailing zeros are
#'   removed.
#' @export
#' @examples
#' h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#' coverage_hist_list(h5)
coverage_hist_list <- function(h5) {
  hist <- .hist_matrix(.check_h5(h5))
  out <- lapply(seq_len(nrow(hist)), function(i) {
    counts <- hist[i, ]
    last <- max(c(0L, which(counts > 0)))
    if (last == 0L) numeric() else unname(counts[seq_len(last)])
  })
  names(out) <- rownames(hist)
  out
}

#' Save the coverage histograms as an RDS file
#'
#' Writes the histograms in the list layout used by earlier TruSeq loading
#' scripts.
#'
#' @inheritParams target_h5_info
#' @param out_rds Output file.
#' @param coords_file Optional path of the target CpG file, recorded in the
#'   output.
#' @return `out_rds`, invisibly.
#' @export
#' @examples
#' h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#' f <- tempfile(fileext = ".rds")
#' export_coverage_hist_rds(h5, f)
#' names(readRDS(f)$hist)
export_coverage_hist_rds <- function(h5, out_rds, coords_file = NULL) {
  h5 <- .check_h5(h5)
  hist <- coverage_hist_list(h5)
  out <- list(sample_ids = names(hist), orientation = "CpGs x samples",
              n_cpg = nrow(target_cpgs(h5)), hist = hist, h5_file = h5,
              coords_file = if (is.null(coords_file)) NULL else normalizePath(coords_file, mustWork = TRUE),
              built_at = Sys.time(), source = "coverage_histogram/counts",
              excludes_missing = TRUE, excludes_zero_coverage = TRUE,
              lo_count_applied = FALSE, hi_count_applied = FALSE)
  dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(".", basename(out_rds), "."), tmpdir = dirname(out_rds))
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(out, tmp, compress = "gzip")
  if (!file.rename(tmp, out_rds)) stop("Could not write ", out_rds, call. = FALSE)
  invisible(out_rds)
}
