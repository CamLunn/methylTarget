# BSseq objects from methylTarget counts.

.make_bsseq <- function(meth, cov, cpgs, samples, pData = NULL) {
  .require_optional(c("bsseq", "GenomicRanges", "IRanges"))
  # Factor levels keep the chromosomes in target universe (FASTA) order.
  gr <- GenomicRanges::GRanges(factor(cpgs$chr, levels = unique(cpgs$chr)),
                               IRanges::IRanges(cpgs$pos, width = 1L))
  pd <- as.data.frame(pData %||% samples)
  if (nrow(pd) != nrow(samples)) stop("pData must have one row per sample.", call. = FALSE)
  dimnames(meth) <- dimnames(cov) <- NULL
  bsseq::BSseq(M = meth, Cov = cov, gr = gr, sampleNames = samples$sample_id, pData = pd)
}

#' Convert methylTarget counts to a BSseq object
#'
#' @param x List from [read_target_counts()], possibly filtered with
#'   [apply_sample_coverage_cutoffs()]. Missing values are treated as zero
#'   reads.
#' @param pData Optional sample data frame, one row per sample in the column
#'   order of `x`. Defaults to `x$samples`.
#'
#' @return A `BSseq` object with the CpGs and samples of `x`.
#' @seealso [read_target_bsseq()]
#' @export
#' @examples
#' if (requireNamespace("bsseq", quietly = TRUE)) {
#'   h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#'   bs <- counts_to_bsseq(read_target_counts(h5))
#'   bs
#' }
counts_to_bsseq <- function(x, pData = NULL) {
  if (!is.list(x) || !all(c("meth", "cov", "cpgs", "samples") %in% names(x)))
    stop("x must be the list returned by read_target_counts().", call. = FALSE)
  meth <- x$meth
  cov <- x$cov
  meth[is.na(cov)] <- 0L
  cov[is.na(cov)] <- 0L
  .make_bsseq(meth, cov, x$cpgs, x$samples, pData)
}

#' Read a methylTarget HDF5 file into a BSseq object
#'
#' @inheritParams read_target_counts
#' @param backend `"memory"` reads the selected counts into RAM. `"hdf5"`
#'   leaves them in the file as `DelayedMatrix` objects (needs HDF5Array and
#'   DelayedArray), for cohorts too large for memory.
#' @param pData Optional sample data frame, one row per selected sample.
#'   Defaults to the samplesheet columns stored in the file.
#'
#' @return A `BSseq` object. CpGs with no reads in a sample have `M` and `Cov`
#'   of 0.
#' @export
#' @examples
#' if (requireNamespace("bsseq", quietly = TRUE)) {
#'   h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#'   read_target_bsseq(h5, samples = "sample_a")
#' }
read_target_bsseq <- function(h5, samples = NULL, cpg_ids = NULL, cpg_index = NULL,
                              regions = NULL, backend = c("memory", "hdf5"), pData = NULL) {
  backend <- match.arg(backend)
  if (backend == "memory") {
    x <- read_target_counts(h5, samples, cpg_ids, cpg_index, regions, missing = "zero")
    return(.make_bsseq(x$meth, x$cov, x$cpgs, x$samples, pData))
  }
  .require_optional(c("HDF5Array", "DelayedArray"))
  h5 <- .check_h5(h5)
  sdata <- target_samples(h5)
  cpgs <- target_cpgs(h5)
  s_cols <- seq_len(nrow(sdata))
  if (!is.null(samples)) {
    s_cols <- match(samples, sdata$sample_id)
    if (anyNA(s_cols)) stop("Sample(s) not in the file: ",
                            paste(samples[is.na(s_cols)], collapse = ", "), call. = FALSE)
  }
  c_rows <- seq_len(nrow(cpgs))
  if (!is.null(cpg_ids) || !is.null(cpg_index) || !is.null(regions)) {
    c_rows <- select_target_cpgs(h5, cpg_ids, cpg_index, regions) + 1L
    if (!length(c_rows)) stop("No target CpGs selected", call. = FALSE)
  }
  open_matrix <- function(name) {
    m <- HDF5Array::HDF5Array(h5, name)
    if (.rows_are(dim(m), nrow(sdata), nrow(cpgs), tie = TRUE)) m <- t(m)
    # -1 (no reads) becomes 0; the operation is delayed, not run here.
    DelayedArray::pmax2(m[c_rows, s_cols, drop = FALSE], 0L)
  }
  .make_bsseq(open_matrix("meth"), open_matrix("coverage"), cpgs[c_rows, , drop = FALSE],
              sdata[s_cols, , drop = FALSE], pData)
}
