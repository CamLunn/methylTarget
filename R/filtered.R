# Counts with per-sample coverage limits and a missingness filter, read in
# blocks of CpGs, optionally by several R processes.

# Run on each cluster process so it loads packages from the same libraries.
.set_lib_paths <- function(lib) invisible(.libPaths(lib))

# One block: read, apply the coverage limits, drop CpGs missing in too many
# samples. Kept at top level so a cluster receives it as a reference to the
# package namespace rather than with the caller's data.
.filtered_block <- function(idx, h5, samples, cutoffs, lo.count, hi.count, max_missing_prop) {
  x <- read_target_counts(h5, samples = samples, cpg_index = idx)
  x <- apply_sample_coverage_cutoffs(x, cutoffs, lo.count = lo.count, hi.count = hi.count)
  keep <- rowMeans(is.na(x$cov)) <= max_missing_prop
  list(meth = x$meth[keep, , drop = FALSE], cov = x$cov[keep, , drop = FALSE],
       cpgs = x$cpgs[keep, , drop = FALSE], samples = x$samples, n_read = length(keep))
}

#' Read counts with coverage limits and a missingness filter
#'
#' Reads methylated and total counts for target CpGs in blocks, sets entries
#' outside each sample's coverage limits to `NA`, and keeps CpGs where at most
#' `max_missing_prop` of the samples are `NA`. Blocks can be read by several R
#' processes at once.
#'
#' @inheritParams read_target_counts
#' @param lo.count,hi.count,lo.perc,hi.perc Coverage limits, as in
#'   [coverage_cutoffs_from_hist()] and [apply_sample_coverage_cutoffs()].
#'   Percentiles are taken over all of a sample's target CpGs, whichever CpGs
#'   are read.
#' @param max_missing_prop Largest fraction of samples allowed to be `NA` at a
#'   kept CpG, after the coverage limits. 1 keeps every CpG.
#' @param block_size Number of CpGs per block. Multiples of the file's chunk
#'   length (50,000 by default) avoid reading a chunk twice.
#' @param workers Number of R processes. With more than one, blocks are read
#'   by a local cluster of that many processes, which load the installed
#'   methylTarget from the current library paths.
#'
#' @details The coverage limits are computed once from the stored histograms
#'   and applied to each block, so the result doesn't depend on `block_size`
#'   or `workers`. CpGs are returned in file order.
#'
#' @return A list like [read_target_counts()] (`meth`, `cov`, `cpgs`,
#'   `samples`, with `NA` for no reads or outside the limits), plus `cutoffs`
#'   (from [coverage_cutoffs_from_hist()]) and `settings` (the arguments
#'   used). It can be passed to [counts_to_bsseq()].
#' @seealso [read_target_counts()], [counts_to_bsseq()]
#' @export
#' @examples
#' h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#' x <- read_target_counts_filtered(h5, lo.count = 5, max_missing_prop = 0.5)
#' x$cov
#' x$cutoffs
read_target_counts_filtered <- function(h5, samples = NULL, cpg_ids = NULL, cpg_index = NULL,
                                        regions = NULL, lo.count = NULL, hi.count = NULL,
                                        lo.perc = NULL, hi.perc = NULL, max_missing_prop = 1,
                                        block_size = 50000L, workers = 1L) {
  h5 <- .check_h5(h5)
  if (length(max_missing_prop) != 1L || is.na(max_missing_prop) ||
      max_missing_prop < 0 || max_missing_prop > 1)
    stop("max_missing_prop must be a single value in [0, 1].", call. = FALSE)
  if (length(block_size) != 1L || is.na(block_size) || block_size < 1)
    stop("block_size must be a positive number.", call. = FALSE)
  if (length(workers) != 1L || is.na(workers) || workers < 1)
    stop("workers must be a positive number.", call. = FALSE)
  samples <- samples %||% target_samples(h5)$sample_id
  cutoffs <- coverage_cutoffs_from_hist(h5, samples = samples, lo.count = lo.count,
                                        hi.count = hi.count, lo.perc = lo.perc, hi.perc = hi.perc)

  if (is.null(cpg_ids) && is.null(cpg_index) && is.null(regions)) {
    sel <- seq_len(nrow(target_cpgs(h5))) - 1L
  } else {
    sel <- select_target_cpgs(h5, cpg_ids, cpg_index, regions)
    if (!length(sel)) stop("No target CpGs selected", call. = FALSE)
  }
  blocks <- split(sel, ceiling(seq_along(sel) / block_size))
  args <- list(h5 = h5, samples = samples, cutoffs = cutoffs, lo.count = lo.count,
               hi.count = hi.count, max_missing_prop = max_missing_prop)

  workers <- min(as.integer(workers), length(blocks))
  if (workers > 1L) {
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, .set_lib_paths, .libPaths())
    parts <- do.call(parallel::parLapplyLB, c(list(cl, blocks, .filtered_block), args))
  } else {
    parts <- lapply(blocks, function(idx) do.call(.filtered_block, c(list(idx), args)))
  }

  out <- list(
    meth = do.call(rbind, lapply(parts, `[[`, "meth")),
    cov = do.call(rbind, lapply(parts, `[[`, "cov")),
    cpgs = do.call(rbind, lapply(parts, `[[`, "cpgs")),
    samples = parts[[1L]]$samples,
    cutoffs = cutoffs,
    settings = list(h5 = h5, lo.count = lo.count, hi.count = hi.count, lo.perc = lo.perc,
                    hi.perc = hi.perc, max_missing_prop = max_missing_prop,
                    n_read = sum(vapply(parts, `[[`, integer(1), "n_read")),
                    methylTarget = as.character(utils::packageVersion("methylTarget")))
  )
  rownames(out$cpgs) <- NULL
  out
}
