# Reading the HDF5 file written by `methyltarget assemble`.
#
# h5py writes the count matrices as CpGs x samples in row-major order. rhdf5
# and HDF5Array report dimensions in R's column-major order, so the same
# dataset appears as samples x CpGs. .rows_are() works out which way round a
# dataset is, so callers always get CpGs in rows.

.cpg_cache <- new.env(parent = emptyenv())

.check_h5 <- function(h5) {
  if (!is.character(h5) || length(h5) != 1L || is.na(h5) || !file.exists(h5))
    stop("HDF5 file not found: ", h5, call. = FALSE)
  normalizePath(h5)
}

.h5_dims <- function(h5, name) {
  ls <- rhdf5::h5ls(h5, recursive = TRUE)
  path <- ifelse(ls$group == "/", ls$name, paste0(sub("^/", "", ls$group), "/", ls$name))
  row <- ls[path == name, , drop = FALSE]
  if (!nrow(row)) stop("Dataset '", name, "' not found in ", h5, call. = FALSE)
  as.numeric(strsplit(row$dim[[1L]], " x ", fixed = TRUE)[[1L]])
}

# TRUE if R sees the dataset as n_rows x n_cols, FALSE if n_cols x n_rows.
# A square dataset can't be told apart by shape, so `tie` decides.
.rows_are <- function(dims, n_rows, n_cols, tie) {
  if (n_rows == n_cols && all(dims == n_rows)) return(tie)
  if (dims[1L] == n_rows && dims[2L] == n_cols) return(TRUE)
  if (dims[1L] == n_cols && dims[2L] == n_rows) return(FALSE)
  stop("Unexpected dataset dimensions: ", paste(dims, collapse = " x "), call. = FALSE)
}

# rhdf5 is slow when `index` has many separate runs (one selection per run).
# A sorted selection is read as the span from its first to its last element
# when that span is at most 4 times longer; the extra elements are dropped in R.
.span_read <- function(sel) {
  if (is.null(sel)) return(list(read = NULL, keep = NULL))
  span <- seq.int(sel[1L], sel[length(sel)])
  if (length(span) == length(sel)) return(list(read = span, keep = NULL))
  if (length(span) <= 4 * length(sel)) return(list(read = span, keep = match(sel, span)))
  list(read = sel, keep = NULL)
}

# Read a CpGs x samples block. c_rows and s_cols are 1-based; NULL reads all.
.read_block <- function(h5, name, c_rows, s_cols, n_cpg, n_sample) {
  sample_first <- .rows_are(.h5_dims(h5, name), n_sample, n_cpg, tie = TRUE)
  cs <- if (is.null(c_rows)) NULL else sort(unique(c_rows))
  ss <- if (is.null(s_cols)) NULL else sort(unique(s_cols))
  cr <- .span_read(cs)
  sr <- .span_read(ss)
  x <- rhdf5::h5read(h5, name, index = if (sample_first) list(sr$read, cr$read) else list(cr$read, sr$read))
  n_c <- if (is.null(cr$read)) n_cpg else length(cr$read)
  n_s <- if (is.null(sr$read)) n_sample else length(sr$read)
  if (is.null(dim(x))) dim(x) <- if (sample_first) c(n_s, n_c) else c(n_c, n_s)
  if (sample_first) x <- t(x)
  if (!is.null(cr$keep)) x <- x[cr$keep, , drop = FALSE]
  if (!is.null(sr$keep)) x <- x[, sr$keep, drop = FALSE]
  if (!is.null(c_rows)) x <- x[match(c_rows, cs), , drop = FALSE]
  if (!is.null(s_cols)) x <- x[, match(s_cols, ss), drop = FALSE]
  storage.mode(x) <- "integer"
  x
}

.parse_regions <- function(regions) {
  if (inherits(regions, "GRanges")) {
    .require_optional("GenomicRanges")
    return(data.frame(chr = as.character(GenomicRanges::seqnames(regions)),
                      start = GenomicRanges::start(regions),
                      end = GenomicRanges::end(regions), stringsAsFactors = FALSE))
  }
  if (is.data.frame(regions)) {
    names(regions) <- tolower(names(regions))
    if (!"chr" %in% names(regions) && "seqnames" %in% names(regions))
      regions$chr <- regions$seqnames
    if (!all(c("chr", "start", "end") %in% names(regions)))
      stop("A regions data frame needs chr, start and end columns", call. = FALSE)
    return(data.frame(chr = as.character(regions$chr), start = as.numeric(regions$start),
                      end = as.numeric(regions$end), stringsAsFactors = FALSE))
  }
  reg <- gsub(",", "", as.character(regions))
  ok <- grepl("^[^:]+:[0-9]+-[0-9]+$", reg)
  if (!all(ok)) stop("Regions must look like 'chr7:100-200'; bad: ",
                     paste(reg[!ok], collapse = ", "), call. = FALSE)
  data.frame(chr = sub(":.*$", "", reg),
             start = as.numeric(sub("^[^:]+:([0-9]+)-.*$", "\\1", reg)),
             end = as.numeric(sub("^.*-([0-9]+)$", "\\1", reg)),
             stringsAsFactors = FALSE)
}

#' Information about a methylTarget HDF5 file
#'
#' @param h5 Path to the HDF5 file written by `methyltarget assemble`.
#'
#' @return A list with the file path, numbers of samples and CpGs, and the
#'   file attributes: schema version, target universe fingerprint
#'   (`universe_sha256`), reference and BED checksums (`universe_json`), run
#'   notes given with `--provenance` (`provenance_json`) and software versions
#'   (`environment_json`). The JSON attributes are parsed into lists if
#'   jsonlite is installed.
#' @export
#' @examples
#' h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#' info <- target_h5_info(h5)
#' info$n_cpg
target_h5_info <- function(h5) {
  h5 <- .check_h5(h5)
  attrs <- rhdf5::h5readAttributes(h5, "/")
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    for (k in intersect(c("universe_json", "provenance_json", "environment_json"), names(attrs)))
      attrs[[k]] <- jsonlite::fromJSON(attrs[[k]])
  }
  c(list(file = h5,
         n_samples = .h5_dims(h5, "sample_id")[1L],
         n_cpg = .h5_dims(h5, "pos")[1L]),
    attrs)
}

#' Samples in a methylTarget HDF5 file
#'
#' @inheritParams target_h5_info
#' @return A data frame with `sample_id` and every extra samplesheet column
#'   stored in the file (as character), with sample IDs as row names.
#' @export
#' @examples
#' h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#' target_samples(h5)
target_samples <- function(h5) {
  h5 <- .check_h5(h5)
  ids <- as.character(rhdf5::h5read(h5, "sample_id"))
  out <- data.frame(sample_id = ids, stringsAsFactors = FALSE)
  ls <- rhdf5::h5ls(h5, recursive = TRUE)
  for (col in ls$name[ls$group == "/sample_metadata"])
    out[[col]] <- as.character(rhdf5::h5read(h5, paste0("sample_metadata/", col)))
  rownames(out) <- ids
  out
}

#' Target CpGs in a methylTarget HDF5 file
#'
#' @inheritParams target_h5_info
#' @return A data frame with one row per target CpG, in file order:
#'   `cpg_index` (0-based), `cpg_id` (`chr.pos.pos`), `chr` and `pos` (1-based
#'   position of the plus-strand C). The table is cached for the session.
#' @export
#' @examples
#' h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#' target_cpgs(h5)
target_cpgs <- function(h5) {
  h5 <- .check_h5(h5)
  key <- paste(h5, file.info(h5)$mtime, file.info(h5)$size)
  if (!is.null(.cpg_cache[[key]])) return(.cpg_cache[[key]])
  chr <- as.character(rhdf5::h5read(h5, "chr"))
  pos <- as.integer(rhdf5::h5read(h5, "pos"))
  out <- data.frame(cpg_index = seq_along(pos) - 1L, cpg_id = paste(chr, pos, pos, sep = "."),
                    chr = chr, pos = pos, stringsAsFactors = FALSE)
  assign(key, out, envir = .cpg_cache)
  out
}

#' Select target CpGs by ID, index or region
#'
#' @inheritParams target_h5_info
#' @param cpg_ids CpG IDs in `chr.pos.pos` format. IDs that are not target
#'   CpGs are an error.
#' @param cpg_index 0-based CpG indices.
#' @param regions Regions as `"chr:start-end"` strings (1-based, inclusive;
#'   commas allowed), a data frame with `chr`, `start` and `end` columns, or a
#'   `GRanges`. `"7"` and `"chr7"` both match `chr7`.
#'
#' @return Sorted, unique 0-based `cpg_index` values of every CpG matched by
#'   any of the arguments.
#' @export
#' @examples
#' h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#' select_target_cpgs(h5, regions = "chr1:1-5")
select_target_cpgs <- function(h5, cpg_ids = NULL, cpg_index = NULL, regions = NULL) {
  cpgs <- target_cpgs(h5)
  keep <- integer()
  if (!is.null(cpg_ids)) {
    hit <- match(cpg_ids, cpgs$cpg_id)
    if (anyNA(hit)) stop(sum(is.na(hit)), " cpg_id(s) are not target CpGs, for example ",
                         paste(utils::head(cpg_ids[is.na(hit)], 3), collapse = ", "), call. = FALSE)
    keep <- c(keep, hit - 1L)
  }
  if (!is.null(cpg_index)) {
    cpg_index <- as.integer(cpg_index)
    if (anyNA(cpg_index) || any(cpg_index < 0L | cpg_index >= nrow(cpgs)))
      stop("cpg_index must be between 0 and ", nrow(cpgs) - 1L, call. = FALSE)
    keep <- c(keep, cpg_index)
  }
  if (!is.null(regions)) {
    reg <- .parse_regions(regions)
    by_chr <- split(seq_len(nrow(cpgs)), cpgs$chr)
    for (i in seq_len(nrow(reg))) {
      chrom <- reg$chr[i]
      if (is.null(by_chr[[chrom]])) {
        alt <- if (grepl("^chr", chrom)) sub("^chr", "", chrom) else paste0("chr", chrom)
        if (!is.null(by_chr[[alt]])) chrom <- alt
      }
      rows <- by_chr[[chrom]]
      if (is.null(rows)) next
      p <- cpgs$pos[rows]
      if (is.unsorted(p)) {
        o <- order(p)
        rows <- rows[o]
        p <- p[o]
      }
      lo <- findInterval(reg$start[i] - 1, p) + 1L
      hi <- findInterval(reg$end[i], p)
      if (hi >= lo) keep <- c(keep, rows[lo:hi] - 1L)
    }
  }
  sort(unique(keep))
}

#' Read methylated and total read counts for target CpGs
#'
#' @inheritParams select_target_cpgs
#' @param samples Sample IDs to read, in the order wanted. `NULL` reads all
#'   samples in file order.
#' @param missing What to return for a CpG with no reads in a sample: `"NA"`
#'   (the default) or `"zero"` (what `bsseq` expects). In the file these are
#'   stored as -1.
#'
#' @details With no CpG selection every target CpG is read. Selected CpGs are
#'   returned in file order. The matrices are named and laid out like the
#'   inputs of `methylomeTools::mask_matrices_by_coverage()`, so they can be
#'   passed to it directly.
#'
#' @return A list with `meth` and `cov` (integer matrices, CpGs in rows with
#'   `cpg_id` row names, samples in columns), `cpgs` (see [target_cpgs()]) and
#'   `samples` (see [target_samples()]) for the rows and columns returned.
#' @seealso [read_target_beta()], [read_target_bsseq()]
#' @export
#' @examples
#' h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#' x <- read_target_counts(h5, regions = "chr1:1-10")
#' x$cov
read_target_counts <- function(h5, samples = NULL, cpg_ids = NULL, cpg_index = NULL,
                               regions = NULL, missing = c("NA", "zero")) {
  missing <- match.arg(missing)
  h5 <- .check_h5(h5)
  sdata <- target_samples(h5)
  cpgs <- target_cpgs(h5)
  s_cols <- NULL
  if (!is.null(samples)) {
    s_cols <- match(samples, sdata$sample_id)
    if (anyNA(s_cols)) stop("Sample(s) not in the file: ",
                            paste(samples[is.na(s_cols)], collapse = ", "), call. = FALSE)
  }
  selecting <- !is.null(cpg_ids) || !is.null(cpg_index) || !is.null(regions)
  c_rows <- NULL
  if (selecting) {
    c_rows <- select_target_cpgs(h5, cpg_ids, cpg_index, regions) + 1L
    if (!length(c_rows)) stop("No target CpGs selected", call. = FALSE)
  }
  meth <- .read_block(h5, "meth", c_rows, s_cols, nrow(cpgs), nrow(sdata))
  cov <- .read_block(h5, "coverage", c_rows, s_cols, nrow(cpgs), nrow(sdata))
  no_reads <- cov < 0L
  fill <- if (missing == "zero") 0L else NA_integer_
  meth[no_reads] <- fill
  cov[no_reads] <- fill
  cpgs <- if (is.null(c_rows)) cpgs else cpgs[c_rows, , drop = FALSE]
  sdata <- if (is.null(s_cols)) sdata else sdata[s_cols, , drop = FALSE]
  rownames(cpgs) <- NULL
  dimnames(meth) <- dimnames(cov) <- list(cpgs$cpg_id, sdata$sample_id)
  list(meth = meth, cov = cov, cpgs = cpgs, samples = sdata)
}

#' Read beta values for target CpGs
#'
#' @inheritParams read_target_counts
#' @param min_cov Minimum coverage for a beta value; entries below it are
#'   `NA`.
#' @return A numeric matrix of `meth / cov`, CpGs in rows and samples in
#'   columns.
#' @export
#' @examples
#' h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
#' read_target_beta(h5, min_cov = 5)
read_target_beta <- function(h5, samples = NULL, cpg_ids = NULL, cpg_index = NULL,
                             regions = NULL, min_cov = 1) {
  x <- read_target_counts(h5, samples, cpg_ids, cpg_index, regions, missing = "NA")
  beta <- x$meth / x$cov
  beta[is.na(x$cov) | x$cov < min_cov] <- NA_real_
  beta
}
