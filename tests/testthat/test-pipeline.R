# End-to-end tests of the Python command line tool. They run only where the
# `methyltarget` command is installed (pip install . from the repository).

read_qc <- function(outdir, sample) {
  jsonlite::fromJSON(file.path(outdir, "qc", "samples", paste0(sample, ".qc.json")))
}

test_that("a toy run reproduces the shipped toy.h5", {
  skip_without_cli()
  dir <- copy_toy_inputs()
  out <- run_toy(dir, "--targets-bed", file.path(dir, "targets.bed"))
  universe <- utils::read.delim(file.path(out, "target_cpgs.tsv.gz"))
  expect_identical(universe$cpg_index, 0:2)
  expect_identical(paste(universe$chr, universe$pos), c("chr1 3", "chr1 6", "chrX 1"))
  expect_identical(universe$end, universe$pos)

  new <- read_target_counts(file.path(out, "methylation.h5"))
  old <- read_target_counts(toy_file("toy.h5"))
  expect_identical(new$meth, old$meth)
  expect_identical(new$cov, old$cov)
  expect_identical(new$samples, old$samples)
  expect_identical(coverage_hist_list(file.path(out, "methylation.h5")),
                   coverage_hist_list(toy_file("toy.h5")))
  status <- attr(run_cli("compare", toy_file("toy.h5"), file.path(out, "methylation.h5")), "status")
  expect_identical(as.integer(status), 0L)
})

test_that("QC counts on- and off-target records and read observations", {
  skip_without_cli()
  skip_if_not_installed("jsonlite")
  dir <- copy_toy_inputs()
  out <- run_toy(dir, "--targets-bed", file.path(dir, "targets.bed"))
  qc <- read_qc(out, "sample_a")
  expect_identical(qc$n_lines, 7L)
  expect_identical(qc$n_parsed_cpg_records, 6L)     # the CHG line is skipped
  expect_identical(qc$n_zero_coverage_records, 1L)
  expect_identical(qc$n_on_target_records, 3L)
  expect_identical(qc$n_off_target_records, 2L)     # chr1:9, and MT is not a kept chromosome
  expect_identical(qc$n_on_target_read_observations, 13L)
  expect_identical(qc$n_off_target_read_observations, 15L)
  expect_equal(qc$pct_on_target_read_observations, 100 * 13 / 28)
  expect_equal(qc$target_pct_cov_ge_1, 100 * 2 / 3)
  expect_identical(qc$target_n_cov_ge_5, 1L)
  expect_equal(qc$target_pct_cov_ge_20, 0)
  qc_b <- read_qc(out, "sample_b")
  for (k in c("n_on_target_read_observations", "n_off_target_read_observations",
              "n_target_cpg_observed"))
    expect_identical(qc_b[[k]], qc[[k]])
})

test_that("extracting in batches gives the same file as one run", {
  skip_without_cli()
  dir <- copy_toy_inputs()
  one <- run_toy(dir, "--targets-bed", file.path(dir, "targets.bed"))
  out <- file.path(dir, "batched")
  sheet <- file.path(dir, "samplesheet.tsv")
  run_cli("prepare", "--reference-fasta", file.path(dir, "reference.fa"),
          "--targets-bed", file.path(dir, "targets.bed"), "--outdir", out)
  for (i in 0:1)
    run_cli("extract", "--samplesheet", sheet, "--outdir", out, "--batch-index", i,
            "--batch-size", 1, "--workers", 1)
  run_cli("assemble", "--samplesheet", sheet, "--outdir", out)
  status <- attr(run_cli("compare", file.path(one, "methylation.h5"),
                         file.path(out, "methylation.h5")), "status")
  expect_identical(as.integer(status), 0L)
})

test_that("compare reports changed counts", {
  skip_without_cli()
  f <- tempfile(fileext = ".h5")
  file.copy(toy_file("toy.h5"), f)
  rhdf5::h5write(matrix(5L), f, "meth", index = list(2, 1))  # sample_b, first CpG
  out <- run_cli("compare", toy_file("toy.h5"), f)
  expect_identical(as.integer(attr(out, "status")), 1L)
  expect_true(any(grepl("different counts", out)))
})

test_that("a new target BED re-extracts samples instead of reusing them", {
  skip_without_cli()
  dir <- copy_toy_inputs()
  out <- run_toy(dir, "--targets-bed", file.path(dir, "targets.bed"))
  writeLines("chr1\t4\t9", file.path(dir, "narrow.bed"))   # only chr1:6 is left
  refused <- run_cli("prepare", "--reference-fasta", file.path(dir, "reference.fa"),
                     "--targets-bed", file.path(dir, "narrow.bed"), "--outdir", out)
  expect_false(identical(as.integer(attr(refused, "status")), 0L))
  expect_true(any(grepl("different BED", refused)))

  run_toy(dir, "--targets-bed", file.path(dir, "narrow.bed"), "--force", outdir = out)
  x <- read_target_counts(file.path(out, "methylation.h5"))
  expect_identical(rownames(x$cov), "chr1.6.6")
  expect_true(all(is.na(x$cov)))   # not the 10 reads that chr1:3 had
})

test_that("overlap = any also keeps CpGs whose G is the only base in a target", {
  skip_without_cli()
  dir <- tempfile("overlap_")
  dir.create(dir)
  writeLines(c(">chr1", "ACGTACGT", ">MT", "CGAA"), file.path(dir, "ref.fa"))
  writeLines(c("chr1\t2\t6", "chrM\t0\t4"), file.path(dir, "t.bed"))
  universe <- function(mode) {
    out <- file.path(dir, mode)
    run_cli("prepare", "--reference-fasta", file.path(dir, "ref.fa"), "--targets-bed",
            file.path(dir, "t.bed"), "--outdir", out, "--chromosomes", "chr1,chrM",
            "--overlap", mode)
    u <- utils::read.delim(file.path(out, "target_cpgs.tsv.gz"))
    paste(u$chr, u$pos)
  }
  expect_identical(universe("c"), c("chr1 6", "chrM 1"))
  expect_identical(universe("any"), c("chr1 2", "chr1 6", "chrM 1"))
})

test_that("the cutoffs command agrees with coverage_cutoffs_from_hist()", {
  skip_without_cli()
  out <- run_cli("cutoffs", toy_file("toy.h5"), "--lo-count", 1, "--hi-count", 10,
                 "--lo-perc", 25, "--hi-perc", 75)
  tab <- utils::read.delim(text = paste(out, collapse = "\n"))
  r <- coverage_cutoffs_from_hist(toy_file("toy.h5"), lo.count = 1, hi.count = 10,
                                  lo.perc = 25, hi.perc = 75)
  expect_equal(tab$sample_lo_cut_raw, r$sample_lo_cut_raw)
  expect_equal(tab$sample_hi_cut, r$sample_hi_cut)
})

test_that("duplicated sample IDs are rejected before any work is done", {
  skip_without_cli()
  dir <- copy_toy_inputs()
  sheet <- file.path(dir, "dup.tsv")
  writeLines(c("sample_id\tcx_path", "a\tsample_a.CpG_report.txt.gz",
               "a\tsample_b.bismark.cov.gz"), sheet)
  out <- run_cli("check", "--samplesheet", sheet)
  expect_false(identical(as.integer(attr(out, "status")), 0L))
  expect_true(any(grepl("Duplicated sample IDs", out)))
})
