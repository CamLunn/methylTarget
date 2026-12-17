test_that("CpG and sample tables come from the file", {
  h5 <- toy_file("toy.h5")
  cpgs <- target_cpgs(h5)
  expect_identical(cpgs$cpg_id, c("chr1.3.3", "chr1.6.6", "chrX.1.1"))
  expect_identical(cpgs$cpg_index, 0:2)
  s <- target_samples(h5)
  expect_identical(s$sample_id, c("sample_a", "sample_b"))
  expect_identical(s$batch, c("batch1", "batch2"))
  info <- target_h5_info(h5)
  expect_equal(c(info$n_samples, info$n_cpg), c(2, 3))
  expect_identical(info$schema_version, "2.0")
})

test_that("counts merge strands and mark CpGs without reads", {
  x <- read_target_counts(toy_file("toy.h5"))
  expect_identical(unname(x$meth[, "sample_a"]), c(6L, NA, 1L))
  expect_identical(unname(x$cov[, "sample_a"]), c(10L, NA, 3L))
  expect_identical(dimnames(x$cov), list(c("chr1.3.3", "chr1.6.6", "chrX.1.1"),
                                         c("sample_a", "sample_b")))
  z <- read_target_counts(toy_file("toy.h5"), missing = "zero")
  expect_identical(unname(z$cov[, "sample_a"]), c(10L, 0L, 3L))
})

test_that("the coverage-file sample matches the cytosine-report sample", {
  x <- read_target_counts(toy_file("toy.h5"))
  expect_identical(unname(x$meth[, 1]), unname(x$meth[, 2]))
  expect_identical(unname(x$cov[, 1]), unname(x$cov[, 2]))
})

test_that("CpG selection keeps file order and samples keep the requested order", {
  h5 <- toy_file("toy.h5")
  y <- read_target_counts(h5, cpg_ids = c("chrX.1.1", "chr1.3.3"),
                          samples = c("sample_b", "sample_a"))
  expect_identical(rownames(y$cov), c("chr1.3.3", "chrX.1.1"))
  expect_identical(colnames(y$cov), c("sample_b", "sample_a"))
  expect_identical(y$cpgs$cpg_index, c(0L, 2L))
  expect_identical(y$samples$sample_id, c("sample_b", "sample_a"))

  expect_identical(select_target_cpgs(h5, regions = "chr1:1-5"), 0L)
  expect_identical(select_target_cpgs(h5, regions = "X:1-1"), 2L)
  expect_identical(select_target_cpgs(h5, regions = "chr1:1,000-2,000"), integer())
  expect_identical(select_target_cpgs(h5, regions = data.frame(chr = "chr1", start = 3, end = 6)),
                   0:1)
  expect_identical(select_target_cpgs(h5, cpg_index = 2, regions = "chr1:6-6"), 1:2)
  if (requireNamespace("GenomicRanges", quietly = TRUE)) {
    gr <- GenomicRanges::GRanges("chrX", IRanges::IRanges(1, 10))
    expect_identical(select_target_cpgs(h5, regions = gr), 2L)
  }
})

test_that("spans are read and trimmed to the selection", {
  expect_identical(.span_read(NULL), list(read = NULL, keep = NULL))
  expect_identical(.span_read(3:6), list(read = 3:6, keep = NULL))
  expect_identical(.span_read(c(2L, 4L, 5L)), list(read = 2:5, keep = c(1L, 3L, 4L)))
  expect_identical(.span_read(c(1L, 100L)), list(read = c(1L, 100L), keep = NULL))
  h5 <- toy_file("toy.h5")
  all <- read_target_counts(h5)
  y <- read_target_counts(h5, cpg_index = c(0, 2), samples = "sample_b")
  expect_identical(y$cov, all$cov[c(1, 3), "sample_b", drop = FALSE])
  expect_identical(y$meth, all$meth[c(1, 3), "sample_b", drop = FALSE])
})

test_that("bad selections are errors", {
  h5 <- toy_file("toy.h5")
  expect_error(read_target_counts(h5, samples = "nope"), "nope")
  expect_error(select_target_cpgs(h5, cpg_ids = "chr2.1.1"), "not target CpGs")
  expect_error(select_target_cpgs(h5, cpg_index = 3), "between 0 and 2")
  expect_error(select_target_cpgs(h5, regions = "chr1-100"), "chr7:100-200")
  expect_error(read_target_counts(h5, regions = "chr2:1-100"), "No target CpGs")
  expect_error(read_target_counts(tempfile()), "not found")
})

test_that("beta values use min_cov", {
  h5 <- toy_file("toy.h5")
  b <- read_target_beta(h5)
  expect_equal(unname(b[, "sample_a"]), c(0.6, NA, 1 / 3))
  expect_true(is.na(read_target_beta(h5, min_cov = 5)["chrX.1.1", "sample_a"]))
})
