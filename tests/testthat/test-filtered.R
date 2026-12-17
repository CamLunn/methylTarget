test_that("without limits the counts equal read_target_counts()", {
  h5 <- toy_file("toy.h5")
  x <- read_target_counts_filtered(h5)
  y <- read_target_counts(h5)
  expect_identical(x$meth, y$meth)
  expect_identical(x$cov, y$cov)
  expect_identical(x$cpgs, y$cpgs)
  expect_identical(x$samples, y$samples)
  expect_identical(x$settings$n_read, 3L)
})

test_that("coverage limits and the missingness filter match the step-by-step result", {
  h5 <- toy_file("toy.h5")
  x <- read_target_counts_filtered(h5, lo.count = 1, hi.perc = 50, max_missing_prop = 0.5)
  cut <- coverage_cutoffs_from_hist(h5, lo.count = 1, hi.perc = 50)
  y <- apply_sample_coverage_cutoffs(read_target_counts(h5), cut, lo.count = 1)
  keep <- rowMeans(is.na(y$cov)) <= 0.5
  expect_identical(x$cov, y$cov[keep, , drop = FALSE])
  expect_identical(x$meth, y$meth[keep, , drop = FALSE])
  expect_identical(x$cutoffs, cut)

  z <- read_target_counts_filtered(h5, lo.count = 5, max_missing_prop = 0.5)
  expect_identical(rownames(z$cov), "chr1.3.3")   # chr1:6 has no reads, chrX:1 only 3
  expect_identical(z$cpgs$cpg_index, 0L)
})

test_that("results don't depend on block size", {
  h5 <- toy_file("toy.h5")
  a <- read_target_counts_filtered(h5, lo.count = 2, max_missing_prop = 0.5)
  b <- read_target_counts_filtered(h5, lo.count = 2, max_missing_prop = 0.5, block_size = 1)
  expect_identical(a[c("meth", "cov", "cpgs", "samples", "cutoffs")],
                   b[c("meth", "cov", "cpgs", "samples", "cutoffs")])
})

test_that("CpG and sample selections are passed through", {
  h5 <- toy_file("toy.h5")
  x <- read_target_counts_filtered(h5, samples = "sample_b", regions = "chr1:1-10")
  expect_identical(dimnames(x$cov), list(c("chr1.3.3", "chr1.6.6"), "sample_b"))
  expect_identical(x$cutoffs$sample_id, "sample_b")
  none <- read_target_counts_filtered(h5, lo.count = 100, max_missing_prop = 0)
  expect_identical(dim(none$cov), c(0L, 2L))
  expect_identical(nrow(none$cpgs), 0L)
})

test_that("bad arguments are errors", {
  h5 <- toy_file("toy.h5")
  expect_error(read_target_counts_filtered(h5, max_missing_prop = 2), "\\[0, 1\\]")
  expect_error(read_target_counts_filtered(h5, workers = 0), "workers")
  expect_error(read_target_counts_filtered(h5, block_size = 0), "block_size")
  expect_error(read_target_counts_filtered(h5, regions = "chr2:1-100"), "No target CpGs")
})

test_that("several workers give the same result as one", {
  skip_on_cran()
  # Cluster processes load the installed package, so it must be installed.
  skip_if(!length(find.package("methylTarget", lib.loc = .libPaths(), quiet = TRUE)),
          "methylTarget is not installed")
  h5 <- toy_file("toy.h5")
  one <- read_target_counts_filtered(h5, lo.count = 2, max_missing_prop = 0.5, block_size = 1)
  two <- read_target_counts_filtered(h5, lo.count = 2, max_missing_prop = 0.5, block_size = 1,
                                     workers = 2)
  expect_identical(two[c("meth", "cov", "cpgs", "samples", "cutoffs")],
                   one[c("meth", "cov", "cpgs", "samples", "cutoffs")])
})
