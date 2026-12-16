test_that("histogram quantiles equal stats::quantile(type = 7)", {
  set.seed(3)
  for (i in 1:20) {
    x <- sample(1:60, sample(1:200, 1), replace = TRUE)
    counts <- tabulate(x, nbins = 60)
    for (p in c(0, 0.01, 0.25, 0.5, 0.9, 0.999, 1))
      expect_equal(.quantile_type7_hist(counts, p), unname(stats::quantile(x, p, type = 7)))
  }
  expect_true(is.na(.quantile_type7_hist(integer(5), 0.5)))
})

test_that("cutoffs from the histograms match the coverage matrix", {
  h5 <- toy_file("toy.h5")
  cut <- coverage_cutoffs_from_hist(h5, "sample_a", lo.count = 1, hi.count = 10,
                                    lo.perc = 25, hi.perc = 75)
  expect_equal(unlist(cut[1, -1]), c(sample_lo_cut_raw = 4.75, sample_hi_cut_raw = 8.25,
                                     sample_lo_cut = 5, sample_hi_cut = 8))
  x <- read_target_counts(h5)
  cut2 <- coverage_cutoffs_from_hist(h5, lo.count = 4, hi.perc = 50)
  for (s in colnames(x$cov)) {
    v <- x$cov[, s]
    v <- v[!is.na(v) & v >= 4]
    expect_equal(cut2$sample_hi_cut_raw[cut2$sample_id == s],
                 unname(stats::quantile(v, 0.5, type = 7)))
  }
  expect_true(all(is.na(cut2$sample_lo_cut)))
  expect_error(coverage_cutoffs_from_hist(h5, lo.perc = 120), "\\[0, 100\\]")
  expect_error(coverage_cutoffs_from_hist(h5, samples = "nope"), "nope")
})

test_that("per-sample limits drop entries outside the window", {
  h5 <- toy_file("toy.h5")
  x <- read_target_counts(h5)
  w <- apply_sample_coverage_cutoffs(x, lo.count = 5)
  expect_true(is.na(w$cov["chrX.1.1", "sample_a"]))
  expect_identical(w$cov["chr1.3.3", "sample_a"], 10L)
  expect_true(is.na(w$meth["chrX.1.1", "sample_a"]))
  z <- apply_sample_coverage_cutoffs(read_target_counts(h5, missing = "zero"),
                                     coverage_cutoffs_from_hist(h5, hi.perc = 0), fill = "zero")
  expect_identical(unname(z$cov[, "sample_a"]), c(0L, 0L, 3L))
  expect_error(apply_sample_coverage_cutoffs(x$cov), "read_target_counts")
  expect_error(apply_sample_coverage_cutoffs(x, data.frame(sample_id = "sample_a")), "sample_b")
})

test_that("limits match methylomeTools::mask_matrices_by_coverage on all CpGs", {
  skip_if_not_installed("methylomeTools")
  h5 <- toy_file("toy.h5")
  x <- read_target_counts(h5)
  args <- list(lo.count = 2, hi.count = 9, lo.perc = 10, hi.perc = 90)
  cut <- coverage_cutoffs_from_hist(h5, lo.count = args$lo.count, hi.count = args$hi.count,
                                    lo.perc = args$lo.perc, hi.perc = args$hi.perc)
  ours <- apply_sample_coverage_cutoffs(x, cut, lo.count = args$lo.count, hi.count = args$hi.count)
  theirs <- do.call(methylomeTools::mask_matrices_by_coverage,
                    c(list(cov_mat = x$cov, meth_mat = x$meth, return_what = "all",
                           verbose = FALSE), args))
  expect_identical(is.na(ours$cov), is.na(theirs$cov[rownames(x$cov), colnames(x$cov)]))
})

test_that("histograms can be listed and saved", {
  h5 <- toy_file("toy.h5")
  h <- coverage_hist_list(h5)
  expect_identical(names(h), c("sample_a", "sample_b"))
  expect_equal(h$sample_a, c(0, 0, 1, 0, 0, 0, 0, 0, 0, 1))
  expect_equal(sum(h$sample_b), 2)
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f), add = TRUE)
  export_coverage_hist_rds(h5, f)
  saved <- readRDS(f)
  expect_identical(saved$hist, h)
  expect_identical(saved$n_cpg, 3L)
})

test_that("the old cutoff function warns and gives the same result", {
  h5 <- toy_file("toy.h5")
  expect_warning(old <- truseq_cutoffs_from_hdf5_hist(h5, "sample_a", lo.count = 1,
                                                       hi.perc = 75), "deprecated")
  expect_identical(old, coverage_cutoffs_from_hist(h5, "sample_a", lo.count = 1, hi.perc = 75))
})
