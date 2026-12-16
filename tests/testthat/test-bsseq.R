test_that("BSseq objects hold the counts with missing reads as zero", {
  skip_if_not_installed("bsseq")
  h5 <- toy_file("toy.h5")
  bs <- read_target_bsseq(h5)
  expect_equal(as.vector(as.matrix(bsseq::getCoverage(bs, type = "Cov"))[, 1]), c(10, 0, 3))
  expect_equal(as.vector(as.matrix(bsseq::getCoverage(bs, type = "M"))[, 1]), c(6, 0, 1))
  expect_identical(bsseq::sampleNames(bs), c("sample_a", "sample_b"))
  expect_identical(as.character(GenomicRanges::seqnames(bs)), c("chr1", "chr1", "chrX"))
  expect_identical(bsseq::pData(bs)$batch, c("batch1", "batch2"))

  x <- apply_sample_coverage_cutoffs(read_target_counts(h5, regions = "chr1:1-10"), lo.count = 5)
  bs2 <- counts_to_bsseq(x)
  expect_equal(dim(bs2), c(2L, 2L))
  expect_equal(as.vector(as.matrix(bsseq::getCoverage(bs2, type = "Cov"))[, 1]), c(10, 0))
})

test_that("the HDF5 backend gives the same counts", {
  skip_if_not_installed("bsseq")
  skip_if_not_installed("HDF5Array")
  h5 <- toy_file("toy.h5")
  a <- read_target_bsseq(h5, samples = "sample_b", regions = "chrX:1-1")
  b <- read_target_bsseq(h5, samples = "sample_b", regions = "chrX:1-1", backend = "hdf5")
  expect_equal(as.matrix(bsseq::getCoverage(b, type = "M")),
               as.matrix(bsseq::getCoverage(a, type = "M")), ignore_attr = TRUE)
  expect_equal(as.matrix(bsseq::getCoverage(b, type = "Cov")),
               as.matrix(bsseq::getCoverage(a, type = "Cov")), ignore_attr = TRUE)
})
