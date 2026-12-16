library(methylTarget)
# Toy file: three target CpGs, and one sample stored twice (from a Bismark
# cytosine report and from a coverage file), so both columns match.
h5 <- system.file("extdata", "toy", "toy.h5", package = "methylTarget")
str(target_h5_info(h5)[c("n_samples", "n_cpg", "schema_version")])
target_samples(h5)
target_cpgs(h5)
x <- read_target_counts(h5)
x$meth
x$cov
read_target_beta(h5, min_cov = 5)
cut <- coverage_cutoffs_from_hist(h5, lo.count = 1, hi.perc = 75)
cut
apply_sample_coverage_cutoffs(x, cut)$cov
if (requireNamespace("bsseq", quietly = TRUE)) {
  bs <- read_target_bsseq(h5, regions = "chr1:1-10")
  print(bs)
}
