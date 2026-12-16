# Toy data in inst/extdata/toy: a 3-CpG panel (chr1:3, chr1:6, chrX:1) and one
# sample written twice, as a Bismark cytosine report (sample_a) and as a
# coverage file (sample_b). toy.h5 is the assembled result.
toy_file <- function(...) system.file("extdata", "toy", ..., package = "methylTarget")

# The methyltarget command line tool, or "" if it isn't installed. Set
# METHYLTARGET_CMD to use another command, e.g. "python3 -m methyltarget".
methyltarget_cmd <- function() {
  cmd <- Sys.getenv("METHYLTARGET_CMD", unset = "")
  if (nzchar(cmd)) return(cmd)
  unname(Sys.which("methyltarget"))
}

skip_without_cli <- function() {
  skip_if(!nzchar(methyltarget_cmd()), "methyltarget command not found")
}

# Run the command line tool; returns the output with the exit status as an attribute.
run_cli <- function(...) {
  parts <- strsplit(methyltarget_cmd(), " ", fixed = TRUE)[[1]]
  args <- c(parts[-1], vapply(list(...), as.character, character(1)))
  out <- suppressWarnings(system2(parts[1], shQuote(args), stdout = TRUE, stderr = TRUE))
  attr(out, "status") <- attr(out, "status") %||% 0L
  out
}

# A fresh copy of the toy inputs, so tests can add files next to them.
copy_toy_inputs <- function() {
  dir <- tempfile("toy_")
  dir.create(dir)
  inputs <- c("reference.fa", "targets.bed", "samplesheet.tsv",
              "sample_a.CpG_report.txt.gz", "sample_b.bismark.cov.gz")
  file.copy(toy_file(inputs), dir)
  dir
}

run_toy <- function(dir, ..., outdir = file.path(dir, "out")) {
  out <- run_cli("run", "--samplesheet", file.path(dir, "samplesheet.tsv"),
                 "--reference-fasta", file.path(dir, "reference.fa"),
                 "--outdir", outdir, "--workers", 1, ...)
  if (!identical(as.integer(attr(out, "status")), 0L)) stop(paste(out, collapse = "\n"))
  outdir
}
