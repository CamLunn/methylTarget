# methylTarget

> **Development status:** under active development.

methylTarget turns the per-sample cytosine reports from a targeted bisulfite
capture experiment into on-target methylation matrices for the whole cohort. It
has two parts:

1. a command line tool, `methyltarget` (Python), that reads Bismark or DRAGEN
   reports, keeps the CpGs inside the panel's target regions and writes the
   methylated and total read counts of every sample to one HDF5 file;
2. an R package that reads that file as count or beta matrices, or as a
   `BSseq` object, for all CpGs or selected samples and regions.

It was written for Illumina TruSeq Methyl Capture EPIC processed with
nf-core/methylseq. Other panels work by supplying their target BED; see the
[TruSeq preset](assays/truseq_methylcapture_epic/README.md) for a worked
example. The `BSseq` objects and matrices are the inputs of
[methylomeTools](https://github.com/CamLunn/methylomeTools).

## Installation

From a clone of the repository.

Command line tool, in a conda environment (recommended on clusters; see
[HPC setup](docs/HPC.md)):

```sh
mamba env create -f environment.yml      # or conda env create -f environment.yml
conda activate methyltarget
pip install --no-deps .
methyltarget --version
```

R package:

```sh
Rscript inst/examples/install_dependencies.R
R CMD INSTALL .
```

The R package needs R 4.1.0 or later and rhdf5. bsseq, HDF5Array and
DelayedArray are needed for `BSseq` objects.

## Building the database

```sh
methyltarget run \
  --samplesheet samplesheet.tsv \
  --reference-fasta genome.fa \
  --targets-bed panel_targets.bed \
  --outdir results \
  --workers 4 \
  --provenance nfcore_methylseq=4.2.0 --provenance deduplicated=false
```

The samplesheet is tab-separated with `sample_id` and `cx_path` columns (one
row per sample, pointing at its `*.CpG_report.txt.gz`); other columns are kept
as sample metadata. Large cohorts are run as a Slurm array with
`workflow/submit.sh`. [The workflow guide](docs/WORKFLOW.md) covers inputs,
Slurm, restarts and checking a new build against an old one.

## Reading it in R

```r
library(methylTarget)
h5 <- "results/methylation.h5"

x <- read_target_counts(h5, regions = "chr7:27,100,000-27,250,000")
x$meth; x$cov                          # CpGs x samples, rownames = cpg_id
beta <- read_target_beta(h5, samples = c("s1", "s2"), min_cov = 10)
bs <- read_target_bsseq(h5)            # or backend = "hdf5" for large cohorts
```

## Main functions

| Task | Functions |
|---|---|
| File contents | `target_h5_info()`, `target_samples()`, `target_cpgs()`, `select_target_cpgs()` |
| Counts and beta values | `read_target_counts()`, `read_target_counts_filtered()`, `read_target_beta()` |
| BSseq objects | `read_target_bsseq()`, `counts_to_bsseq()` |
| Coverage cutoffs | `coverage_cutoffs_from_hist()`, `apply_sample_coverage_cutoffs()`, `coverage_hist_list()`, `export_coverage_hist_rds()` |

Command line: `methyltarget prepare | check | extract | assemble | run | compare | cutoffs | info`.
Run `methyltarget <command> --help` for the options.

Conventions:

- Matrices have CpGs in rows and samples in columns.
- `cpg_id` is `chr.pos.pos`, where `pos` is the 1-based position of the C on
  the plus strand. Both strands of a CpG are counted together. This is the
  `cpg_id` used by the CpG annotation database and methylomeTools' database
  helpers.
- A CpG with no reads in a sample is `NA` in `read_target_counts()` (or 0
  with `missing = "zero"`, as in `BSseq` objects).
- The database holds raw counts. Coverage filtering is applied when reading.
- No patient data or lab databases are distributed with the package.

## Coverage cutoffs

The file stores each sample's coverage histogram, so per-sample percentiles
can be computed without reading the coverage matrix:

```r
cut <- coverage_cutoffs_from_hist(h5, lo.count = 10, hi.perc = 99.9)
x <- read_target_counts(h5, regions = my_regions)
x <- apply_sample_coverage_cutoffs(x, cut, lo.count = 10)
bs <- counts_to_bsseq(x)
```

For a whole cohort, `read_target_counts_filtered()` does these steps in blocks
of CpGs, optionally with several R processes, and drops CpGs that are missing
in too many samples:

```r
x <- read_target_counts_filtered(h5, lo.count = 10, hi.perc = 99.9,
                                 max_missing_prop = 0.2, workers = 20)
bs <- counts_to_bsseq(x)
```

The percentiles are taken over all of a sample's target CpGs, so they are the
same whichever CpGs are read. On a matrix of all target CpGs the result equals
`methylomeTools::mask_matrices_by_coverage()` with the same `lo.count`,
`hi.count`, `lo.perc` and `hi.perc`.

These cutoffs are modelled on `filterByCoverage()` from methylKit (Akalin et
al. 2012) and use its argument names. methylKit filters each sample's loaded
methylation calls; methylTarget is meant for cohorts of hundreds of samples and
millions of CpGs, so the percentiles come from the histograms stored when the
database is built, and no coverage matrix has to be read to compute them.

## Example and further documentation

A three-CpG toy dataset is installed with the package:

```r
source(system.file("examples", "quickstart.R", package = "methylTarget"))
```

- [Workflow: inputs, running, Slurm, restarts](docs/WORKFLOW.md)
- [File formats and QC definitions](docs/FORMAT.md)
- [HPC setup](docs/HPC.md)
- [TruSeq Methyl Capture EPIC preset](assays/truseq_methylcapture_epic/README.md)
- [Changes](docs/CHANGES.md)
- Function help: `?read_target_counts`, `?coverage_cutoffs_from_hist`, and so on.

## Tests

```sh
pip install .
R CMD INSTALL .
Rscript -e 'testthat::test_local()'
```

The tests use the toy data in `inst/extdata/toy`. Tests of the command line
tool are skipped when `methyltarget` is not on the `PATH`.

## Current limitations

- Human (`chr1` to `chr22`, `X`, `Y`) and mouse chromosome sets are built in;
  other genomes need `--chromosomes` with an explicit list.
- On-target QC counts CpG read observations, not unique fragments. Use Picard
  `CollectHsMetrics` for fragment-level rates.
- Generated Slurm jobs depend on your cluster's configuration.

## Citation and license

MIT license; see [LICENSE.md](LICENSE.md). Maintainer: Cam Lunn
<cameron.lunn@nyulangone.org>.

Run `citation("methylTarget")` for the software citation. Please also cite
the tools that produced your reports, such as Bismark and nf-core/methylseq,
and bsseq if you use `BSseq` objects. See the
[citation guide](docs/CITATION_GUIDE.md).

## References

- Akalin A, Kormaksson M, Li S, Garrett-Bakelman FE, Figueroa ME, Melnick A,
  Mason CE. methylKit: a comprehensive R package for the analysis of
  genome-wide DNA methylation profiles. *Genome Biology* 2012;13(10):R87.
  https://doi.org/10.1186/gb-2012-13-10-r87
- Hansen KD, Langmead B, Irizarry RA. BSmooth: from whole genome bisulfite
  sequencing reads to differentially methylated regions. *Genome Biology*
  2012;13(10):R83. https://doi.org/10.1186/gb-2012-13-10-r83 (the citation
  for the bsseq package)
