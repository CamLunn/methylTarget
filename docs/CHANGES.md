# Changes

## 0.1.0.9002

- New `read_target_counts_filtered()`: reads counts in blocks of CpGs, applies
  per-sample coverage limits, drops CpGs missing in more than
  `max_missing_prop` of samples, and can read the blocks with several R
  processes (`workers`). The result doesn't depend on `block_size` or
  `workers`.

## 0.1.0.9001

- `read_target_counts()` and `read_target_bsseq()` are much faster for a
  scattered subset of samples (or CpGs). They now read the contiguous span
  around the selection and drop the extra columns in R, instead of passing
  the scattered indices to rhdf5, which handles each run of consecutive
  indices separately.

## 0.1.0.9000

First version in this repository. It replaces an internal script
(`methylseq-methylation-db` 1.2.1). For the same inputs, the target CpG list,
counts, coverage histograms and shared QC values are identical to 1.2.1.
Intermediate files from 1.2.1 are not reused, so start new builds from the
reports.

Checked on the full TruSeq cohort with `methyltarget compare`: counts,
coverage histograms and all 41 shared QC columns were identical to the 1.2.1
database for 740 samples and 3,346,490 target CpGs.

### Fixes that can change results

- `bismark-coverage` input: minus-strand calls, which coverage files report on
  the G, were counted as off-target, losing about half of each CpG's reads.
  They are now added to their CpG.
- Rebuilding the target CpG list from a different BED could reuse sample
  intermediates indexed against the old list, putting counts on the wrong
  CpGs. Intermediates now record the list's fingerprint and are extracted
  again when it changes. `prepare` refuses to replace a list built from a
  different BED unless given `--force`.

### Other changes

- The command line tool is an installable package (`pip install .`) with the
  commands `prepare`, `check`, `extract`, `assemble`, `run`, `compare`,
  `cutoffs` and `info`.
- New R package for reading the file: counts, beta values, selection by sample,
  CpG or region, `BSseq` objects in memory or on disk, and coverage cutoffs.
  `truseq_cutoffs_from_hdf5_hist()` still works but is deprecated; use
  `coverage_cutoffs_from_hist()`.
- HDF5 schema 2.0 adds the CpG list fingerprint, FASTA and BED checksums,
  `--provenance` notes, software versions and samplesheet columns
  (`/sample_metadata`).
- Chromosome sets (`--chromosomes`) and `--overlap any`.
- The Slurm workflow reads everything cluster-specific from one config file,
  records each submission in `OUTDIR/provenance/`, and has `--dry-run` and
  `--from`. An optional last job writes the coverage histogram RDS (`HIST_RDS`). Log files no longer depend on the folder `sbatch` was run from.
- Relative report paths are relative to the samplesheet.
- Extraction is about twice as fast.
- QC field `qc_schema_version` is now `qc_version`; new fields
  `universe_sha256`, `intermediate_version` and `methyltarget_version`.
