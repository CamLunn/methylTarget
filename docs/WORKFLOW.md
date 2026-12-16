# Workflow

This guide covers building a database with the `methyltarget` command line
tool. Reading it in R is covered in the [README](../README.md) and the function
help pages.

## 1. Inputs

**Reports.** One per sample: the unmerged Bismark cytosine report
(`*.CpG_report.txt.gz`, written by nf-core/methylseq with `--cytosine_report`),
a DRAGEN cytosine report, or a Bismark coverage file. See
[FORMAT.md](FORMAT.md) for how each is read.

**Samplesheet.** Tab-separated, one row per sample:

```text
sample_id   cx_path                                     input_format       batch
sample_001  /data/batch1/sample_001.CpG_report.txt.gz   bismark-cytosine   batch1
sample_002  /data/batch2/sample_002.CpG_report.txt.gz   bismark-cytosine   batch2
```

- `sample_id` and `cx_path` are required (`--sample-column` and
  `--path-column` change the names); `input_format` is optional and defaults
  to `auto`.
- Other columns, such as `batch` here, are stored in the file and become the
  sample data of `BSseq` objects.
- Relative paths are relative to the samplesheet's folder.
- Sample IDs must be unique. A sample sequenced in two batches needs two IDs,
  or one merged report.

Check it before running anything:

```sh
methyltarget check --samplesheet samplesheet.tsv --verify-format
```

**Reference and targets.** The FASTA used for alignment, and the panel's target
regions as a BED file (0-based, half-open) on the same assembly. `1` and `chr1`
naming both work.

## 2. The target CpGs

```sh
methyltarget prepare --reference-fasta genome.fa --targets-bed targets.bed --outdir results
```

This writes `results/target_cpgs.tsv.gz`, every reference CpG inside a target
region, with columns `cpg_index chr pos end` (1-based, `end == pos`). These are
the rows of every matrix, and the file is also the target CpG input of the CpG
annotation database.

- `--overlap c` (default) keeps a CpG when its C is inside a region; `--overlap any`
  also keeps it when only its G is.
- `--chromosomes human` (default: chr1–22, X, Y), `mouse`, or a list such as
  `chr1,chr2,chrM`. Reads on other contigs count as off-target.

`target_cpgs.json` records the FASTA and BED checksums and a fingerprint of the
CpG list. `prepare` reuses an existing list and refuses to replace one built
from a different BED unless given `--force`.

## 3. Extract and assemble

On one machine, `methyltarget run` does everything:

```sh
methyltarget run --samplesheet samplesheet.tsv --reference-fasta genome.fa \
  --targets-bed targets.bed --outdir results --workers 4 \
  --provenance nfcore_methylseq=4.2.0 --provenance deduplicated=false
```

The steps can also be run separately: `prepare`, then `extract` (all samples,
or one batch with `--batch-index` and `--batch-size`), then `assemble`.

`--provenance KEY=VALUE` notes are stored in the HDF5 file and
`run_summary.json`. Use them for facts the reports don't carry: pipeline
version, aligner, whether duplicates were removed, where the BED came from.

## 4. Slurm

```sh
cp workflow/config.example.sh my_config.sh    # or assays/<panel>/config.sh
# edit paths, the environment line, partition and resources
workflow/submit.sh my_config.sh --dry-run     # print the sbatch commands
workflow/submit.sh my_config.sh
```

The launcher checks the samplesheet on the login node, copies the config,
samplesheet and git commit to `OUTDIR/provenance/<timestamp>/`, and submits
three jobs, plus a fourth when `HIST_RDS` is set:

| Job | Does | Default resources |
|---|---|---|
| `mt_prepare` | builds or reuses the target CpG list | 1 CPU, 16 GB, 4 h |
| `mt_extract` | array; `BATCH_SIZE` samples per task, `WORKERS_PER_BATCH` read at once | 8 CPU, 64 GB, 12 h |
| `mt_assemble` | writes and checks the HDF5 file once every extract task has succeeded | 1 CPU, 32 GB, 12 h |
| `mt_hist` | writes the coverage histograms to `HIST_RDS` with `export_coverage_hist_rds()` | 1 CPU, 8 GB, 1 h |

700 samples at `BATCH_SIZE=48` make 15 array tasks, at most
`MAX_CONCURRENT_BATCHES` running at once. Reading many gzipped reports at once
is usually limited by the shared file system rather than by CPUs, so raise
concurrency slowly. Partition, account, extra `sbatch` flags and the command
that loads the environment are all set in the config; see [HPC.md](HPC.md).

`mt_hist` runs R, so `R_ACTIVATE` must give an `Rscript` that can load the
methylTarget R package. The launcher checks this on the login node before
submitting anything.

## 5. Restarts

A sample is extracted again only when something it depends on changed: the
report's path or size, the target CpG list, or the intermediate format.
Otherwise its saved intermediate in `intermediate/sample_npz/` is reused. After
a failure, submit the same command again. `--from extract` skips the target
step; `--from assemble` only rebuilds the HDF5 file; `--from hist` only
rewrites the histogram RDS. `--overwrite-samples`
forces re-extraction.

Every output is written under a temporary name and renamed when complete, so
an interrupted job does not leave a partial file.

## 6. Checking a new build

```sh
methyltarget compare old/methylation.h5 new/methylation.h5 --json compare.json
```

This compares CpG coordinates, each shared sample's methylated and total
counts, the coverage histograms, and the shared columns of the two
`qc/all_samples.qc.tsv` files. Sample order may differ. It exits with status 1
if anything differs.
