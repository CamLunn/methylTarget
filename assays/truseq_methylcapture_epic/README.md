# Preset: Illumina TruSeq Methyl Capture EPIC

methylTarget was written for TruSeq Methyl Capture EPIC libraries processed
with nf-core/methylseq and Bismark on GRCh38. Nothing in the code is specific to
this panel: the panel enters only through its target BED. This folder records
the settings used for it, as a worked example for other capture panels.

## Target BED

Use the panel's target regions on the **same assembly and contig naming** as
the FASTA used for alignment. The manifest Illumina distributes may be on
hg19/GRCh37; lift it over to GRCh38 (or use an hg38 version) before running
`methyltarget prepare`. `chr1` vs `1` naming does not matter, since both are accepted.

The BED is not included in this repository. Record where yours came from (file
name, version, liftOver chain) in the `PROVENANCE` entries of your config.

## Upstream: nf-core/methylseq

methylTarget reads the per-sample `*.CpG_report.txt.gz` files, so the one
required nf-core/methylseq option is `--cytosine_report`. An example call with the
settings used for our TruSeq runs (paths are placeholders):

```bash
nextflow run nf-core/methylseq -r 4.2.0 -profile singularity \
  --input samplesheet.csv --outdir outs \
  --fasta GRCh38.primary_assembly.fa --fasta_index GRCh38.primary_assembly.fa.fai \
  --aligner bismark --bismark_index BismarkIndex_GRCh38 \
  --cytosine_report \
  --run_targeted_sequencing --target_regions_file truseq_target_GRCh38.bed \
  --collecthsmetrics \
  --run_qualimap --bamqc_regions_file truseq_target_GRCh38.bed \
  --nextseq_trim 20 --no_overlap --comprehensive --skip_deduplication \
  --clip_r1 8 --clip_r2 8 --three_prime_clip_r2 8
```

Notes:

- `--collecthsmetrics` gives Picard's fragment-level on-target rate. methylTarget's
  on-target QC counts CpG read observations instead (see the main README), so
  the two numbers measure different things.
- `--comprehensive` changes which Bismark context files are written; methylTarget
  keeps only CG-context records and merges the two strands itself.
- These runs used `--skip_deduplication`, so counts include PCR/optical
  duplicates. Record this (`deduplicated=false` in `PROVENANCE`) and don't mix
  deduplicated and non-deduplicated samples in one build without saying so.

## Building the samplesheet

One row per sample, pointing at its `*.CpG_report.txt.gz`. With several nf-core
batch folders:

```bash
{
  printf 'sample_id\tcx_path\tinput_format\tbatch\n'
  for batch in /path/to/batches/*/; do
    find "$batch" -name '*.CpG_report.txt.gz' | sort | while read -r f; do
      printf '%s\t%s\tbismark-cytosine\t%s\n' "$(basename "$f" .CpG_report.txt.gz)" "$f" "$(basename "$batch")"
    done
  done
} > samplesheet.tsv
```

Check the derived sample IDs (nf-core may append suffixes such as
`_bismark_bt2_pe`) and make them unique. A sample sequenced in two batches needs
two IDs, or one merged report.

## Config

`config.sh` in this folder is `workflow/config.example.sh` with the TruSeq
choices filled in; copy it and set your paths.

## Downstream

`OUTDIR/target_cpgs.tsv.gz` is the target CpG input (`TARGET_CPG_TSV`) of the
TruSeq CpG annotation database. Both use `cpg_id = chr.pos.pos`, so matrices
from `read_target_counts()` or `read_target_beta()` join to the database
directly, for example with `methylomeTools::get_metadata_for_beta()`.
