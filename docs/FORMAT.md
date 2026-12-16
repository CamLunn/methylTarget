# File formats

## Reports

| `input_format` | Columns | Typical file |
|---|---|---|
| `bismark-cytosine` | chrom, pos, strand, meth, unmeth, context, trinucleotide | `*.CpG_report.txt.gz` |
| `dragen-cytosine` | same layout | DRAGEN cytosine report |
| `bismark-coverage` | chrom, start, end, percent, meth, unmeth | `*.bismark.cov.gz`, coverage2cytosine `--merge_CpG` output |
| `auto` | detected from the first data line | any of the above |

Only CG context is used. In cytosine reports, `+` records keep their position
and `-` records move to `pos - 1`, so both strands of a CpG are added together
at the C on the plus strand. Use the unmerged report; methylTarget merges the
strands itself.

Coverage files have no strand column and report minus-strand calls on the G of
the CpG. A record at `start` is given to the target CpG at `start` if there is
one, otherwise to the target CpG at `start - 1`.

## Output folder

```text
OUTDIR/
├── methylation.h5              # name set by --h5-name
├── target_cpgs.tsv.gz          # the target CpGs (matrix rows)
├── target_cpgs.json            # FASTA/BED checksums and CpG list fingerprint
├── sample_manifest.tsv
├── run_summary.json            # versions, provenance notes, samplesheet checksum
├── qc/
│   ├── all_samples.qc.tsv
│   ├── target_cpgs.by_chrom.tsv
│   └── samples/*.qc.json
├── intermediate/sample_npz/    # per-sample counts, reused on restart
├── logs/                       # Slurm only
└── provenance/<timestamp>/     # Slurm only
```

## HDF5 layout (schema 2.0)

Shapes as h5py reports them. R reports the matrices transposed (samples x
CpGs); the R functions handle this.

| Dataset | Type, shape | Contents |
|---|---|---|
| `/meth` | int32 (CpGs, samples) | methylated reads; -1 = no reads |
| `/coverage` | int32 (CpGs, samples) | methylated + unmethylated reads; -1 = no reads |
| `/chr`, `/pos`, `/cpg_index` | per CpG | `pos` is the 1-based plus-strand C; `cpg_index` is 0-based |
| `/sample_id` | per sample | |
| `/sample_metadata/<column>` | per sample, text | extra samplesheet columns |
| `/coverage_histogram/counts` | uint64 (samples, maximum coverage) | `[i, v-1]` = number of target CpGs with coverage exactly `v` in sample `i` |
| `/coverage_histogram/coverage_values` | uint32 | 1 to the maximum coverage |

File attributes: `schema_version`, `created_by`, `missing_value` (-1),
`universe_sha256`, `universe_json` (contents of `target_cpgs.json`),
`provenance_json` (the `--provenance` notes) and `environment_json` (software
versions).

A CpG with no reads is -1, not 0. `/meth` can be 0 where coverage is positive.
Histograms leave out CpGs without reads and apply no limits, so each sample's
histogram adds up to its number of observed target CpGs.

## QC

`qc/samples/<sample>.qc.json`, collected in `qc/all_samples.qc.tsv`.

On- and off-target statistics come in two forms:

- records: CpG report lines (per strand) with at least one read,
  `n_on_target_records` and `n_off_target_records`;
- read observations: methylated + unmethylated counts,
  `n_on_target_read_observations` and `n_off_target_read_observations`, with
  percentage `on / (on + off)`.

Read observations are not unique fragments. One fragment covering several CpGs
counts once per CpG, and a cytosine report can't tell reads apart. For a
fragment-level on-target rate use Picard `CollectHsMetrics`
(nf-core/methylseq `--collecthsmetrics`).

Coverage thresholds use all target CpGs as the denominator:
`target_pct_cov_ge_X = 100 * target_n_cov_ge_X / n_target_cpg_total`. So
`target_pct_cov_ge_1` is the percentage of target CpGs with any reads. The
mean, SD, median and percentiles describe observed target CpGs only.
