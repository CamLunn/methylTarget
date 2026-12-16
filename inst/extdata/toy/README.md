# Toy data

A three-CpG "panel" used by the examples and tests.

| File | Contents |
|---|---|
| `reference.fa` | chromosomes `1` (CpGs at 3 and 6), `X` (CpG at 1) and `MT` |
| `targets.bed` | targets covering all of chr1 and chrX |
| `sample_a.CpG_report.txt.gz` | Bismark cytosine report: both strands of chr1:3, a zero-coverage chr1:6, chrX:1 on the minus strand, an off-target chr1:9, an MT record and a CHG record |
| `sample_b.bismark.cov.gz` | the same calls as a Bismark coverage file (minus-strand calls on the G) |
| `samplesheet.tsv` | both samples, with a `batch` column |
| `toy.h5` | the assembled result; rebuild with `make_toy_h5.sh` |

Both samples should give identical counts: chr1:3 has 6 of 10 reads
methylated, chr1:6 has no reads, and chrX:1 has 1 of 3.
