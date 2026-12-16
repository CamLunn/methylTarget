#!/usr/bin/env bash
# Rebuild toy.h5 from the toy inputs with the methyltarget command line tool.
# Run from this folder after changing the inputs or the HDF5 layout.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
methyltarget run --samplesheet samplesheet.tsv --reference-fasta reference.fa \
  --targets-bed targets.bed --outdir "$out" --workers 1 --provenance assay=toy
cp "$out/methylation.h5" toy.h5
echo "Wrote $(pwd)/toy.h5"
