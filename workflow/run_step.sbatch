#!/usr/bin/env bash
# One methylTarget step inside a Slurm job.
# Usage (via submit.sh): sbatch ... run_step.sbatch /abs/path/config.sh prepare|extract|assemble|hist
set -euo pipefail

CONFIG="$1"
STEP="$2"
# shellcheck disable=SC1090
source "$CONFIG"

if [[ -n "${METHYLTARGET_ACTIVATE:-}" ]]; then
  # Activation scripts (conda in particular) often reference unset variables.
  set +u
  eval "$METHYLTARGET_ACTIVATE"
  set -u
fi
read -r -a MT <<< "${METHYLTARGET_CMD:-methyltarget}"

SHEET_ARGS=(--samplesheet "$SAMPLESHEET" --outdir "$OUTDIR")
echo "[$(date -Is)] $STEP on $(hostname) with $("${MT[@]}" --version)"

case "$STEP" in
  prepare)
    "${MT[@]}" prepare --reference-fasta "$REFERENCE_FASTA" --targets-bed "$TARGETS_BED" \
      --outdir "$OUTDIR" --chromosomes "$CHROMOSOMES" --overlap "$CPG_OVERLAP"
    ;;
  extract)
    "${MT[@]}" extract "${SHEET_ARGS[@]}" --batch-index "$SLURM_ARRAY_TASK_ID" \
      --batch-size "$BATCH_SIZE" --workers "${SLURM_CPUS_PER_TASK:-1}"
    ;;
  assemble)
    PROV_ARGS=()
    for kv in "${PROVENANCE[@]+"${PROVENANCE[@]}"}"; do PROV_ARGS+=(--provenance "$kv"); done
    "${MT[@]}" assemble "${SHEET_ARGS[@]}" --h5-name "$H5_NAME" \
      --chunk-cpgs "$CHUNK_CPGS" --chunk-samples "$CHUNK_SAMPLES" \
      --compression "$COMPRESSION" --compression-level "$COMPRESSION_LEVEL" \
      "${PROV_ARGS[@]+"${PROV_ARGS[@]}"}"
    ;;
  hist)
    if [[ -n "${R_ACTIVATE:-}" ]]; then
      set +u
      eval "$R_ACTIVATE"
      set -u
    fi
    Rscript -e 'a <- commandArgs(TRUE); methylTarget::export_coverage_hist_rds(a[1], a[2], a[3])' \
      "$OUTDIR/$H5_NAME" "$HIST_RDS" "$OUTDIR/target_cpgs.tsv.gz"
    echo "Wrote $HIST_RDS"
    ;;
  *)
    echo "Unknown step: $STEP" >&2; exit 2 ;;
esac
echo "[$(date -Is)] $STEP finished"
