#!/usr/bin/env bash
# Submit the methylTarget workflow to Slurm: prepare -> extract (array) -> assemble -> hist (optional).
#
#   workflow/submit.sh my_config.sh                 # everything
#   workflow/submit.sh my_config.sh --dry-run       # print the sbatch commands only
#   workflow/submit.sh my_config.sh --from extract  # reuse the existing target universe
#   workflow/submit.sh my_config.sh --from assemble # only rebuild the HDF5
#   workflow/submit.sh my_config.sh --from hist     # only rewrite the histogram RDS
#
# Samples already extracted for the same report file and target universe are
# reused, so resubmitting after a failure only redoes what is missing.
set -euo pipefail

usage() { sed -n '2,10p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-1}"; }
[[ $# -ge 1 ]] || usage
[[ "$1" == "-h" || "$1" == "--help" ]] && usage 0

CONFIG="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; shift
FROM="prepare"; DRY_RUN=0; CHECK=1
while [[ $# -gt 0 ]]; do
  case "$1" in
    --from) FROM="$2"; shift 2 ;;
    --dry-run) DRY_RUN=1; shift ;;
    --no-check) CHECK=0; shift ;;
    -h|--help) usage 0 ;;
    *) echo "Unknown option: $1" >&2; usage ;;
  esac
done
case "$FROM" in prepare|extract|assemble|hist) ;; *) echo "--from must be prepare, extract, assemble or hist" >&2; exit 1 ;; esac

WORKFLOW_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$WORKFLOW_DIR")"
# shellcheck disable=SC1090
source "$CONFIG"

die() { echo "ERROR: $*" >&2; exit 1; }
[[ -f "$SAMPLESHEET" ]] || die "Samplesheet not found: $SAMPLESHEET"
if [[ "$FROM" == "prepare" ]]; then
  [[ -f "$REFERENCE_FASTA" ]] || die "Reference FASTA not found: $REFERENCE_FASTA"
  [[ -f "$TARGETS_BED" ]] || die "Targets BED not found: $TARGETS_BED"
elif [[ ! -f "$OUTDIR/target_cpgs.tsv.gz" ]]; then
  die "No target universe in $OUTDIR; start with --from prepare"
fi
if [[ "$FROM" == "hist" ]]; then
  [[ -n "${HIST_RDS:-}" ]] || die "Set HIST_RDS in the config to use --from hist"
  [[ -f "$OUTDIR/$H5_NAME" ]] || die "No $OUTDIR/$H5_NAME yet; start with --from assemble"
fi

N_SAMPLES=$(awk -F'\t' 'NR > 1 && $0 !~ /^[[:space:]]*$/ {n++} END {print n+0}' "$SAMPLESHEET")
(( N_SAMPLES > 0 )) || die "Samplesheet has no sample rows"
N_BATCHES=$(( (N_SAMPLES + BATCH_SIZE - 1) / BATCH_SIZE ))

# Validate the samplesheet on the login node before anything is queued.
if (( CHECK )); then
  (
    if [[ -n "${METHYLTARGET_ACTIVATE:-}" ]]; then set +u; eval "$METHYLTARGET_ACTIVATE"; set -u; fi
    read -r -a MT <<< "${METHYLTARGET_CMD:-methyltarget}"
    "${MT[@]}" --version
    "${MT[@]}" check --samplesheet "$SAMPLESHEET"
  ) || die "Samplesheet check failed (skip with --no-check)"
  if [[ -n "${HIST_RDS:-}" ]]; then
    (
      if [[ -n "${R_ACTIVATE:-}" ]]; then set +u; eval "$R_ACTIVATE"; set -u; fi
      Rscript -e 'suppressPackageStartupMessages(library(methylTarget))'
    ) || die "R_ACTIVATE does not give an R that can load methylTarget (needed for HIST_RDS)"
  fi
fi

SB=(sbatch --parsable)
[[ -n "${SLURM_PARTITION:-}" ]] && SB+=(--partition="$SLURM_PARTITION")
[[ -n "${SLURM_ACCOUNT:-}" ]] && SB+=(--account="$SLURM_ACCOUNT")
SB+=("${SLURM_EXTRA_ARGS[@]+"${SLURM_EXTRA_ARGS[@]}"}")
STEP_SCRIPT="$WORKFLOW_DIR/run_step.sbatch"

submit() {  # submit <name> <dependency-or-empty> <extra sbatch args...> -- <step>
  local name="$1" dep="$2"; shift 2
  local extra=()
  while [[ "$1" != "--" ]]; do extra+=("$1"); shift; done
  shift
  local cmd=("${SB[@]}" --job-name="mt_$name" "${extra[@]}")
  [[ -n "$dep" ]] && cmd+=(--dependency="afterok:$dep")
  cmd+=("$STEP_SCRIPT" "$CONFIG" "$1")
  if (( DRY_RUN )); then
    echo "${cmd[*]}" >&2
    echo "DRYRUN_$name"
  else
    "${cmd[@]}"
  fi
}

if (( ! DRY_RUN )); then
  mkdir -p "$LOG_DIR"
  STAMP="$(date +%Y%m%d_%H%M%S)"
  PROV_DIR="$OUTDIR/provenance/$STAMP"
  mkdir -p "$PROV_DIR"
  cp "$CONFIG" "$PROV_DIR/config.sh"
  cp "$SAMPLESHEET" "$PROV_DIR/samplesheet.tsv"
  { echo "submitted_at=$(date -Is)"; echo "submitted_by=${USER:-unknown}"; echo "from_step=$FROM"
    echo "repo=$REPO_DIR"
    echo "git_commit=$(git -C "$REPO_DIR" rev-parse HEAD 2>/dev/null || echo none)"
    echo "git_dirty=$(git -C "$REPO_DIR" status --porcelain 2>/dev/null | grep -q . && echo yes || echo no)"
  } > "$PROV_DIR/submission.txt"
fi

DEP=""
if [[ "$FROM" == "prepare" ]]; then
  DEP=$(submit prepare "" --time="$PREPARE_TIME" --mem="$PREPARE_MEM" --cpus-per-task=1 \
        --output="$LOG_DIR/prepare_%j.out" --error="$LOG_DIR/prepare_%j.err" -- prepare)
fi
if [[ "$FROM" == "prepare" || "$FROM" == "extract" ]]; then
  DEP=$(submit extract "$DEP" --time="$EXTRACT_TIME" --mem="$EXTRACT_MEM" --cpus-per-task="$WORKERS_PER_BATCH" \
        --array="0-$((N_BATCHES - 1))%${MAX_CONCURRENT_BATCHES}" \
        --output="$LOG_DIR/extract_%A_%a.out" --error="$LOG_DIR/extract_%A_%a.err" -- extract)
fi
if [[ "$FROM" != "hist" ]]; then
  DEP=$(submit assemble "$DEP" --time="$ASSEMBLE_TIME" --mem="$ASSEMBLE_MEM" --cpus-per-task=1 \
        --output="$LOG_DIR/assemble_%j.out" --error="$LOG_DIR/assemble_%j.err" -- assemble)
fi
if [[ -n "${HIST_RDS:-}" ]]; then
  DEP=$(submit hist "$DEP" --time="${HIST_TIME:-01:00:00}" --mem="${HIST_MEM:-8G}" --cpus-per-task=1 \
        --output="$LOG_DIR/hist_%j.out" --error="$LOG_DIR/hist_%j.err" -- hist)
fi

echo "Submitted $N_SAMPLES sample(s) in $N_BATCHES batch(es) of up to $BATCH_SIZE (from: $FROM)"
echo "  final job: $DEP  ->  $OUTDIR/$H5_NAME${HIST_RDS:+ and $HIST_RDS}"
echo "  logs:      $LOG_DIR"
