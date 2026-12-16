#!/usr/bin/env bash
# methylTarget config preset: Illumina TruSeq Methyl Capture EPIC on GRCh38.
# Copy, set the /path/to/ values and the environment/Slurm section, then:
#   workflow/submit.sh my_truseq_config.sh
# Sourced by the launcher and by every job, so it must stay plain bash.

# ---- Inputs ------------------------------------------------------------------
SAMPLESHEET="/path/to/samplesheet.tsv"      # sample_id, cx_path[, input_format, any metadata...]
REFERENCE_FASTA="/path/to/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa"
TARGETS_BED="/path/to/truseq_target_GRCh38.bed"  # TruSeq Methyl Capture EPIC targets, GRCh38
CHROMOSOMES="human"                         # human | mouse | comma-separated list
CPG_OVERLAP="c"                             # c: CpG's C inside a target; any: C or G inside

# ---- Output ------------------------------------------------------------------
OUTDIR="/path/to/output"
H5_NAME="TruSeq_methylome.h5"

# Optional: after assembly, write the coverage histograms as an RDS file with
# the methylTarget R package. Leave empty to skip this step.
HIST_RDS="$OUTDIR/${H5_NAME%.h5}.coverage_hist.rds"

# Optional notes stored in the HDF5 and run_summary.json (one KEY=VALUE per entry).
PROVENANCE=(
  "assay=Illumina TruSeq Methyl Capture EPIC"
  "reference=GRCh38 primary assembly (Ensembl)"
  "nfcore_methylseq=4.2.0"
  "aligner=bismark"
  "deduplicated=false"
  # "targets_bed_source=<where the BED came from, liftOver chain>"
)

# ---- Software environment ----------------------------------------------------
# A command that puts `methyltarget` on PATH inside a batch job. Examples:
#   conda/mamba : 'source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate methyltarget'
#   module+conda: 'module load miniconda3 && source activate /shared/envs/methyltarget'
#   venv        : 'source /shared/envs/methyltarget-venv/bin/activate'
#   apptainer   : leave empty and set METHYLTARGET_CMD below
METHYLTARGET_ACTIVATE='source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate methyltarget'
METHYLTARGET_CMD="methyltarget"   # e.g. "apptainer exec /shared/methyltarget.sif methyltarget"
# Only used with HIST_RDS: a command that makes Rscript and the methylTarget R
# package available, e.g. 'module load r/4.4.1 && export R_LIBS_USER=/shared/Rlibs'
R_ACTIVATE=""

# ---- Slurm ---------------------------------------------------------------------
SLURM_PARTITION=""          # empty = cluster default
SLURM_ACCOUNT=""            # empty = none
SLURM_EXTRA_ARGS=()         # e.g. (--qos=normal --mail-type=FAIL)
LOG_DIR="$OUTDIR/logs"

PREPARE_TIME="04:00:00";  PREPARE_MEM="16G"
EXTRACT_TIME="12:00:00";  EXTRACT_MEM="64G"
ASSEMBLE_TIME="12:00:00"; ASSEMBLE_MEM="32G"
HIST_TIME="01:00:00";     HIST_MEM="8G"

BATCH_SIZE=48               # samples per array task
WORKERS_PER_BATCH=8         # reports read in parallel inside one task (= CPUs requested)
MAX_CONCURRENT_BATCHES=4    # array throttle; shared storage, not CPU, is usually the limit

# ---- HDF5 layout ---------------------------------------------------------------
COMPRESSION="gzip"; COMPRESSION_LEVEL=4
CHUNK_CPGS=50000
CHUNK_SAMPLES=1             # raise (e.g. 16) if you mostly read regions across many samples
