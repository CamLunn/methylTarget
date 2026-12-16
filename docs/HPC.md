# Running on an HPC cluster

## Python environment

The command line tool needs Python 3.9 or later with numpy and h5py. A conda
environment built from `environment.yml` is the most portable choice, because
h5py from conda-forge includes its own HDF5 library and does not depend on the
cluster's HDF5 modules.

For a lab-wide install, build it once in a shared folder:

```sh
mamba env create -f environment.yml -p /shared/envs/methyltarget
conda activate /shared/envs/methyltarget
pip install --no-deps .
```

A plain virtual environment also works where pip can install h5py:

```sh
python3 -m venv /shared/envs/methyltarget-venv
source /shared/envs/methyltarget-venv/bin/activate
pip install .
```

## Slurm config

`workflow/config.example.sh` holds everything cluster-specific; the job script
itself has no `#SBATCH` lines to edit.

- `METHYLTARGET_ACTIVATE`: a shell command that makes `methyltarget` available
  in a batch job, for example
  `'module load miniconda3 && source activate /shared/envs/methyltarget'`.
  Activation runs with unset-variable checks switched off, since conda's
  scripts trip them.
- `METHYLTARGET_CMD`: the command itself, normally `methyltarget`. With a
  container, set it to something like
  `"apptainer exec /shared/methyltarget.sif methyltarget"` and leave
  `METHYLTARGET_ACTIVATE` empty.
- `R_ACTIVATE`: only needed when `HIST_RDS` is set. A shell command that makes
  `Rscript` and the methylTarget R package available, for example
  `'module load r/4.4.1 && export R_LIBS_USER=/your/shared/Rlibs'`.
- `SLURM_PARTITION`, `SLURM_ACCOUNT`, `SLURM_EXTRA_ARGS`: passed to `sbatch`.
- Time and memory per step, `BATCH_SIZE`, `WORKERS_PER_BATCH` and
  `MAX_CONCURRENT_BATCHES`.

The launcher runs `methyltarget check` on the login node, so the environment
must also work there. Use `--no-check` to skip this.

## R package

Install the R package into a library that both interactive sessions and
compute nodes can read:

```sh
Rscript inst/examples/install_dependencies.R --lib /your/shared/Rlibs
export R_LIBS_USER="/your/shared/Rlibs"
R CMD INSTALL --library="$R_LIBS_USER" .
```

For large cohorts, `read_target_bsseq(h5, backend = "hdf5")` keeps the counts on
disk. Copying the HDF5 file to node-local scratch first (`cp file.h5 $TMPDIR/`)
is faster than reading it over a shared file system many times.
