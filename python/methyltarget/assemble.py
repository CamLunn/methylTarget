"""Assemble sample intermediates into one HDF5 file and validate it.
The layout is described in docs/FORMAT.md.
"""

from __future__ import annotations

import hashlib
import json
import platform
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Sequence

import h5py
import numpy as np

from . import H5_SCHEMA_VERSION, MISSING_INT, __version__
from .common import atomic_write, log, write_json, write_tsv
from .extract import cached_qc, npz_path_for
from .samplesheet import Sample
from .universe import UNIVERSE_JSON, Universe


def environment_versions() -> dict:
    return {"methyltarget": __version__, "python": platform.python_version(),
            "numpy": np.__version__, "h5py": getattr(h5py, "__version__", "unknown"),
            "hdf5": getattr(getattr(h5py, "version", None), "hdf5_version", "unknown")}


def _string_array(values: Sequence[str]) -> np.ndarray:
    return np.asarray(list(values), dtype=h5py.string_dtype("utf-8"))


def load_completed_qc(samples: Sequence[Sample], outdir: Path, universe: Universe) -> list[dict]:
    rows, problems = [], []
    for sample in samples:
        qc, reason = cached_qc(sample, outdir, universe)
        if qc is None:
            problems.append(f"{sample.sample_id}: {reason}")
        else:
            rows.append(qc)
    if problems:
        raise RuntimeError(f"{len(problems)} sample(s) are not extracted for the current target universe "
                           f"and report files; run `methyltarget extract` first. First problems:\n  "
                           + "\n  ".join(problems[:20]))
    return rows


def assemble(universe: Universe, samples: Sequence[Sample], outdir: Path, h5_name: str = "methylation.h5",
             chunk_cpgs: int = 50_000, chunk_samples: int = 1, compression: str = "gzip",
             compression_level: int = 4, provenance: dict | None = None,
             samplesheet_path: str | Path | None = None) -> Path:
    outdir = Path(outdir)
    qc_rows = load_completed_qc(samples, outdir, universe)
    for row in qc_rows:
        row.pop("status", None)
    write_tsv(qc_rows, outdir / "qc" / "all_samples.qc.tsv")
    write_tsv([{"sample_id": s.sample_id, "report_path": s.report_path, "input_format": q["input_format"],
                "npz_path": str(npz_path_for(outdir, s))} for s, q in zip(samples, qc_rows)],
              outdir / "sample_manifest.tsv")

    n_cpg, n_sample = universe.n, len(samples)
    npz_paths = [npz_path_for(outdir, s) for s in samples]
    max_cov = 0
    for sample, path in zip(samples, npz_paths):
        with np.load(path, allow_pickle=False) as data:
            if str(data["universe_sha256"]) != universe.sha256:
                raise RuntimeError(f"{sample.sample_id}: intermediate was built for another target universe")
            if len(data["coverage"]):
                max_cov = max(max_cov, int(data["coverage"].max()))

    universe_info = {}
    universe_json = universe.path.parent / UNIVERSE_JSON
    if universe_json.exists():
        universe_info = json.loads(universe_json.read_text())
    chunk_samples = max(1, min(chunk_samples, n_sample))
    out_h5 = outdir / h5_name
    with atomic_write(out_h5) as tmp:
        with h5py.File(tmp, "w") as h5:
            h5.attrs.update({
                "schema_version": H5_SCHEMA_VERSION,
                "created_by": f"methyltarget {__version__}",
                "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                "missing_value": MISSING_INT,
                "storage": "int32",
                "orientation": "CpGs x samples",
                "coordinate_system": "1-based plus-strand CpG cytosine",
                "cpg_id_format": "chr.pos.pos",
                "universe_sha256": universe.sha256,
                "universe_json": json.dumps(universe_info),
                "provenance_json": json.dumps(provenance or {}),
                "environment_json": json.dumps(environment_versions()),
            })
            kwargs = {"shape": (n_cpg, n_sample), "dtype": "int32", "fillvalue": MISSING_INT,
                      "chunks": (min(chunk_cpgs, n_cpg), chunk_samples)}
            if compression != "none":
                kwargs["compression"] = compression
                if compression == "gzip":
                    kwargs["compression_opts"] = compression_level
            meth_ds = h5.create_dataset("meth", **kwargs)
            cov_ds = h5.create_dataset("coverage", **kwargs)
            h5.create_dataset("sample_id", data=_string_array(s.sample_id for s in samples))
            h5.create_dataset("chr", data=_string_array(universe.chrom), compression="gzip")
            h5.create_dataset("pos", data=universe.pos, compression="gzip")
            h5.create_dataset("cpg_index", data=np.arange(n_cpg, dtype=np.int32), compression="gzip")
            meta_cols = list(dict.fromkeys(c for s in samples for c in s.metadata))
            if meta_cols:
                grp = h5.create_group("sample_metadata")
                for col in meta_cols:
                    name = re.sub(r"[/\s]+", "_", col) or "unnamed"
                    grp.create_dataset(name, data=_string_array(s.metadata.get(col, "") for s in samples))

            hist_grp = h5.create_group("coverage_histogram")
            hist_grp.attrs.update({
                "orientation": "samples x coverage bins",
                "bin_definition": "counts[i, v-1] = number of target CpGs in sample i with coverage exactly v",
                "excludes_missing": True, "excludes_zero_coverage": True,
                "lo_count_applied": False, "hi_count_applied": False,
            })
            hist_grp.create_dataset("coverage_values", data=np.arange(1, max_cov + 1, dtype=np.uint32),
                                    compression="gzip")
            hist_kwargs = {"shape": (n_sample, max_cov), "dtype": "uint64", "fillvalue": 0}
            if max_cov:
                hist_kwargs["chunks"] = (1, min(max_cov, 4096))
                if compression != "none":
                    hist_kwargs["compression"] = compression
                    if compression == "gzip":
                        hist_kwargs["compression_opts"] = compression_level
            hist_ds = hist_grp.create_dataset("counts", **hist_kwargs)

            # Write whole chunks of samples at a time.
            for start in range(0, n_sample, chunk_samples):
                stop = min(start + chunk_samples, n_sample)
                meth_block = np.full((n_cpg, stop - start), MISSING_INT, dtype=np.int32)
                cov_block = meth_block.copy()
                for j, col in enumerate(range(start, stop)):
                    sample = samples[col]
                    with np.load(npz_paths[col], allow_pickle=False) as data:
                        idx = data["idx"].astype(np.int64)
                        meth, cov = data["meth"], data["coverage"]
                        hist = data["coverage_hist"].astype(np.uint64)
                    if len(idx) != len(np.unique(idx)) or (len(idx) and (idx.min() < 0 or idx.max() >= n_cpg)):
                        raise ValueError(f"{sample.sample_id}: invalid or duplicate CpG indices")
                    if np.any(meth > cov) or np.any(cov < 1):
                        raise ValueError(f"{sample.sample_id}: invalid counts in intermediate")
                    meth_block[idx, j], cov_block[idx, j] = meth, cov
                    if int(hist[1:].sum(dtype=np.uint64)) != len(cov):
                        raise ValueError(f"{sample.sample_id}: histogram total does not match observed CpGs")
                    if len(hist) > 1:
                        hist_ds[col, :len(hist) - 1] = hist[1:]
                    log(f"[{col + 1}/{n_sample}] assembled {sample.sample_id}")
                meth_ds[:, start:stop] = meth_block
                cov_ds[:, start:stop] = cov_block
    validate_h5(out_h5)

    summary = {
        "methyltarget_version": __version__,
        "h5_schema_version": H5_SCHEMA_VERSION,
        "n_samples": n_sample,
        "n_target_cpgs": n_cpg,
        "hdf5": str(out_h5.resolve()),
        "universe_sha256": universe.sha256,
        "provenance": provenance or {},
        "environment": environment_versions(),
        "finished_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    if samplesheet_path is not None:
        summary["samplesheet"] = str(Path(samplesheet_path).resolve())
        summary["samplesheet_sha256"] = hashlib.sha256(Path(samplesheet_path).read_bytes()).hexdigest()
    write_json(summary, outdir / "run_summary.json")
    log(f"Complete: {out_h5}")
    return out_h5


def validate_h5(path: Path) -> None:
    """Check shapes, and that each sample's histogram total equals its observed CpGs."""
    with h5py.File(path, "r") as h5:
        required = {"meth", "coverage", "sample_id", "chr", "pos", "cpg_index", "coverage_histogram"}
        missing = required - set(h5.keys())
        if missing:
            raise ValueError(f"HDF5 is missing: {', '.join(sorted(missing))}")
        if h5["meth"].shape != h5["coverage"].shape:
            raise ValueError("meth and coverage shapes differ")
        n_cpg, n_sample = h5["meth"].shape
        if len(h5["pos"]) != n_cpg or len(h5["chr"]) != n_cpg or len(h5["sample_id"]) != n_sample:
            raise ValueError("CpG/sample metadata lengths do not match the matrices")
        hist = h5["coverage_histogram/counts"]
        if hist.shape != (n_sample, len(h5["coverage_histogram/coverage_values"])):
            raise ValueError("Coverage histogram shape does not match samples/bins")
        for col in range(n_sample):
            cov = h5["coverage"][:, col]
            meth = h5["meth"][:, col]
            if np.any((cov < 0) != (meth < 0)) or np.any(meth > cov):
                raise ValueError(f"Inconsistent meth/coverage in sample column {col}")
            if int(np.count_nonzero(cov > 0)) != int(np.sum(hist[col, :], dtype=np.uint64)):
                raise ValueError(f"Histogram total does not match observed CpGs in sample column {col}")
