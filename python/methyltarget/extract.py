"""Per-sample extraction: on-target counts (NPZ) and QC (JSON) from one report."""

from __future__ import annotations

import json
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Sequence

import numpy as np

from . import INTERMEDIATE_VERSION, QC_VERSION, __version__
from .common import atomic_write, coordinate_keys, log, write_json
from .readers import ReadStats, iter_report_chunks
from .samplesheet import Sample, safe_sample_name
from .universe import Universe, load_universe

DEFAULT_THRESHOLDS = (1, 5, 10, 20, 50, 100, 200, 500)

_UNIVERSE: Universe | None = None  # inherited by forked workers, else loaded per worker


def npz_path_for(outdir: Path, sample: Sample) -> Path:
    return outdir / "intermediate" / "sample_npz" / f"{safe_sample_name(sample.sample_id)}.npz"


def qc_path_for(outdir: Path, sample: Sample) -> Path:
    return outdir / "qc" / "samples" / f"{safe_sample_name(sample.sample_id)}.qc.json"


def summarize_depth(depths: np.ndarray, thresholds: Sequence[int], n_total: int) -> dict:
    """Depth summary of observed target CpGs; pct_cov_ge_X uses all target CpGs."""
    out: dict = {"n_cpg": int(len(depths))}
    for label in ("mean_cov", "sd_cov", "median_cov", "p90_cov", "p95_cov", "p99_cov"):
        out[label] = None
    for t in thresholds:
        out[f"n_cov_ge_{t}"] = 0
        out[f"pct_cov_ge_{t}"] = 0.0
    if len(depths):
        out.update({
            "mean_cov": float(np.mean(depths)), "sd_cov": float(np.std(depths)),
            "median_cov": float(np.quantile(depths, 0.50)), "p90_cov": float(np.quantile(depths, 0.90)),
            "p95_cov": float(np.quantile(depths, 0.95)), "p99_cov": float(np.quantile(depths, 0.99)),
        })
        for t in thresholds:
            count = int(np.count_nonzero(depths >= t))
            out[f"n_cov_ge_{t}"] = count
            out[f"pct_cov_ge_{t}"] = 100.0 * count / n_total
    return out


def _pct(part: int, total: int):
    return 100.0 * part / total if total else None


def cached_qc(sample: Sample, outdir: Path, universe: Universe) -> tuple[dict | None, str]:
    """(qc, "") if the saved intermediate can be reused, else (None, reason)."""
    npz, qc_file = npz_path_for(outdir, sample), qc_path_for(outdir, sample)
    if not (npz.exists() and qc_file.exists()):
        return None, "not extracted yet"
    try:
        with open(qc_file) as handle:
            qc = json.load(handle)
    except (OSError, json.JSONDecodeError):
        return None, "QC file unreadable"
    checks = {
        "report path changed": qc.get("report_path") == sample.report_path,
        "report size changed": qc.get("report_size") == os.path.getsize(sample.report_path),
        "target universe changed": qc.get("universe_sha256") == universe.sha256,
        "intermediate format changed": qc.get("intermediate_version") == INTERMEDIATE_VERSION,
    }
    failed = [reason for reason, ok in checks.items() if not ok]
    return (None, "; ".join(failed)) if failed else (qc, "")


def extract_sample(sample: Sample, outdir: Path, thresholds: Sequence[int], overwrite: bool,
                   universe: Universe | None = None) -> dict:
    universe = universe or _UNIVERSE
    assert universe is not None, "universe not initialised"
    if not overwrite:
        qc, reason = cached_qc(sample, outdir, universe)
        if qc is not None:
            qc["status"] = "reused"
            return qc
        if reason != "not extracted yet":
            log(f"{sample.sample_id}: re-extracting ({reason})")

    n = universe.n
    meth_acc = np.zeros(n, dtype=np.int64)
    cov_acc = np.zeros(n, dtype=np.int64)
    stats = ReadStats()
    n_on = n_off = obs_on = obs_off = 0
    for chunk in iter_report_chunks(sample.report_path, sample.input_format, universe.chroms, stats):
        kept = chunk.rank >= 0
        idx = np.full(len(chunk.pos), -1, dtype=np.int64)
        if kept.any():
            keys = coordinate_keys(chunk.rank[kept], chunk.pos[kept])
            hit = universe.lookup(keys)
            if chunk.alt_pos is not None:  # bismark-coverage: minus-strand call on the G
                miss = hit < 0
                if miss.any():
                    alt_keys = coordinate_keys(chunk.rank[kept][miss], chunk.alt_pos[kept][miss])
                    hit[miss] = universe.lookup(alt_keys)
            idx[kept] = hit
        depth = chunk.meth + chunk.unmeth
        on = idx >= 0
        n_on += int(on.sum()); n_off += int((~on).sum())
        obs_on += int(depth[on].sum()); obs_off += int(depth[~on].sum())
        if on.any():
            meth_acc += np.bincount(idx[on], weights=chunk.meth[on], minlength=n).astype(np.int64)
            cov_acc += np.bincount(idx[on], weights=depth[on], minlength=n).astype(np.int64)

    observed = np.flatnonzero(cov_acc > 0)
    if cov_acc.max(initial=0) > np.iinfo(np.int32).max:
        raise OverflowError(f"{sample.sample_id}: coverage exceeds int32")
    meth = meth_acc[observed].astype(np.int32)
    coverage = cov_acc[observed].astype(np.int32)
    coverage_hist = np.bincount(coverage.astype(np.int64)).astype(np.uint64)  # bin v = coverage v

    n_records = n_on + n_off
    n_obs = obs_on + obs_off
    qc = {
        "qc_version": QC_VERSION,
        "sample_id": sample.sample_id,
        "report_path": sample.report_path,
        "report_size": os.path.getsize(sample.report_path),
        "input_format": stats.format,
        "universe_sha256": universe.sha256,
        "intermediate_version": INTERMEDIATE_VERSION,
        "methyltarget_version": __version__,
        "n_lines": stats.n_lines,
        "n_parsed_cpg_records": stats.n_parsed_cpg_records,
        "n_zero_coverage_records": stats.n_zero_coverage_records,
        "n_on_target_records": n_on,
        "n_off_target_records": n_off,
        "pct_on_target_records": _pct(n_on, n_records),
        "pct_off_target_records": _pct(n_off, n_records),
        "n_on_target_read_observations": obs_on,
        "n_off_target_read_observations": obs_off,
        "pct_on_target_read_observations": _pct(obs_on, n_obs),
        "pct_off_target_read_observations": _pct(obs_off, n_obs),
        "n_target_cpg_total": n,
        "n_target_cpg_observed": int(len(observed)),
        "pct_target_cpg_observed": 100.0 * len(observed) / n,
    }
    for key, value in summarize_depth(coverage, thresholds, n).items():
        qc[f"target_{key}"] = value

    npz, qc_file = npz_path_for(outdir, sample), qc_path_for(outdir, sample)
    with atomic_write(npz) as tmp:
        with open(tmp, "wb") as handle:
            np.savez_compressed(
                handle, idx=observed.astype(np.int32), meth=meth, coverage=coverage,
                coverage_hist=coverage_hist,
                intermediate_version=np.asarray(INTERMEDIATE_VERSION),
                universe_sha256=np.asarray(universe.sha256),
                sample_id=np.asarray(sample.sample_id), input_format=np.asarray(stats.format))
    write_json(qc, qc_file)
    qc["status"] = "extracted"
    return qc


def _init_worker(universe_path: str, sha: str) -> None:
    global _UNIVERSE
    if _UNIVERSE is None or _UNIVERSE.sha256 != sha:
        _UNIVERSE = load_universe(universe_path)


def _extract_task(args) -> dict:
    sample, outdir, thresholds, overwrite = args
    return extract_sample(sample, outdir, thresholds, overwrite)


def extract_samples(samples: Sequence[Sample], universe: Universe, outdir: Path, workers: int,
                    thresholds: Sequence[int] = DEFAULT_THRESHOLDS, overwrite: bool = False) -> list[dict]:
    """Extract samples, in parallel if workers > 1. Returns QC rows in sample order."""
    global _UNIVERSE
    _UNIVERSE = universe
    for sub in ("intermediate/sample_npz", "qc/samples"):
        (outdir / sub).mkdir(parents=True, exist_ok=True)
    tasks = [(s, outdir, tuple(thresholds), overwrite) for s in samples]
    results: dict[str, dict] = {}
    if workers <= 1 or len(tasks) == 1:
        for task in tasks:
            row = _extract_task(task)
            results[row["sample_id"]] = row
            log(f"[{len(results)}/{len(tasks)}] {row['status']} {row['sample_id']}")
    else:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker,
                                 initargs=(str(universe.path), universe.sha256)) as pool:
            futures = [pool.submit(_extract_task, task) for task in tasks]
            for future in as_completed(futures):
                row = future.result()
                results[row["sample_id"]] = row
                log(f"[{len(results)}/{len(tasks)}] {row['status']} {row['sample_id']}")
    return [results[s.sample_id] for s in samples]
