"""Per-sample coverage cutoffs from the stored histograms, equal to R's
quantile(type = 7) after dropping coverage below lo_count and above hi_count.
"""

from __future__ import annotations

import h5py
import numpy as np


def type7_from_hist(counts: np.ndarray, probability: float) -> float:
    """R quantile(x, p, type = 7) where counts[v-1] is the number of x equal to v."""
    if not 0 <= probability <= 1:
        raise ValueError("probability must be between 0 and 1")
    counts = np.asarray(counts, dtype=np.uint64)
    n = int(counts.sum(dtype=np.uint64))
    if n == 0:
        return float("nan")
    h = (n - 1) * probability + 1
    j = int(np.floor(h))
    gamma = h - j
    cumulative = np.cumsum(counts, dtype=np.uint64)

    def order_statistic(k: int) -> float:
        return float(np.searchsorted(cumulative, k, side="left") + 1)

    return (1.0 - gamma) * order_statistic(j) + gamma * order_statistic(min(j + 1, n))


def coverage_cutoffs_from_hdf5(h5_file: str, sample_ids: list[str] | None = None,
                               lo_count: int | None = None, hi_count: int | None = None,
                               lo_perc: float | None = None, hi_perc: float | None = None) -> dict:
    """{sample_id: {sample_lo_cut_raw, sample_hi_cut_raw, sample_lo_cut, sample_hi_cut}}."""
    with h5py.File(h5_file, "r") as h5:
        all_ids = [x.decode() if isinstance(x, bytes) else str(x) for x in h5["sample_id"][:]]
        wanted = all_ids if sample_ids is None else list(sample_ids)
        index = {s: i for i, s in enumerate(all_ids)}
        missing = [s for s in wanted if s not in index]
        if missing:
            raise KeyError(f"Sample IDs absent from HDF5: {missing[:10]}")
        hist = h5["coverage_histogram/counts"]
        out = {}
        for sample_id in wanted:
            counts = np.asarray(hist[index[sample_id], :], dtype=np.uint64)
            if lo_count is not None and lo_count > 1:
                counts[: min(len(counts), lo_count - 1)] = 0
            if hi_count is not None and hi_count < len(counts):
                counts[hi_count:] = 0
            lo_raw = type7_from_hist(counts, lo_perc / 100) if lo_perc is not None else None
            hi_raw = type7_from_hist(counts, hi_perc / 100) if hi_perc is not None else None
            out[sample_id] = {
                "sample_lo_cut_raw": lo_raw,
                "sample_hi_cut_raw": hi_raw,
                "sample_lo_cut": None if lo_raw is None or np.isnan(lo_raw) else int(np.ceil(lo_raw)),
                "sample_hi_cut": None if hi_raw is None or np.isnan(hi_raw) else int(np.floor(hi_raw)),
            }
        return out
