"""Compare two HDF5 builds: coordinates, counts and histograms of shared
samples, and shared QC columns when both QC tables are found.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import h5py
import numpy as np

# QC columns expected to differ between tool versions.
VOLATILE_QC = {"status", "npz_path", "qc_schema_version", "qc_version", "universe_sha256",
               "intermediate_version", "methyltarget_version"}


def _decode(values) -> list[str]:
    return [v.decode() if isinstance(v, bytes) else str(v) for v in values]


def _trim(hist: np.ndarray) -> np.ndarray:
    nz = np.flatnonzero(hist)
    return hist[: nz[-1] + 1] if len(nz) else hist[:0]


def _read_qc(path: Path) -> dict[str, dict]:
    with open(path, newline="") as handle:
        return {row["sample_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def _same_value(a: str, b: str) -> bool:
    if a == b:
        return True
    if a in {"", "None"} and b in {"", "None"}:
        return True
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False
    return math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-9)


def compare_h5(old: str | Path, new: str | Path, qc_old: str | Path | None = None,
               qc_new: str | Path | None = None, max_examples: int = 5) -> dict:
    old, new = Path(old), Path(new)
    report: dict = {"old": str(old), "new": str(new), "problems": []}
    problems = report["problems"]
    with h5py.File(old, "r") as a, h5py.File(new, "r") as b:
        ids_a, ids_b = _decode(a["sample_id"][:]), _decode(b["sample_id"][:])
        only_a, only_b = sorted(set(ids_a) - set(ids_b)), sorted(set(ids_b) - set(ids_a))
        shared = [s for s in ids_a if s in set(ids_b)]
        report.update({"n_samples_old": len(ids_a), "n_samples_new": len(ids_b),
                       "n_samples_shared": len(shared), "only_in_old": only_a[:50], "only_in_new": only_b[:50]})
        if only_a or only_b:
            problems.append(f"sample sets differ ({len(only_a)} only in old, {len(only_b)} only in new)")

        chr_a, chr_b = _decode(a["chr"][:]), _decode(b["chr"][:])
        pos_a, pos_b = a["pos"][:], b["pos"][:]
        report.update({"n_cpg_old": len(pos_a), "n_cpg_new": len(pos_b)})
        coords_equal = chr_a == chr_b and np.array_equal(pos_a, pos_b)
        report["coordinates_identical"] = bool(coords_equal)
        if not coords_equal:
            problems.append("CpG coordinates differ; matrices not compared")
            return report

        col_a = {s: i for i, s in enumerate(ids_a)}
        col_b = {s: i for i, s in enumerate(ids_b)}
        hist_a, hist_b = a["coverage_histogram/counts"], b["coverage_histogram/counts"]
        mismatched = []
        for sample in shared:
            i, j = col_a[sample], col_b[sample]
            n_meth = int(np.count_nonzero(a["meth"][:, i] != b["meth"][:, j]))
            n_cov = int(np.count_nonzero(a["coverage"][:, i] != b["coverage"][:, j]))
            same_hist = np.array_equal(_trim(hist_a[i, :]), _trim(hist_b[j, :]))
            if n_meth or n_cov or not same_hist:
                mismatched.append({"sample_id": sample, "cpgs_meth_differ": n_meth,
                                   "cpgs_coverage_differ": n_cov, "histogram_identical": bool(same_hist)})
        report["n_samples_matrix_mismatch"] = len(mismatched)
        report["matrix_mismatch_examples"] = mismatched[:max_examples]
        if mismatched:
            problems.append(f"{len(mismatched)} sample(s) have different counts")

    qc_old = Path(qc_old) if qc_old else old.parent / "qc" / "all_samples.qc.tsv"
    qc_new = Path(qc_new) if qc_new else new.parent / "qc" / "all_samples.qc.tsv"
    if qc_old.exists() and qc_new.exists():
        qa, qb = _read_qc(qc_old), _read_qc(qc_new)
        cols = sorted((set(next(iter(qa.values()), {})) & set(next(iter(qb.values()), {}))) - VOLATILE_QC)
        diffs = []
        for sample in shared:
            if sample in qa and sample in qb:
                for col in cols:
                    if not _same_value(qa[sample][col], qb[sample][col]):
                        diffs.append({"sample_id": sample, "column": col,
                                      "old": qa[sample][col], "new": qb[sample][col]})
        report.update({"qc_compared": True, "qc_columns_compared": len(cols),
                       "n_qc_differences": len(diffs), "qc_difference_examples": diffs[:max_examples]})
        if diffs:
            problems.append(f"{len(diffs)} QC value(s) differ")
    else:
        report["qc_compared"] = False
    report["identical"] = not problems
    return report
