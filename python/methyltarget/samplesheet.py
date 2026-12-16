"""Samplesheet reading. Required columns: sample_id and cx_path; optional
input_format. Other columns are kept as sample metadata. Relative paths are
resolved against the samplesheet's folder.
"""

from __future__ import annotations

import csv
import os
import re
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

from .common import open_text
from .readers import FORMATS


@dataclass(frozen=True)
class Sample:
    sample_id: str
    report_path: str
    input_format: str
    metadata: dict = field(default_factory=dict, compare=False, hash=False)


def safe_sample_name(sample_id: str) -> str:
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", sample_id).strip("._")
    if not name:
        raise ValueError(f"Sample ID cannot be turned into a file name: {sample_id!r}")
    return name


def read_samplesheet(path: str | Path, sample_col: str = "sample_id", path_col: str = "cx_path",
                     format_col: str = "input_format", require_files: bool = True) -> list[Sample]:
    samples: list[Sample] = []
    base_dir = os.path.dirname(os.path.abspath(path))
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"Samplesheet has no header: {path}")
        missing = {sample_col, path_col} - set(reader.fieldnames)
        if missing:
            raise ValueError(f"Samplesheet is missing column(s): {', '.join(sorted(missing))}")
        extra_cols = [c for c in reader.fieldnames if c not in {sample_col, path_col, format_col}]
        for line_number, row in enumerate(reader, 2):
            if not any((v or "").strip() for v in row.values()):
                continue
            sample_id = (row[sample_col] or "").strip()
            report = (row[path_col] or "").strip()
            if not sample_id or not report:
                raise ValueError(f"Samplesheet line {line_number}: blank sample ID or path")
            fmt = (row.get(format_col) or "auto").strip() or "auto"
            if fmt not in FORMATS:
                raise ValueError(f"Samplesheet line {line_number}: unknown input_format {fmt!r}")
            meta = {c: (row.get(c) or "").strip() for c in extra_cols}
            report = os.path.expanduser(report)
            if not os.path.isabs(report):  # relative paths are relative to the samplesheet
                report = os.path.join(base_dir, report)
            samples.append(Sample(sample_id, os.path.abspath(report), fmt, meta))
    if not samples:
        raise ValueError(f"Samplesheet has no samples: {path}")
    ids = [s.sample_id for s in samples]
    dupes = sorted(x for x, n in Counter(ids).items() if n > 1)
    if dupes:
        raise ValueError(f"Duplicated sample IDs: {', '.join(dupes[:10])}")
    safe = [safe_sample_name(x) for x in ids]
    if len(set(safe)) != len(safe):
        raise ValueError("Two sample IDs become the same file name after removing special characters")
    if require_files:
        absent = [s.report_path for s in samples if not os.path.isfile(s.report_path)]
        if absent:
            raise FileNotFoundError(f"{len(absent)} report(s) not found, e.g.:\n  " + "\n  ".join(absent[:20]))
    return samples
