"""methyltarget command line tool."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .common import ChromSet, log, sha256_file
from .readers import CYTOSINE_FORMATS, detect_format
from .universe import OVERLAP_MODES, UNIVERSE_JSON, UNIVERSE_TSV, build_universe, load_universe


def _universe_path(args) -> Path:
    return Path(args.universe) if getattr(args, "universe", None) else Path(args.outdir) / UNIVERSE_TSV


def _samples(args, require_files: bool = True):
    from .samplesheet import read_samplesheet
    return read_samplesheet(args.samplesheet, args.sample_column, args.path_column, args.format_column,
                            require_files=require_files)


def _provenance(pairs) -> dict:
    out = {}
    for pair in pairs or []:
        if "=" not in pair:
            raise ValueError(f"--provenance expects KEY=VALUE, got {pair!r}")
        key, value = pair.split("=", 1)
        out[key.strip()] = value.strip()
    return out



def cmd_prepare(args) -> None:
    outdir = Path(args.outdir)
    universe = outdir / UNIVERSE_TSV
    info_path = outdir / UNIVERSE_JSON
    if universe.exists() and not args.force:
        if info_path.exists():
            info = json.loads(info_path.read_text())
            if info.get("targets_bed_sha256") != sha256_file(args.targets_bed):
                raise SystemExit(f"{universe} was built from a different BED file. Use --force to rebuild "
                                 "(existing sample intermediates will then be re-extracted).")
            if info.get("overlap") != args.overlap:
                raise SystemExit(f"{universe} was built with --overlap {info.get('overlap')}; use --force to rebuild.")
        log(f"Reusing target universe: {universe}")
        return
    log("Building target CpG universe")
    build_universe(args.reference_fasta, args.targets_bed, outdir, ChromSet.from_spec(args.chromosomes),
                   args.overlap)
    log(f"Wrote {universe}")


def cmd_check(args) -> None:
    from .common import open_text
    samples = _samples(args)
    counts: dict[str, int] = {}
    for sample in samples:
        fmt = sample.input_format
        if fmt == "auto" or args.verify_format:
            with open_text(sample.report_path) as handle:
                for line in handle:
                    if line.strip() and not line.startswith("#"):
                        detected = detect_format(line.rstrip("\r\n").split("\t"))
                        compatible = fmt == detected or {fmt, detected} <= CYTOSINE_FORMATS
                        if fmt != "auto" and not compatible:
                            raise SystemExit(f"{sample.sample_id}: samplesheet says {fmt}, file looks like {detected}")
                        fmt = detected if fmt == "auto" else fmt
                        break
        counts[fmt] = counts.get(fmt, 0) + 1
    print(json.dumps({"n_samples": len(samples), "formats": counts}, indent=2))
    if args.outdir or args.universe:
        universe = _universe_path(args)
        print(f"Target universe {'found' if universe.exists() else 'NOT FOUND'}: {universe}")


def cmd_extract(args) -> None:
    from .extract import extract_samples
    samples = _samples(args)
    if args.batch_index is not None:
        start = args.batch_index * args.batch_size
        samples = samples[start:start + args.batch_size]
        if not samples:
            raise SystemExit(f"Batch {args.batch_index} is empty")
    universe = load_universe(_universe_path(args))
    log(f"Extracting {len(samples):,} sample(s) against {universe.n:,} target CpGs with {args.workers} worker(s)")
    extract_samples(samples, universe, Path(args.outdir), args.workers, args.depth_thresholds,
                    args.overwrite_samples)


def cmd_assemble(args) -> None:
    from .assemble import assemble
    samples = _samples(args, require_files=True)
    universe = load_universe(_universe_path(args))
    assemble(universe, samples, Path(args.outdir), args.h5_name, args.chunk_cpgs, args.chunk_samples,
             args.compression, args.compression_level, _provenance(args.provenance), args.samplesheet)


def cmd_run(args) -> None:
    from .assemble import assemble
    from .extract import extract_samples
    outdir = Path(args.outdir)
    if not args.universe:
        if not (outdir / UNIVERSE_TSV).exists() or args.force:
            if not (args.reference_fasta and args.targets_bed):
                raise SystemExit("--reference-fasta and --targets-bed are needed to build the target universe")
            build_universe(args.reference_fasta, args.targets_bed, outdir,
                           ChromSet.from_spec(args.chromosomes), args.overlap)
        else:
            log(f"Reusing target universe: {outdir / UNIVERSE_TSV}")
    universe = load_universe(_universe_path(args))
    samples = _samples(args)
    extract_samples(samples, universe, outdir, args.workers, args.depth_thresholds, args.overwrite_samples)
    assemble(universe, samples, outdir, args.h5_name, args.chunk_cpgs, args.chunk_samples,
             args.compression, args.compression_level, _provenance(args.provenance), args.samplesheet)


def cmd_compare(args) -> None:
    from .compare import compare_h5
    report = compare_h5(args.old, args.new, args.qc_old, args.qc_new)
    text = json.dumps(report, indent=2)
    if args.json:
        Path(args.json).write_text(text + "\n")
    print(text)
    print("IDENTICAL" if report.get("identical") else "DIFFERENT: " + "; ".join(report["problems"]),
          file=sys.stderr)
    if not report.get("identical"):
        raise SystemExit(1)


def cmd_cutoffs(args) -> None:
    from .cutoffs import coverage_cutoffs_from_hdf5
    result = coverage_cutoffs_from_hdf5(args.h5, args.samples, args.lo_count, args.hi_count,
                                        args.lo_perc, args.hi_perc)
    cols = ["sample_lo_cut_raw", "sample_hi_cut_raw", "sample_lo_cut", "sample_hi_cut"]
    print("sample_id\t" + "\t".join(cols))
    for sample_id, row in result.items():
        print(sample_id + "\t" + "\t".join("NA" if row[c] is None else str(row[c]) for c in cols))


def cmd_info(args) -> None:
    import h5py
    with h5py.File(args.h5, "r") as h5:
        attrs = {k: (v.decode() if isinstance(v, bytes) else v) for k, v in h5.attrs.items()}
        for key in ("universe_json", "provenance_json", "environment_json"):
            if key in attrs:
                attrs[key] = json.loads(attrs[key])
        out = {"file": str(args.h5), "n_cpg": int(h5["meth"].shape[0]), "n_samples": int(h5["meth"].shape[1]),
               "sample_metadata_columns": list(h5["sample_metadata"].keys()) if "sample_metadata" in h5 else [],
               "attributes": {k: (v.item() if hasattr(v, "item") else v) for k, v in attrs.items()}}
    print(json.dumps(out, indent=2, default=str))



def build_parser() -> argparse.ArgumentParser:
    fmt = argparse.ArgumentDefaultsHelpFormatter
    parser = argparse.ArgumentParser(
        prog="methyltarget", formatter_class=fmt,
        description="On-target CpG methylation matrices (HDF5) from Bismark/DRAGEN reports. "
                    "Run `methyltarget <command> --help` for each command.")
    parser.add_argument("--version", action="version", version=f"methyltarget {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    def universe_opts(p, required=True):
        p.add_argument("--reference-fasta", required=required,
                       help="FASTA used for alignment (same assembly as the reports)")
        p.add_argument("--targets-bed", required=required, help="Target regions, BED (0-based, half-open)")
        p.add_argument("--chromosomes", default="human",
                       help="'human' (chr1-22,X,Y), 'mouse' (chr1-19,X,Y) or a comma-separated list")
        p.add_argument("--overlap", choices=OVERLAP_MODES, default="c",
                       help="CpG is on target if its C ('c') or either base ('any') is inside a BED interval")
        p.add_argument("--force", action="store_true", help="Rebuild the target universe even if it exists")

    def sheet_opts(p):
        p.add_argument("--samplesheet", required=True, help="TSV with sample_id and cx_path columns")
        p.add_argument("--sample-column", default="sample_id")
        p.add_argument("--path-column", default="cx_path")
        p.add_argument("--format-column", default="input_format")

    def out_opts(p, required=True):
        p.add_argument("--outdir", required=required)
        p.add_argument("--universe", help=f"Existing target universe (default: OUTDIR/{UNIVERSE_TSV})")

    def extract_opts(p):
        p.add_argument("--workers", type=int, default=4, help="Reports read in parallel")
        p.add_argument("--depth-thresholds", type=int, nargs="+", default=[1, 5, 10, 20, 50, 100, 200, 500])
        p.add_argument("--overwrite-samples", action="store_true", help="Re-extract even if a valid intermediate exists")

    def assemble_opts(p):
        p.add_argument("--h5-name", default="methylation.h5")
        p.add_argument("--chunk-cpgs", type=int, default=50_000)
        p.add_argument("--chunk-samples", type=int, default=1,
                       help="Samples per HDF5 chunk. 1 = fastest single-sample reads; larger values speed "
                            "region-across-cohort reads")
        p.add_argument("--compression", choices=("gzip", "lzf", "none"), default="gzip")
        p.add_argument("--compression-level", type=int, choices=range(0, 10), default=4)
        p.add_argument("--provenance", action="append", metavar="KEY=VALUE",
                       help="Run-level note stored in the HDF5, e.g. nfcore_methylseq=4.2.0 (repeatable)")

    p = sub.add_parser("prepare", help="Build the target CpG universe", formatter_class=fmt)
    universe_opts(p); p.add_argument("--outdir", required=True); p.set_defaults(func=cmd_prepare)

    p = sub.add_parser("check", help="Validate a samplesheet before submitting jobs", formatter_class=fmt)
    sheet_opts(p); out_opts(p, required=False)
    p.add_argument("--verify-format", action="store_true", help="Open every report and check its format")
    p.set_defaults(func=cmd_check)

    p = sub.add_parser("extract", help="Extract on-target counts for all samples or one batch", formatter_class=fmt)
    sheet_opts(p); out_opts(p); extract_opts(p)
    p.add_argument("--batch-index", type=int, help="0-based batch (e.g. $SLURM_ARRAY_TASK_ID)")
    p.add_argument("--batch-size", type=int, default=48)
    p.set_defaults(func=cmd_extract)

    p = sub.add_parser("assemble", help="Assemble extracted samples into one HDF5 file", formatter_class=fmt)
    sheet_opts(p); out_opts(p); assemble_opts(p); p.set_defaults(func=cmd_assemble)

    p = sub.add_parser("run", help="prepare + extract + assemble in one process", formatter_class=fmt)
    sheet_opts(p); out_opts(p); universe_opts(p, required=False); extract_opts(p); assemble_opts(p)
    p.set_defaults(func=cmd_run)

    p = sub.add_parser("compare", help="Check two HDF5 builds hold identical counts", formatter_class=fmt)
    p.add_argument("old"); p.add_argument("new")
    p.add_argument("--qc-old", help="QC table of OLD (default: OLD's folder/qc/all_samples.qc.tsv)")
    p.add_argument("--qc-new", help="QC table of NEW (default: NEW's folder/qc/all_samples.qc.tsv)")
    p.add_argument("--json", help="Also write the report here")
    p.set_defaults(func=cmd_compare)

    p = sub.add_parser("cutoffs", help="Per-sample coverage cutoffs from the histograms", formatter_class=fmt)
    p.add_argument("h5"); p.add_argument("--samples", nargs="+")
    p.add_argument("--lo-count", type=int); p.add_argument("--hi-count", type=int)
    p.add_argument("--lo-perc", type=float); p.add_argument("--hi-perc", type=float)
    p.set_defaults(func=cmd_cutoffs)

    p = sub.add_parser("info", help="Summarize an HDF5 file", formatter_class=fmt)
    p.add_argument("h5"); p.set_defaults(func=cmd_info)
    return parser


def main(argv=None) -> None:
    args = build_parser().parse_args(argv)
    for name in ("workers", "batch_size", "chunk_cpgs", "chunk_samples"):
        if getattr(args, name, 1) is not None and getattr(args, name, 1) < 1:
            raise SystemExit(f"--{name.replace('_', '-')} must be at least 1")
    if getattr(args, "batch_index", None) is not None and args.batch_index < 0:
        raise SystemExit("--batch-index must be 0 or more")
    try:
        args.func(args)
    except (ValueError, FileNotFoundError, RuntimeError, OverflowError) as exc:
        raise SystemExit(f"methyltarget {args.command}: {exc}")


if __name__ == "__main__":
    main()
