"""
biotrax/cli.py — BioTrax command-line interface.

Thin argparse wrapper over the same core adapters and exporters used by the
MCP server and library API.  All subcommands call the same underlying
functions; the CLI is strictly a UX layer.

Usage examples
--------------
# Search all peak sources for QKI eCLIP data (GRCh38, human)
python -m biotrax search-tracks --target QKI --assay eCLIP

# List files for a specific ENCODE experiment
python -m biotrax list-files --source ENCODE --id ENCSR366YOG --output-type peaks

# Get full metadata for one dataset
python -m biotrax get-dataset --source GEO --id GSE78509

# Download one ENCODE peak file
python -m biotrax download-tracks --items '[{"source":"ENCODE","dataset_id":"ENCSR366YOG","file_id":"ENCFF001ABC","url":"https://..."}]'

# List available sources and their filter capabilities
python -m biotrax list-sources

# Search SRA/ENA for RNA-seq runs
python -m biotrax search-runs --assay RNA-seq --organism "Homo sapiens"

# Download FASTQs from SRA/GEO accessions + write nf-core samplesheet
python -m biotrax download-fastq --accessions SRP123456 GSE78509 --strandedness reverse

# Write nf-core samplesheet from a list of SeqRun JSON
python -m biotrax make-samplesheet --runs runs.json --out samplesheet.csv

# Build RELI library index from downloaded BED files
python -m biotrax make-reli-index --index reli.index --files '{"paths":["a.bed"],"tracks":[...]}'
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Optional

from biotrax.core import get_default_download_root


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _print_json(obj: Any, *, indent: int = 2) -> None:
    print(json.dumps(obj, indent=indent, default=str))


def _load_json_arg(s: str) -> Any:
    """Parse a JSON string or a @filename reference."""
    if s.startswith("@"):
        return json.loads(Path(s[1:]).read_text(encoding="utf-8"))
    return json.loads(s)


def _exit_err(msg: str) -> None:
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(1)


# ---------------------------------------------------------------------------
# Subcommand handlers
# ---------------------------------------------------------------------------

def cmd_search_tracks(args: argparse.Namespace) -> None:
    from biotrax.sources.encode import ENCODEAdapter
    from biotrax.sources.chipatlas import ChipAtlasAdapter
    from biotrax.sources.remap import RemapAdapter
    from biotrax.sources.geo import GEOAdapter

    _ADAPTERS = {
        "ENCODE":     ENCODEAdapter,
        "ChIP-Atlas": ChipAtlasAdapter,
        "ReMap":      RemapAdapter,
        "GEO":        GEOAdapter,
    }

    sources = args.sources or list(_ADAPTERS.keys())
    filters = _load_json_arg(args.filters) if args.filters else {}
    all_results: list[dict] = []
    counts: dict[str, int] = {}
    errors: dict[str, str] = {}

    for src in sources:
        if src not in _ADAPTERS:
            errors[src] = f"Unknown source: {src!r}"
            continue
        try:
            adapter = _ADAPTERS[src]()
            results = adapter.search(
                target=args.target,
                assay=args.assay,
                biosample=args.biosample,
                genome=args.genome,
                organism=args.organism,
                filters=filters,
                raw_query=args.raw_query,
                limit=args.limit,
            )
            hits = [d.to_dict() for d in results]
            all_results.extend(hits)
            counts[src] = len(hits)
        except Exception as exc:
            errors[src] = str(exc)
            counts[src] = 0

    _print_json({
        "results": all_results,
        "counts": counts,
        "total": len(all_results),
        "errors": errors,
    })


def cmd_list_files(args: argparse.Namespace) -> None:
    from biotrax.sources.encode import ENCODEAdapter
    from biotrax.sources.chipatlas import ChipAtlasAdapter
    from biotrax.sources.remap import RemapAdapter
    from biotrax.sources.geo import GEOAdapter

    _ADAPTERS = {
        "ENCODE":     ENCODEAdapter,
        "ChIP-Atlas": ChipAtlasAdapter,
        "ReMap":      RemapAdapter,
        "GEO":        GEOAdapter,
    }

    src = args.source
    if src not in _ADAPTERS:
        _exit_err(f"Unknown source {src!r}. Valid: {sorted(_ADAPTERS.keys())}")

    try:
        adapter = _ADAPTERS[src]()
        files = adapter.list_files(
            args.id,
            output_type=args.output_type,
            file_format=args.file_format,
            genome=args.genome,
        )
        _print_json({
            "files": [f.to_dict() for f in files],
            "count": len(files),
            "source": src,
            "dataset_id": args.id,
        })
    except Exception as exc:
        _exit_err(str(exc))


def cmd_get_dataset(args: argparse.Namespace) -> None:
    from biotrax.sources.encode import ENCODEAdapter
    from biotrax.sources.chipatlas import ChipAtlasAdapter
    from biotrax.sources.remap import RemapAdapter
    from biotrax.sources.geo import GEOAdapter
    from biotrax.sources.sra_ena import SRAENAAdapter

    _ADAPTERS = {
        "ENCODE":     ENCODEAdapter,
        "ChIP-Atlas": ChipAtlasAdapter,
        "ReMap":      RemapAdapter,
        "GEO":        GEOAdapter,
        "SRA-ENA":    SRAENAAdapter,
    }

    src = args.source
    if src not in _ADAPTERS:
        _exit_err(f"Unknown source {src!r}. Valid: {sorted(_ADAPTERS.keys())}")

    try:
        adapter = _ADAPTERS[src]()
        if hasattr(adapter, "get_dataset"):
            ds = adapter.get_dataset(args.id)
        else:
            if src == "GEO":
                results = adapter.search(filters={"gse": args.id}, limit=1)
            else:
                results = adapter.search(target=args.id, limit=1)
            if not results:
                _exit_err(f"No dataset found for {args.id!r} in {src}")
            ds = results[0]
        _print_json({"dataset": ds.to_dict(), "source": src})
    except Exception as exc:
        _exit_err(str(exc))


def cmd_download_tracks(args: argparse.Namespace) -> None:
    from biotrax.core import TrackFile, Dataset, download_items, normalize_genome

    out_root = args.out_root if args.out_root is not None else str(get_default_download_root())
    items_raw: list[dict] = _load_json_arg(args.items)
    track_files: list[TrackFile] = []

    for item in items_raw:
        parent_dict = item.get("parent")
        if isinstance(parent_dict, dict):
            from biotrax.core import Dataset
            parent = Dataset(**{
                k: v for k, v in parent_dict.items()
                if k in Dataset.__dataclass_fields__
            })
        else:
            from biotrax.core import Dataset
            parent = Dataset(
                source=item.get("source", "unknown"),
                dataset_id=item.get("dataset_id", "unknown"),
                target=item.get("target"),
                assay=item.get("assay"),
                biosample=item.get("biosample"),
                genome=normalize_genome(item.get("genome")),
            )

        tf = TrackFile(
            source=item.get("source", "unknown"),
            dataset_id=item.get("dataset_id", ""),
            file_id=item.get("file_id", ""),
            target=item.get("target"),
            assay=item.get("assay"),
            biosample=item.get("biosample"),
            genome=normalize_genome(item.get("genome")),
            output_type=item.get("output_type"),
            file_format=item.get("file_format"),
            url=item.get("url", ""),
            size=item.get("size"),
            md5=item.get("md5"),
            parent=parent,
        )
        track_files.append(tf)

    try:
        results = download_items(
            track_files,
            out_root=out_root,
            gunzip=args.gunzip,
            progress=True,
        )
        downloaded = [
            {
                "file_id": r.file_id,
                "url": r.url,
                "local_path": str(r.local_path),
                "md5": r.md5,
                "size_bytes": r.size_bytes,
                "success": r.success,
                "error": r.error,
            }
            for r in results
        ]
        n_success = sum(1 for r in results if r.success)
        _print_json({
            "downloaded": downloaded,
            "n_success": n_success,
            "n_failed": len(results) - n_success,
            "out_root": out_root,
        })
    except Exception as exc:
        _exit_err(str(exc))


def cmd_list_sources(_args: argparse.Namespace) -> None:
    from biotrax.sources.encode import ENCODEAdapter
    from biotrax.sources.chipatlas import ChipAtlasAdapter
    from biotrax.sources.remap import RemapAdapter
    from biotrax.sources.geo import GEOAdapter
    from biotrax.sources.sra_ena import SRAENAAdapter

    adapters = [
        ENCODEAdapter(), ChipAtlasAdapter(), RemapAdapter(),
        GEOAdapter(), SRAENAAdapter(),
    ]
    _print_json({"sources": [a.capabilities_dict() for a in adapters]})


def cmd_search_runs(args: argparse.Namespace) -> None:
    from biotrax.sources.sra_ena import SRAENAAdapter

    filters = _load_json_arg(args.filters) if args.filters else {}
    try:
        adapter = SRAENAAdapter()
        datasets = adapter.search(
            target=args.target,
            assay=args.assay,
            biosample=args.biosample,
            organism=args.organism,
            filters=filters,
            raw_query=args.raw_query,
            limit=args.limit,
        )
        _print_json({
            "results": [d.to_dict() for d in datasets],
            "total": len(datasets),
        })
    except Exception as exc:
        _exit_err(str(exc))


def cmd_download_fastq(args: argparse.Namespace) -> None:
    from biotrax.sources.sra_ena import SRAENAAdapter
    from biotrax.core import download_items
    from biotrax.exporters.nfcore_rnaseq import write_nfcore_samplesheet

    out_root = args.out_root if args.out_root is not None else str(get_default_download_root())
    adapter = SRAENAAdapter()
    all_runs = []
    errors = []

    for acc in args.accessions:
        try:
            runs = adapter.list_runs(acc)
            all_runs.extend(runs)
            print(f"  Resolved {acc}: {len(runs)} run(s)", file=sys.stderr)
        except Exception as exc:
            errors.append(f"{acc}: {exc}")
            print(f"  ERROR {acc}: {exc}", file=sys.stderr)

    if not all_runs:
        _exit_err("No runs resolved from the provided accessions.")

    results = download_items(all_runs, out_root=out_root, progress=True)

    # Build local_paths for samplesheet
    local_paths: dict[str, list[str]] = {}
    for r, res in zip(all_runs, results):
        if res.success:
            local_paths.setdefault(r.run_accession, []).append(str(res.local_path))

    ss_path = None
    if args.write_samplesheet and local_paths:
        ss_out = Path(args.samplesheet_path) if args.samplesheet_path else (
            Path(out_root) / "SRA-ENA" / "samplesheet.csv"
        )
        write_nfcore_samplesheet(
            all_runs, ss_out,
            strandedness=args.strandedness,
            local_paths=local_paths,
        )
        ss_path = str(ss_out)
        print(f"\nSamplesheet written: {ss_path}", file=sys.stderr)

    n_success = sum(1 for r in results if r.success)
    _print_json({
        "runs": len(all_runs),
        "n_success": n_success,
        "n_failed": len(results) - n_success,
        "samplesheet_path": ss_path,
        "errors": errors,
    })


def cmd_make_samplesheet(args: argparse.Namespace) -> None:
    from biotrax.core import SeqRun
    from biotrax.exporters.nfcore_rnaseq import write_nfcore_samplesheet

    runs_raw: list[dict] = _load_json_arg(args.runs)
    run_objs = [
        SeqRun(
            run_accession=r.get("run_accession", ""),
            library_layout=r.get("library_layout"),
            fastq_urls=r.get("fastq_urls", []),
            fastq_md5=r.get("fastq_md5", []),
            organism=r.get("organism", "Homo sapiens"),
        )
        for r in runs_raw
    ]

    local_paths = _load_json_arg(args.local_paths) if args.local_paths else None
    name_map = _load_json_arg(args.name_map) if args.name_map else None

    try:
        result = write_nfcore_samplesheet(
            run_objs, args.out,
            strandedness=args.strandedness,
            local_paths=local_paths,
            name_map=name_map,
        )
        with open(result, encoding="utf-8") as fh:
            n_rows = sum(1 for line in fh if line.strip()) - 1
        _print_json({"samplesheet_path": str(result), "n_rows": max(n_rows, 0)})
    except Exception as exc:
        _exit_err(str(exc))


def cmd_make_reli_index(args: argparse.Namespace) -> None:
    from biotrax.core import TrackFile
    from biotrax.exporters.reli_index import write_reli_index, write_reli_index_annotated

    data = _load_json_arg(args.files)
    tracks_raw: list[dict] = data.get("tracks", [])
    paths_raw: list[str] = data.get("paths", [])

    if len(tracks_raw) != len(paths_raw):
        _exit_err(
            f"tracks ({len(tracks_raw)}) and paths ({len(paths_raw)}) "
            "lists must have the same length."
        )

    tf_objs = [
        TrackFile(
            source=t.get("source", "unknown"),
            dataset_id=t.get("dataset_id", ""),
            file_id=t.get("file_id", ""),
            target=t.get("target"),
            assay=t.get("assay"),
            biosample=t.get("biosample"),
            genome=t.get("genome"),
            output_type=t.get("output_type"),
            file_format=t.get("file_format"),
            url=t.get("url", ""),
        )
        for t in tracks_raw
    ]
    lp_objs = [Path(p) if p else None for p in paths_raw]

    try:
        index_path = write_reli_index(tf_objs, lp_objs, args.index)
        ann_path = None
        if not args.no_annotated:
            ann_out = args.index + ".annotated.tsv"
            ann_path = write_reli_index_annotated(tf_objs, lp_objs, ann_out)
        n_tracks = sum(1 for p in lp_objs if p)
        _print_json({
            "index_path": str(index_path),
            "annotated_path": str(ann_path) if ann_path else None,
            "n_tracks": n_tracks,
        })
    except Exception as exc:
        _exit_err(str(exc))


# ---------------------------------------------------------------------------
# Argument parser
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="biotrax",
        description=(
            "BioTrax — unified genomic track/peak/sequence discovery and download.\n"
            "Sources: ENCODE, ChIP-Atlas, ReMap, GEO, SRA/ENA.\n"
            "Human (Homo sapiens) / GRCh38 defaults."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--version", action="version", version="BioTrax 0.1.0"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    # ------------------------------------------------------------------
    # search-tracks
    # ------------------------------------------------------------------
    p_search = sub.add_parser(
        "search-tracks",
        help="Search peak/track sources (ENCODE, ChIP-Atlas, ReMap, GEO).",
    )
    p_search.add_argument("--target",    help="Protein / antigen target (e.g. QKI, CTCF)")
    p_search.add_argument("--assay",     help="Assay type (e.g. eCLIP, ChIP-seq, ATAC-seq)")
    p_search.add_argument("--biosample", help="Cell line or tissue (e.g. K562, HepG2)")
    p_search.add_argument("--genome",    default="GRCh38", help="Genome (default GRCh38)")
    p_search.add_argument("--organism",  default="Homo sapiens", help="Species")
    p_search.add_argument("--sources",   nargs="+",
                          help="Source(s) to query (ENCODE ChIP-Atlas ReMap GEO)")
    p_search.add_argument("--filters",   help='JSON string of source-specific filters')
    p_search.add_argument("--raw-query", help="Raw query passthrough to source API")
    p_search.add_argument("--limit",     type=int, default=50,
                          help="Max results per source (default 50)")
    p_search.set_defaults(func=cmd_search_tracks)

    # ------------------------------------------------------------------
    # list-files
    # ------------------------------------------------------------------
    p_files = sub.add_parser(
        "list-files",
        help="List downloadable files for one dataset.",
    )
    p_files.add_argument("--source",      required=True,
                         help="Source name (ENCODE|ChIP-Atlas|ReMap|GEO)")
    p_files.add_argument("--id",          required=True, dest="id",
                         help="Dataset accession or target (e.g. ENCSR366YOG, CTCF)")
    p_files.add_argument("--output-type", default="peaks",
                         help="Output type filter (default peaks)")
    p_files.add_argument("--file-format", default=None,
                         help="File format filter (e.g. narrowPeak, bigWig)")
    p_files.add_argument("--genome",      default="GRCh38")
    p_files.set_defaults(func=cmd_list_files)

    # ------------------------------------------------------------------
    # get-dataset
    # ------------------------------------------------------------------
    p_get = sub.add_parser(
        "get-dataset",
        help="Fetch full metadata for one dataset.",
    )
    p_get.add_argument("--source", required=True,
                       help="Source name (ENCODE|ChIP-Atlas|ReMap|GEO|SRA-ENA)")
    p_get.add_argument("--id",     required=True, dest="id",
                       help="Dataset accession (e.g. ENCSR366YOG, GSE78509)")
    p_get.set_defaults(func=cmd_get_dataset)

    # ------------------------------------------------------------------
    # download-tracks
    # ------------------------------------------------------------------
    p_dl = sub.add_parser(
        "download-tracks",
        help="Download peak/track files and write provenance manifests.",
    )
    p_dl.add_argument("--items",    required=True,
                      help='JSON array of TrackFile dicts (or @filename.json)')
    p_dl.add_argument("--out-root", default=None,
                      help=(
                          "Root download directory. "
                          "Defaults to $BIOTRAX_DOWNLOAD_ROOT if set, "
                          "otherwise ~/BioTrax."
                      ))
    p_dl.add_argument("--gunzip",   action="store_true",
                      help="Decompress .gz files after download")
    p_dl.set_defaults(func=cmd_download_tracks)

    # ------------------------------------------------------------------
    # list-sources
    # ------------------------------------------------------------------
    p_ls = sub.add_parser(
        "list-sources",
        help="Show all sources, capabilities, and supported filter keys.",
    )
    p_ls.set_defaults(func=cmd_list_sources)

    # ------------------------------------------------------------------
    # search-runs
    # ------------------------------------------------------------------
    p_sruns = sub.add_parser(
        "search-runs",
        help="Search SRA/ENA for sequencing experiments.",
    )
    p_sruns.add_argument("--target",    help="Gene / protein target (free-text)")
    p_sruns.add_argument("--assay",     help="Library strategy (e.g. RNA-seq, ChIP-seq)")
    p_sruns.add_argument("--biosample", help="Cell line or tissue (free-text)")
    p_sruns.add_argument("--organism",  default="Homo sapiens")
    p_sruns.add_argument("--filters",   help='JSON string of SRA-ENA-specific filters')
    p_sruns.add_argument("--raw-query", help="Raw ENA portal query passthrough")
    p_sruns.add_argument("--limit",     type=int, default=50)
    p_sruns.set_defaults(func=cmd_search_runs)

    # ------------------------------------------------------------------
    # download-fastq
    # ------------------------------------------------------------------
    p_fq = sub.add_parser(
        "download-fastq",
        help="Resolve accessions, download FASTQs from ENA, write samplesheet.",
    )
    p_fq.add_argument("--accessions",   nargs="+", required=True,
                      help="SRR/SRX/SRP/PRJNA/GSE/GSM accessions")
    p_fq.add_argument("--out-root",     default=None,
                      help=(
                          "Root download directory. "
                          "Defaults to $BIOTRAX_DOWNLOAD_ROOT if set, "
                          "otherwise ~/BioTrax."
                      ))
    p_fq.add_argument("--strandedness", default="auto",
                      choices=["auto", "forward", "reverse", "unstranded"])
    p_fq.add_argument("--write-samplesheet", dest="write_samplesheet",
                      action="store_true", default=True,
                      help="Write nf-core samplesheet after download (default: on)")
    p_fq.add_argument("--no-samplesheet", dest="write_samplesheet",
                      action="store_false",
                      help="Skip writing the samplesheet")
    p_fq.add_argument("--samplesheet-path", default=None,
                      help="Custom samplesheet output path")
    p_fq.set_defaults(func=cmd_download_fastq)

    # ------------------------------------------------------------------
    # make-samplesheet
    # ------------------------------------------------------------------
    p_ss = sub.add_parser(
        "make-samplesheet",
        help="Write nf-core/rnaseq samplesheet from SeqRun JSON.",
    )
    p_ss.add_argument("--runs",         required=True,
                      help="JSON array of SeqRun dicts (or @filename.json)")
    p_ss.add_argument("--out",          required=True,
                      help="Output CSV path")
    p_ss.add_argument("--strandedness", default="auto",
                      choices=["auto", "forward", "reverse", "unstranded"])
    p_ss.add_argument("--local-paths",  default=None,
                      help='JSON dict mapping run_accession -> [r1,r2] paths')
    p_ss.add_argument("--name-map",     default=None,
                      help='JSON dict mapping run_accession -> sample label')
    p_ss.set_defaults(func=cmd_make_samplesheet)

    # ------------------------------------------------------------------
    # make-reli-index
    # ------------------------------------------------------------------
    p_ri = sub.add_parser(
        "make-reli-index",
        help="Build RBP-RELI / TF-RELI library index from downloaded BED files.",
    )
    p_ri.add_argument("--files",        required=True,
                      help=(
                          'JSON dict with "tracks" (list of TrackFile dicts) '
                          'and "paths" (parallel list of local file paths). '
                          'Or @filename.json.'
                      ))
    p_ri.add_argument("--index",        required=True,
                      help="Output .index file path (minimal 2-column RELI format)")
    p_ri.add_argument("--no-annotated", action="store_true",
                      help="Skip writing the annotated TSV companion file")
    p_ri.set_defaults(func=cmd_make_reli_index)

    return parser


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main(argv: Optional[list[str]] = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)
    # Normalize dashed attr names to underscored (argparse default)
    args.func(args)


if __name__ == "__main__":
    main()
