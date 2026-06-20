"""
biotrax/server.py — BioTrax MCP server (FastMCP, stdio transport).

Exposes 9 tools that wrap the same core adapters and exporters used by
the CLI and library API.  All tools are thin wrappers: they accept
JSON-serializable inputs, call the relevant adapter/exporter, and return
JSON-serializable outputs (dicts / lists of dicts).  No business logic lives
here — it all belongs in the adapters.

Tool registry
-------------
Peak / track side:
  search_tracks         Search all (or selected) sources for datasets
  list_track_files      List downloadable files for one dataset
  get_dataset           Fetch full metadata for one dataset by ID
  download_tracks       Download files to disk, emit manifests + indexes
  list_sources          Introspect which sources are available and what
                        filters each supports

Sequence / pipeline side:
  search_runs           Search SRA/ENA for sequencing runs
  download_fastq        Download FASTQ files from ENA; write samplesheet
  make_rnaseq_samplesheet  Build an nf-core/rnaseq samplesheet from runs

Peak-library export:
  make_reli_index       Build an RBP-RELI / TF-RELI library index from
                        already-downloaded BED/narrowPeak files

Usage
-----
Run as an MCP server in stdio mode:

    python -m biotrax.server
    # or:
    python E:/Claude/BioTrax/biotrax/server.py

Do NOT register this server in ~/.claude.json manually — the installer or
skill configuration handles that separately.

Design principles
-----------------
- Every tool docstring states exactly what it does, its args, and what it
  returns.  These are read by AI agents; precision is non-negotiable.
- Errors are surfaced as plain-English strings in the return dict (key
  "error") rather than exceptions, so agents can read the cause.
- Hallucination guard: no data is fabricated.  If an API call fails,
  the response is {"error": "<reason>", "results": []}.
- Human/GRCh38 defaults: genome="GRCh38", organism="Homo sapiens".
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Optional

import fastmcp

from biotrax.core import (
    BioTraxHTTPClient,
    Dataset,
    SeqRun,
    TrackFile,
    download_items,
    get_default_download_root,
    normalize_genome,
)
from biotrax.sources.chipatlas import ChipAtlasAdapter
from biotrax.sources.encode import ENCODEAdapter
from biotrax.sources.geo import GEOAdapter
from biotrax.sources.remap import RemapAdapter
from biotrax.sources.sra_ena import SRAENAAdapter

# ---------------------------------------------------------------------------
# Server instance
# ---------------------------------------------------------------------------

mcp = fastmcp.FastMCP(
    name="BioTrax",
    instructions=(
        "BioTrax: unified genomic track/peak/sequence discovery and download. "
        "Covers ENCODE (all assays), ChIP-Atlas, ReMap, GEO, and SRA/ENA. "
        "Human (Homo sapiens) / GRCh38 defaults; overrideable. "
        "Use search_tracks for peak/track sources, search_runs for sequencing reads. "
        "All returned objects are plain dicts; download functions write files to disk."
    ),
    version="0.1.0",
)

# ---------------------------------------------------------------------------
# Shared adapter registry
# ---------------------------------------------------------------------------

_PEAK_ADAPTERS: dict[str, Any] = {
    "ENCODE":      ENCODEAdapter,
    "ChIP-Atlas":  ChipAtlasAdapter,
    "ReMap":       RemapAdapter,
    "GEO":         GEOAdapter,
}

_ALL_ADAPTERS: dict[str, Any] = {
    **_PEAK_ADAPTERS,
    "SRA-ENA": SRAENAAdapter,
}


def _get_adapter(source: str) -> Any:
    """Instantiate an adapter by source name (case-insensitive match)."""
    # Case-insensitive lookup
    for k, cls in _ALL_ADAPTERS.items():
        if k.lower() == source.lower():
            return cls()
    raise ValueError(
        f"Unknown source: {source!r}. "
        f"Valid sources: {sorted(_ALL_ADAPTERS.keys())}"
    )


def _ds_to_dict(ds: Dataset) -> dict:
    return ds.to_dict()


def _tf_to_dict(tf: TrackFile) -> dict:
    return tf.to_dict()


def _run_to_dict(r: SeqRun) -> dict:
    return r.to_dict()


# ---------------------------------------------------------------------------
# Peak / track tools
# ---------------------------------------------------------------------------

@mcp.tool()
def search_tracks(
    target: Optional[str] = None,
    assay: Optional[str] = None,
    biosample: Optional[str] = None,
    genome: str = "GRCh38",
    organism: str = "Homo sapiens",
    sources: Optional[list[str]] = None,
    filters: Optional[dict[str, Any]] = None,
    raw_query: Optional[str] = None,
    limit: int = 50,
) -> dict:
    """
    Search for peak/track datasets across BioTrax sources (ENCODE, ChIP-Atlas,
    ReMap, GEO) and return a ranked list of matching Dataset records.

    Each Dataset describes one experiment or assembled peak set and includes:
    dataset_id, source, target, assay, biosample, organism, genome, n_files,
    publication_doi, pmid, design_note, source_url, and ignored_filters.

    Parameters
    ----------
    target   : Protein / antigen target to search for (e.g. "QKI", "CTCF").
               Used for ENCODE target.label, ChIP-Atlas antigen, ReMap TF name,
               and GEO free-text search.
    assay    : Assay type filter (e.g. "eCLIP", "ChIP-seq", "ATAC-seq").
               Mapped to source-specific vocabulary per adapter.
    biosample: Cell line or tissue (e.g. "K562", "HepG2", "Blood").
               Mapped to source-specific biosample fields.
    genome   : Genome assembly (default "GRCh38"; alias "hg38" accepted).
               Human-centric default; pass "GRCm38" for mouse, etc.
    organism : Species name (default "Homo sapiens").
    sources  : List of source names to query. Valid values: "ENCODE",
               "ChIP-Atlas", "ReMap", "GEO". Defaults to all four peak
               sources when omitted or None.
    filters  : Source-specific filter dict (see list_sources() for keys per
               source). Unrecognised keys are reported in ignored_filters on
               each returned Dataset — never silently dropped.
    raw_query: Power-user passthrough query string passed verbatim to each
               source's API (e.g. a raw ENCODE querystring or Entrez term).
    limit    : Maximum number of Datasets to return per source (default 50).

    Returns
    -------
    dict with keys:
      "results"    : list of Dataset dicts (one entry per matching dataset)
      "counts"     : dict mapping source name -> n_results for that source
      "total"      : total number of results across all sources
      "errors"     : dict mapping source name -> error message (if any source
                     failed; results from other sources are still returned)
    """
    active_sources = sources or list(_PEAK_ADAPTERS.keys())
    all_results: list[dict] = []
    counts: dict[str, int] = {}
    errors: dict[str, str] = {}

    for src_name in active_sources:
        if src_name not in _PEAK_ADAPTERS:
            errors[src_name] = f"Unknown peak source: {src_name!r}"
            continue
        try:
            adapter = _PEAK_ADAPTERS[src_name]()
            datasets = adapter.search(
                target=target,
                assay=assay,
                biosample=biosample,
                genome=genome,
                organism=organism,
                filters=filters or {},
                raw_query=raw_query,
                limit=limit,
            )
            hits = [_ds_to_dict(d) for d in datasets]
            all_results.extend(hits)
            counts[src_name] = len(hits)
        except Exception as exc:
            errors[src_name] = str(exc)
            counts[src_name] = 0

    return {
        "results": all_results,
        "counts": counts,
        "total": len(all_results),
        "errors": errors,
    }


@mcp.tool()
def list_track_files(
    source: str,
    id_or_target: str,
    output_type: Optional[str] = "peaks",
    file_format: Optional[str] = None,
    genome: str = "GRCh38",
) -> dict:
    """
    List downloadable peak/track files for a specific dataset or target.

    Each returned TrackFile includes: source, dataset_id, file_id, target,
    assay, biosample, genome, output_type, file_format, url (direct download),
    size (bytes, when available), and md5 (when available).

    Parameters
    ----------
    source       : Source name — one of "ENCODE", "ChIP-Atlas", "ReMap", "GEO".
    id_or_target : For ENCODE/GEO: experiment accession (e.g. "ENCSR366YOG",
                   "GSE78509"). For ChIP-Atlas: packed dataset_id returned by
                   search_tracks(). For ReMap: TF name (e.g. "CTCF") or
                   dataset_id (e.g. "remap2022_CTCF_hg38").
    output_type  : Filter by output_type. Common values: "peaks",
                   "IDR thresholded peaks", "signal". Default "peaks".
                   Pass None to return all output types.
    file_format  : Filter by file format (e.g. "narrowPeak", "bigWig", "bed").
                   Pass None to return all track-relevant formats.
    genome       : Genome assembly filter (default "GRCh38").

    Returns
    -------
    dict with keys:
      "files"      : list of TrackFile dicts with download-ready URLs
      "count"      : number of files returned
      "source"     : the source queried
      "dataset_id" : the id_or_target value used
      "error"      : error message string if the call failed (else absent)
    """
    try:
        adapter = _get_adapter(source)
        files = adapter.list_files(
            id_or_target,
            output_type=output_type,
            file_format=file_format,
            genome=genome,
        )
        return {
            "files": [_tf_to_dict(f) for f in files],
            "count": len(files),
            "source": source,
            "dataset_id": id_or_target,
        }
    except Exception as exc:
        return {
            "files": [],
            "count": 0,
            "source": source,
            "dataset_id": id_or_target,
            "error": str(exc),
        }


@mcp.tool()
def get_dataset(
    source: str,
    dataset_id: str,
) -> dict:
    """
    Fetch the full metadata record for one dataset by source and accession.

    Returns a single Dataset dict with all fields populated, including
    publication_doi, pmid, design_note, n_files, and source_url.
    For ENCODE this fetches the full experiment record (enriched with
    publications) rather than the lighter search stub.

    Parameters
    ----------
    source     : Source name — "ENCODE", "ChIP-Atlas", "ReMap", "GEO",
                 or "SRA-ENA".
    dataset_id : Accession / ID (e.g. "ENCSR366YOG", "GSE78509",
                 "remap2022_CTCF_hg38", "SRP123456").

    Returns
    -------
    dict with keys:
      "dataset"  : full Dataset dict (all fields)
      "source"   : source name
      "error"    : error message if the fetch failed (else absent)
    """
    try:
        adapter = _get_adapter(source)
        # ENCODE has a dedicated get_dataset() with full reference enrichment
        if hasattr(adapter, "get_dataset"):
            ds = adapter.get_dataset(dataset_id)
        else:
            # For other sources: use search with the id as a filter
            if source in ("GEO",):
                results = adapter.search(filters={"gse": dataset_id}, limit=1)
            else:
                results = adapter.search(target=dataset_id, limit=1)
            if not results:
                return {
                    "dataset": None,
                    "source": source,
                    "error": f"No dataset found for {dataset_id!r} in {source}",
                }
            ds = results[0]
        return {
            "dataset": _ds_to_dict(ds),
            "source": source,
        }
    except Exception as exc:
        return {
            "dataset": None,
            "source": source,
            "error": str(exc),
        }


@mcp.tool()
def download_tracks(
    items: list[dict],
    out_root: Optional[str] = None,
    gunzip: bool = False,
) -> dict:
    """
    Download peak/track files to disk and emit per-dataset provenance artifacts.

    For each downloaded file BioTrax:
      - Streams the file to the section-7 layout:
          <out_root>/<SOURCE>/<genome>/<TARGET>_<ASSAY>_<BIOSAMPLE>__<ID>/
      - Computes and records md5
      - Writes manifest.tsv (file-level: filename, url, md5, size, format)
      - Writes metadata.json (full Dataset fields incl. publication/design)
      - Writes README.md (human-readable per-dataset summary)
      - Appends one row to <out_root>/_index/biotrax_downloads_index.tsv

    Parameters
    ----------
    items    : List of TrackFile dicts as returned by list_track_files() or
               download_tracks(). Each dict must contain at minimum: "url",
               "source", "dataset_id", "file_id". Optional fields "parent"
               (Dataset dict) enrich provenance; if absent a minimal parent
               is constructed from the TrackFile fields.
    out_root : Root download directory.  Defaults to the value of the
               ``BIOTRAX_DOWNLOAD_ROOT`` environment variable if set, otherwise
               ``~/BioTrax``.  The section-7 folder hierarchy is created
               automatically.
    gunzip   : If True, decompress .gz files after download (default False).

    Returns
    -------
    dict with keys:
      "downloaded" : list of result dicts, one per URL attempted, each with:
                       file_id, url, local_path, md5, size_bytes, success, error
      "n_success"  : count of successful downloads
      "n_failed"   : count of failures
      "out_root"   : the root download directory used
    """
    from biotrax.core import TrackFile, Dataset, download_items

    resolved_root = str(out_root) if out_root is not None else str(get_default_download_root())
    track_files: list[TrackFile] = []
    for item in items:
        # Reconstruct parent Dataset if present
        parent_dict = item.get("parent")
        if isinstance(parent_dict, dict):
            parent = Dataset(**{
                k: v for k, v in parent_dict.items()
                if k in Dataset.__dataclass_fields__
            })
        elif parent_dict is None:
            # Build minimal parent from the TrackFile's own fields
            parent = Dataset(
                source=item.get("source", "unknown"),
                dataset_id=item.get("dataset_id", "unknown"),
                target=item.get("target"),
                assay=item.get("assay"),
                biosample=item.get("biosample"),
                genome=normalize_genome(item.get("genome")),
            )
        else:
            parent = None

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
            out_root=resolved_root,
            gunzip=gunzip,
            progress=False,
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
        return {
            "downloaded": downloaded,
            "n_success": n_success,
            "n_failed": len(results) - n_success,
            "out_root": resolved_root,
        }
    except Exception as exc:
        return {
            "downloaded": [],
            "n_success": 0,
            "n_failed": len(items),
            "out_root": resolved_root,
            "error": str(exc),
        }


@mcp.tool()
def list_sources() -> dict:
    """
    List all BioTrax sources, their capabilities, and the filter keys each
    supports.  Use this to understand what is queryable in each source before
    calling search_tracks(), list_track_files(), or search_runs().

    Returns
    -------
    dict with key:
      "sources" : list of source-info dicts, each with:
                    name              : str — source identifier
                    description       : str — one-line human summary
                    capabilities      : list[str] — what this adapter can do
                                        (e.g. ["search", "list_files", "download",
                                               "doi_resolve", "design_note"])
                    supported_filters : list[str] — filter keys accepted by this
                                        source in the `filters` dict
    """
    return {
        "sources": [cls().capabilities_dict() for cls in _ALL_ADAPTERS.values()]
    }


# ---------------------------------------------------------------------------
# Sequence / pipeline tools
# ---------------------------------------------------------------------------

@mcp.tool()
def search_runs(
    target: Optional[str] = None,
    assay: Optional[str] = None,
    biosample: Optional[str] = None,
    genome: Optional[str] = None,
    organism: str = "Homo sapiens",
    filters: Optional[dict[str, Any]] = None,
    raw_query: Optional[str] = None,
    limit: int = 50,
) -> dict:
    """
    Search SRA/ENA for sequencing experiments and return study-level Dataset
    records that can be expanded to individual runs via download_fastq().

    Resolves any accession type natively:
      SRR/ERR/DRR → single run
      SRX/ERX/DRX → experiment
      SRP/ERP/DRP/PRJNA/PRJEB → study
      GSE          → GEO series (via NCBI Entrez → ENA)
      GSM          → GEO sample

    No SRA-toolkit required — uses ENA FASTQ FTP URLs directly.

    Parameters
    ----------
    target   : Gene / protein of interest (free-text search in ENA study title).
               Note: ENA run-level search is limited; for high precision use
               raw_query with an Entrez GDS or ENA query.
    assay    : Library strategy (e.g. "RNA-seq", "ChIP-seq", "ATAC-seq").
               Mapped to ENA library_strategy enum automatically.
    biosample: Cell line or tissue name (free-text; ENA search).
    genome   : Genome assembly — stored in returned Datasets; not used for
               ENA search filtering (ENA indexes by organism, not assembly).
    organism : Species for ENA taxon filter (default "Homo sapiens" → tax_eq(9606)).
    filters  : SRA-ENA-specific filter dict. Recognized keys:
                 library_strategy  — ENA enum (e.g. "RNA-Seq", "ChIP-Seq")
                 library_layout    — "PAIRED" or "SINGLE"
                 instrument_model  — e.g. "Illumina NovaSeq 6000"
                 platform          — e.g. "ILLUMINA"
                 organism          — overrides `organism` param
                 taxon_id          — NCBI taxon ID string (overrides organism)
                 min_read_count    — int, client-side post-filter
    raw_query: ENA portal query syntax passthrough (overrides constructed query).
               Example: "tax_eq(9606) AND library_strategy=\"RNA-Seq\""
    limit    : Max number of study-level Datasets to return (default 50).

    Returns
    -------
    dict with keys:
      "results" : list of Dataset dicts (one per study / accession group)
      "total"   : total number of study-level results
      "error"   : error message if the search failed (else absent)
    """
    try:
        adapter = SRAENAAdapter()
        datasets = adapter.search(
            target=target,
            assay=assay,
            biosample=biosample,
            genome=genome,
            organism=organism,
            filters=filters or {},
            raw_query=raw_query,
            limit=limit,
        )
        return {
            "results": [_ds_to_dict(d) for d in datasets],
            "total": len(datasets),
        }
    except Exception as exc:
        return {"results": [], "total": 0, "error": str(exc)}


@mcp.tool()
def download_fastq(
    accessions: list[str],
    out_root: Optional[str] = None,
    strandedness: str = "auto",
    write_samplesheet: bool = True,
    samplesheet_path: Optional[str] = None,
) -> dict:
    """
    Resolve SRA/GEO accessions to ENA FASTQ URLs, download the FASTQ files,
    and emit an nf-core/rnaseq-compatible samplesheet.

    No SRA-toolkit required.  FASTQ files are streamed directly from ENA
    HTTPS mirrors with md5 verification.  Each run's FASTQs land in:
        <out_root>/SRA-ENA/<study>/<run_accession>/

    Parameters
    ----------
    accessions       : List of any SRA/GEO accession strings (mixed types
                       accepted in one call):
                         SRR123456, ERR234567, DRR345678 — single runs
                         SRX123456 — experiments
                         SRP123456, ERP, DRP, PRJNA, PRJEB — studies
                         GSE12345 — GEO series (resolved via NCBI → ENA)
                         GSM12345 — GEO samples
    out_root         : Root download directory.  Defaults to the value of the
                       ``BIOTRAX_DOWNLOAD_ROOT`` environment variable if set,
                       otherwise ``~/BioTrax``.
    strandedness     : nf-core strandedness value for the samplesheet.
                       "auto" (default) | "forward" | "reverse" | "unstranded".
    write_samplesheet: If True (default), write an nf-core/rnaseq samplesheet
                       after downloading (requires at least one successful FASTQ).
    samplesheet_path : Path for the samplesheet CSV.  Defaults to
                       <out_root>/SRA-ENA/samplesheet.csv when omitted.

    Returns
    -------
    dict with keys:
      "downloaded"       : list of per-file download result dicts (file_id, url,
                           local_path, md5, size_bytes, success, error)
      "runs"             : list of SeqRun dicts resolved from the accessions
      "n_success"        : count of successful file downloads
      "n_failed"         : count of failures
      "samplesheet_path" : path to the written samplesheet (when write_samplesheet
                           is True and at least one run succeeded)
      "error"            : error message if the overall call failed (else absent)
    """
    from biotrax.exporters.nfcore_rnaseq import write_nfcore_samplesheet
    from biotrax.core import download_items

    resolved_root = Path(out_root) if out_root is not None else get_default_download_root()
    adapter = SRAENAAdapter()
    all_runs: list[SeqRun] = []
    errors: list[str] = []

    for acc in accessions:
        try:
            runs = adapter.list_runs(acc)
            all_runs.extend(runs)
        except Exception as exc:
            errors.append(f"{acc}: {exc}")

    if not all_runs:
        return {
            "downloaded": [],
            "runs": [],
            "n_success": 0,
            "n_failed": 0,
            "errors": errors,
            "error": "No runs resolved from the provided accessions.",
        }

    # Download all FASTQs
    try:
        results = download_items(
            all_runs,
            out_root=resolved_root,
            gunzip=False,
            progress=False,
        )
    except Exception as exc:
        return {
            "downloaded": [],
            "runs": [_run_to_dict(r) for r in all_runs],
            "n_success": 0,
            "n_failed": len(all_runs),
            "errors": errors,
            "error": str(exc),
        }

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

    # Build local_paths map for samplesheet: run_accession -> [local_path(s)]
    local_paths: dict[str, list[str]] = {}
    for r, res in zip(all_runs, results):
        if res.success:
            acc_key = r.run_accession
            local_paths.setdefault(acc_key, []).append(str(res.local_path))

    # Write samplesheet
    ss_path_written: Optional[str] = None
    if write_samplesheet and local_paths:
        ss_out = Path(samplesheet_path) if samplesheet_path else (
            resolved_root / "SRA-ENA" / "samplesheet.csv"
        )
        try:
            write_nfcore_samplesheet(
                all_runs,
                ss_out,
                strandedness=strandedness,
                local_paths=local_paths,
            )
            ss_path_written = str(ss_out)
        except Exception as exc:
            errors.append(f"samplesheet: {exc}")

    return {
        "downloaded": downloaded,
        "runs": [_run_to_dict(r) for r in all_runs],
        "n_success": n_success,
        "n_failed": len(results) - n_success,
        "samplesheet_path": ss_path_written,
        "errors": errors,
    }


@mcp.tool()
def make_rnaseq_samplesheet(
    runs: list[dict],
    out_path: str,
    strandedness: str = "auto",
    local_paths: Optional[dict[str, list[str]]] = None,
    name_map: Optional[dict[str, str]] = None,
) -> dict:
    """
    Build an nf-core/rnaseq samplesheet (CSV) from SeqRun dicts.

    Use this when you already have SeqRun objects (e.g. from search_runs()
    or download_fastq()) and want to (re)generate the samplesheet without
    re-downloading files — for example to adjust sample labels or strandedness.

    Parameters
    ----------
    runs         : List of SeqRun dicts as returned by search_runs() or
                   download_fastq().  Each dict must have "run_accession" and
                   either "fastq_urls" (ENA HTTPS URLs) or local_paths entries.
    out_path     : Output CSV file path (created/overwritten).
    strandedness : nf-core strandedness value: "auto" (default), "forward",
                   "reverse", or "unstranded".  Use "reverse" for typical
                   Illumina TruSeq stranded PE libraries.
    local_paths  : Optional dict mapping run_accession -> [r1_path] or
                   [r1_path, r2_path].  When provided, local paths are used
                   instead of fastq_urls for that run.
    name_map     : Optional dict mapping run_accession -> custom sample label.
                   Falls back to biosample (when available) then run_accession.

    Returns
    -------
    dict with keys:
      "samplesheet_path" : absolute path to the written CSV
      "n_rows"           : number of rows written
      "error"            : error message if the write failed (else absent)
    """
    from biotrax.exporters.nfcore_rnaseq import write_nfcore_samplesheet
    from biotrax.core import SeqRun, Dataset

    # Reconstruct SeqRun objects from dicts
    run_objs: list[SeqRun] = []
    for rd in runs:
        parent_dict = rd.get("parent")
        parent = None
        if isinstance(parent_dict, dict):
            parent = Dataset(**{
                k: v for k, v in parent_dict.items()
                if k in Dataset.__dataclass_fields__
            })
        run_objs.append(SeqRun(
            run_accession=rd.get("run_accession", ""),
            study=rd.get("study"),
            sample=rd.get("sample"),
            library_strategy=rd.get("library_strategy"),
            library_layout=rd.get("library_layout"),
            instrument=rd.get("instrument"),
            read_count=rd.get("read_count"),
            organism=rd.get("organism", "Homo sapiens"),
            fastq_urls=rd.get("fastq_urls", []),
            fastq_md5=rd.get("fastq_md5", []),
            parent=parent,
        ))

    try:
        result_path = write_nfcore_samplesheet(
            run_objs,
            out_path=out_path,
            strandedness=strandedness,
            local_paths=local_paths,
            name_map=name_map,
        )
        # Count non-header rows
        with open(result_path, encoding="utf-8") as fh:
            n_rows = sum(1 for line in fh if line.strip()) - 1  # subtract header
        return {
            "samplesheet_path": str(result_path),
            "n_rows": max(n_rows, 0),
        }
    except Exception as exc:
        return {
            "samplesheet_path": None,
            "n_rows": 0,
            "error": str(exc),
        }


# ---------------------------------------------------------------------------
# Peak-library export tool
# ---------------------------------------------------------------------------

@mcp.tool()
def make_reli_index(
    track_files: list[dict],
    local_paths: list[str],
    out_path: str,
    annotated: bool = True,
) -> dict:
    """
    Build an RBP-RELI / TF-RELI library index from downloaded BED/narrowPeak
    TrackFiles.

    The RELI binary consumes a two-column tab-delimited index (no header):
        <track_name>\\t<local_file_path>

    This tool writes both the minimal RELI-binary-compatible index and an
    annotated TSV with full provenance columns (target, source, assay, genome).

    Track name rule (deterministic, documented)
    -------------------------------------------
    Format: <TARGET>_<BIOSAMPLE>_<SOURCE>_<FILE_ID>
    Safe characters [A-Za-z0-9_.-]; all others replaced with '_'.
    Consecutive underscores collapsed. Truncated to 120 chars.
    This matches the naming convention of Brian's existing prom50/prom60
    CLIP-seq library indexes.

    Parameters
    ----------
    track_files  : List of TrackFile dicts (from list_track_files() or
                   download_tracks()). Used for metadata (target, biosample,
                   source, file_id, assay, genome).
    local_paths  : List of absolute local file paths parallel to track_files.
                   A path must be non-empty for the row to be included.
    out_path     : Path for the output .index file (minimal 2-column RELI format).
                   If annotated=True, also writes <out_path>.annotated.tsv.
    annotated    : If True (default), also write an annotated TSV with columns:
                   track_name, file_path, target, source, assay, genome.

    Returns
    -------
    dict with keys:
      "index_path"      : path to the minimal two-column RELI index
      "annotated_path"  : path to the annotated TSV (when annotated=True)
      "n_tracks"        : number of tracks written to the index
      "error"           : error message if the write failed (else absent)
    """
    from biotrax.exporters.reli_index import (
        write_reli_index,
        write_reli_index_annotated,
        track_name_for,
    )
    from biotrax.core import TrackFile, Dataset

    if len(track_files) != len(local_paths):
        return {
            "index_path": None,
            "annotated_path": None,
            "n_tracks": 0,
            "error": (
                f"track_files ({len(track_files)}) and local_paths "
                f"({len(local_paths)}) must have equal length."
            ),
        }

    # Reconstruct TrackFile objects
    tf_objs: list[TrackFile] = []
    for td in track_files:
        parent_dict = td.get("parent")
        parent = None
        if isinstance(parent_dict, dict):
            parent = Dataset(**{
                k: v for k, v in parent_dict.items()
                if k in Dataset.__dataclass_fields__
            })
        tf_objs.append(TrackFile(
            source=td.get("source", "unknown"),
            dataset_id=td.get("dataset_id", ""),
            file_id=td.get("file_id", ""),
            target=td.get("target"),
            assay=td.get("assay"),
            biosample=td.get("biosample"),
            genome=normalize_genome(td.get("genome")),
            output_type=td.get("output_type"),
            file_format=td.get("file_format"),
            url=td.get("url", ""),
            size=td.get("size"),
            md5=td.get("md5"),
            parent=parent,
        ))

    lp_objs = [Path(p) if p else None for p in local_paths]

    try:
        index_path = write_reli_index(tf_objs, lp_objs, out_path)
        annotated_path = None
        if annotated:
            ann_out = str(out_path) + ".annotated.tsv"
            annotated_path = write_reli_index_annotated(tf_objs, lp_objs, ann_out)

        n_tracks = sum(1 for p in lp_objs if p)
        return {
            "index_path": str(index_path),
            "annotated_path": str(annotated_path) if annotated_path else None,
            "n_tracks": n_tracks,
        }
    except Exception as exc:
        return {
            "index_path": None,
            "annotated_path": None,
            "n_tracks": 0,
            "error": str(exc),
        }


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    mcp.run(transport="stdio")
