"""
biotrax/core.py — shared backbone for BioTrax.

Contents
--------
1. Data models: Dataset, TrackFile, SeqRun  (dataclass-based, JSON-serializable)
2. BioTraxHTTPClient                        (httpx, retry, timeout, User-Agent)
3. Genome normalization                     (GRCh38 <-> hg38, etc.)
4. Filesystem slug                          (deterministic, safe, documented rule)
5. Download + provenance writer             (section-7 layout, manifests, md5, index)

Public API
----------
Dataset                     dataclass
TrackFile                   dataclass
SeqRun                      dataclass
BioTraxHTTPClient           class
  .get(url, **kw)           -> httpx.Response
  .stream_download(url, path, *, chunk=65536) -> md5_hex str
normalize_genome(s)         -> str   e.g. "hg38" -> "GRCh38", "GRCh38" -> "GRCh38"
filesystem_slug(s)          -> str   safe filesystem name (see SLUG_RULE)
download_items(items, out_root, *, gunzip, progress) -> list[DownloadResult]
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import time
import csv
from dataclasses import dataclass, field, asdict
from datetime import date, datetime
from pathlib import Path
from typing import Any, Optional

import httpx


# ---------------------------------------------------------------------------
# 0. Portable download-root resolution
# ---------------------------------------------------------------------------

def get_default_download_root() -> Path:
    """
    Return the default root directory for BioTrax downloads.

    Precedence (highest → lowest):
    1. Environment variable ``BIOTRAX_DOWNLOAD_ROOT`` — if set and non-empty,
       this path is used as-is (supports any OS path convention).
    2. ``Path.home() / "BioTrax"`` — a portable per-user default that works
       on Linux, macOS, and Windows without any configuration.

    Explicit ``out_root=`` arguments passed to download functions always
    override this default (explicit arg > env > home default).

    Example local setup (Brian's research machine)::

        export BIOTRAX_DOWNLOAD_ROOT=F:\\BioTrax   # Windows PowerShell / MCP env
        # or:
        BIOTRAX_DOWNLOAD_ROOT=/mnt/f/BioTrax        # WSL

    Returns
    -------
    Path
        The resolved default download root (not created by this function).
    """
    env_val = os.environ.get("BIOTRAX_DOWNLOAD_ROOT", "").strip()
    if env_val:
        return Path(env_val)
    return Path.home() / "BioTrax"

# ---------------------------------------------------------------------------
# 1. Data models
# ---------------------------------------------------------------------------

@dataclass
class Dataset:
    """
    One experiment / series / dataset from any source.

    Fields
    ------
    source          : str   — "ENCODE" | "ChIP-Atlas" | "ReMap" | "GEO" | "SRA-ENA"
    dataset_id      : str   — primary accession (e.g. ENCSR000AKW, GSE12345, PRJNA12345)
    target          : str | None  — protein / antigen target (e.g. "QKI", "CTCF")
    assay           : str | None  — assay type (e.g. "eCLIP", "ChIP-seq", "RNA-seq")
    biosample       : str | None  — cell line / tissue (e.g. "HepG2", "K562")
    organism        : str         — defaults "Homo sapiens"
    genome          : str | None  — normalized (e.g. "GRCh38")
    n_files         : int         — number of downloadable files (0 = unknown)
    publication_doi : str | None  — DOI resolved from PMID where possible
    pmid            : str | None  — PubMed ID
    design_note     : str | None  — <=2-sentence human-readable experiment setup
    source_url      : str | None  — canonical URL for this dataset in the source portal
    retrieved       : str         — ISO date string of when BioTrax fetched this record
    extra           : dict        — source-specific fields (never fabricated by BioTrax)
    ignored_filters : list[str]   — filter keys this source couldn't apply (transparency)
    """
    source: str
    dataset_id: str
    target: Optional[str] = None
    assay: Optional[str] = None
    biosample: Optional[str] = None
    organism: str = "Homo sapiens"
    genome: Optional[str] = None
    n_files: int = 0
    publication_doi: Optional[str] = None
    pmid: Optional[str] = None
    design_note: Optional[str] = None
    source_url: Optional[str] = None
    retrieved: str = field(default_factory=lambda: date.today().isoformat())
    extra: dict = field(default_factory=dict)
    ignored_filters: list = field(default_factory=list)

    def to_dict(self) -> dict:
        """JSON-serializable dict."""
        return asdict(self)

    def to_json(self, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent)


@dataclass
class TrackFile:
    """
    One downloadable peak / track / signal file.

    Fields
    ------
    source          : str          — parent source
    dataset_id      : str          — parent Dataset.dataset_id
    file_id         : str          — source-specific file accession / id
    target          : str | None
    assay           : str | None
    biosample       : str | None
    genome          : str | None   — normalized genome assembly
    output_type     : str | None   — "peaks" | "signal" | "IDR peaks" | etc.
    file_format     : str | None   — "narrowPeak" | "bed" | "bigBed" | "bigWig" | etc.
    url             : str          — direct download URL
    size            : int | None   — bytes
    md5             : str | None   — expected md5 (when source provides it)
    parent          : Dataset | None  — back-reference to owning Dataset
    """
    source: str
    dataset_id: str
    file_id: str
    target: Optional[str] = None
    assay: Optional[str] = None
    biosample: Optional[str] = None
    genome: Optional[str] = None
    output_type: Optional[str] = None
    file_format: Optional[str] = None
    url: str = ""
    size: Optional[int] = None
    md5: Optional[str] = None
    parent: Optional[Dataset] = None

    def to_dict(self) -> dict:
        d = asdict(self)
        # Replace parent dataclass with just the id to keep JSON flat
        if self.parent is not None:
            d["parent"] = self.parent.dataset_id
        return d

    def to_json(self, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent)


@dataclass
class SeqRun:
    """
    One sequencing run (SRR / ERR / DRR) — used by the SRA/ENA adapter.

    Fields
    ------
    run_accession   : str          — e.g. SRR12345678
    study           : str | None   — SRP / PRJNA / ERP accession
    sample          : str | None   — SRS / ERS / SAMN accession
    library_strategy: str | None   — RNA-Seq | ChIP-Seq | eCLIP | ATAC-seq | ...
    library_layout  : str | None   — PAIRED | SINGLE
    instrument      : str | None   — e.g. "Illumina NovaSeq 6000"
    read_count      : int | None   — total reads (when metadata available)
    organism        : str          — defaults "Homo sapiens"
    fastq_urls      : list[str]    — ENA FTP FASTQ URLs (R1 first, R2 second if PE)
    fastq_md5       : list[str]    — parallel md5 list
    parent          : Dataset | None  — back-reference to owning Dataset
    """
    run_accession: str
    study: Optional[str] = None
    sample: Optional[str] = None
    library_strategy: Optional[str] = None
    library_layout: Optional[str] = None
    instrument: Optional[str] = None
    read_count: Optional[int] = None
    organism: str = "Homo sapiens"
    fastq_urls: list = field(default_factory=list)
    fastq_md5: list = field(default_factory=list)
    parent: Optional[Dataset] = None

    def to_dict(self) -> dict:
        d = asdict(self)
        if self.parent is not None:
            d["parent"] = self.parent.dataset_id
        return d

    def to_json(self, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent)


# ---------------------------------------------------------------------------
# 2. HTTP client
# ---------------------------------------------------------------------------

BIOTRAX_UA = "BioTrax/0.1.0 (github.com/SpaceSorcerer/BioTrax; contact: gsdewson@utmb.edu)"

class BioTraxHTTPClient:
    """
    Shared httpx-based HTTP client with:
    - Descriptive User-Agent identifying BioTrax to public APIs
    - Configurable timeout (default 30 s connect / 120 s read)
    - Simple exponential-backoff retry on 429 / 5xx (up to `max_retries`)

    Usage
    -----
    client = BioTraxHTTPClient()
    resp = client.get("https://www.encodeproject.org/search/?type=Experiment")
    md5  = client.stream_download("https://example.com/file.bed", Path("/tmp/file.bed"))
    """

    def __init__(
        self,
        *,
        timeout: tuple[float, float] = (30.0, 120.0),
        max_retries: int = 4,
        backoff_base: float = 1.5,
        headers: dict[str, str] | None = None,
    ):
        self.max_retries = max_retries
        self.backoff_base = backoff_base
        default_headers = {"User-Agent": BIOTRAX_UA, "Accept": "application/json"}
        if headers:
            default_headers.update(headers)
        self._client = httpx.Client(
            timeout=httpx.Timeout(timeout[0], read=timeout[1]),
            headers=default_headers,
            follow_redirects=True,
        )

    # ------------------------------------------------------------------
    def get(self, url: str, **kwargs) -> httpx.Response:
        """GET with retry on 429 / 5xx."""
        return self._request_with_retry("GET", url, **kwargs)

    def post(self, url: str, **kwargs) -> httpx.Response:
        """POST with retry on 429 / 5xx."""
        return self._request_with_retry("POST", url, **kwargs)

    def _request_with_retry(self, method: str, url: str, **kwargs) -> httpx.Response:
        last_exc: Exception | None = None
        for attempt in range(self.max_retries + 1):
            try:
                resp = self._client.request(method, url, **kwargs)
                if resp.status_code == 429 or resp.status_code >= 500:
                    wait = self.backoff_base ** attempt
                    time.sleep(wait)
                    continue
                # 404 is returned by some source APIs (ENCODE, ReMap) for
                # "no results" rather than a true error — don't retry, return.
                # Callers must handle 404 appropriately (typically return []).
                if resp.status_code == 404:
                    return resp
                resp.raise_for_status()
                return resp
            except httpx.TimeoutException as e:
                last_exc = e
                time.sleep(self.backoff_base ** attempt)
            except httpx.HTTPStatusError:
                raise
        raise RuntimeError(
            f"BioTraxHTTPClient: {method} {url} failed after {self.max_retries} retries"
        ) from last_exc

    # ------------------------------------------------------------------
    def stream_download(
        self,
        url: str,
        dest: Path,
        *,
        chunk_size: int = 65536,
        expected_md5: str | None = None,
    ) -> str:
        """
        Stream-download `url` to `dest`, compute md5.

        Parameters
        ----------
        url           : download URL
        dest          : local Path (parent dir must exist)
        chunk_size    : bytes per read chunk (default 64 KiB)
        expected_md5  : if provided, raises ValueError on mismatch

        Returns
        -------
        str — lowercase hex md5 of downloaded bytes
        """
        h = hashlib.md5()
        with self._client.stream("GET", url) as resp:
            resp.raise_for_status()
            with open(dest, "wb") as fh:
                for chunk in resp.iter_bytes(chunk_size):
                    fh.write(chunk)
                    h.update(chunk)
        actual = h.hexdigest()
        if expected_md5 and actual != expected_md5.lower():
            raise ValueError(
                f"MD5 mismatch for {dest.name}: expected {expected_md5}, got {actual}"
            )
        return actual

    def close(self):
        self._client.close()

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()


# ---------------------------------------------------------------------------
# 3. Genome normalization
# ---------------------------------------------------------------------------

# Canonical form for our purposes is "GRCh38" (UCSC alias "hg38" also accepted).
# The spec says "GRCh38 / hg38 default" — we store GRCh38 as the canonical label
# but allow hg38 as an alias. Adapters can pass either; callers get back canonical.

_GENOME_ALIASES: dict[str, str] = {
    # Human
    "grch38":  "GRCh38",
    "hg38":    "GRCh38",
    "hg38_no_alt": "GRCh38",
    "grch37":  "GRCh37",
    "hg19":    "GRCh37",
    "hg18":    "NCBI36",
    # Mouse
    "grcm39":  "GRCm39",
    "mm39":    "GRCm39",
    "grcm38":  "GRCm38",
    "mm10":    "GRCm38",
    "mm9":     "NCBI37",
    # Rat
    "rnor6":   "Rnor_6.0",
    "rn6":     "Rnor_6.0",
    # Fly
    "dm6":     "dm6",
    "dm3":     "dm3",
    # Worm
    "ce11":    "WBcel235",
    "wbcel235":"WBcel235",
    # Zebrafish
    "grcz11":  "GRCz11",
    "danrer11": "GRCz11",
    # T2T
    "t2t-chm13v2.0": "T2T-CHM13v2.0",
    "chm13":   "T2T-CHM13v2.0",
}

DEFAULT_GENOME = "GRCh38"


def normalize_genome(genome: str | None) -> str:
    """
    Normalize a genome string to a canonical BioTrax label.

    Lookup is case-insensitive. Returns DEFAULT_GENOME ("GRCh38") if None.

    Examples
    --------
    >>> normalize_genome("hg38")
    'GRCh38'
    >>> normalize_genome("GRCh38")
    'GRCh38'
    >>> normalize_genome("mm10")
    'GRCm38'
    >>> normalize_genome(None)
    'GRCh38'
    """
    if genome is None:
        return DEFAULT_GENOME
    key = genome.strip().lower()
    return _GENOME_ALIASES.get(key, genome.strip())  # unknown → pass through as-is


# ---------------------------------------------------------------------------
# 4. Filesystem slug
# ---------------------------------------------------------------------------

# SLUG_RULE (documented + deterministic):
#   1. Strip leading/trailing whitespace.
#   2. Replace any run of characters NOT in [A-Za-z0-9._-] with a single hyphen.
#   3. Collapse consecutive hyphens to one.
#   4. Strip leading/trailing hyphens.
#   5. Truncate to MAX_SLUG_LEN characters (default 80).
# The separator between logical parts of a folder name is "__" (double underscore)
# so that single underscores in gene names (e.g. QKI_5) are preserved.

MAX_SLUG_LEN = 80


def filesystem_slug(s: str, max_len: int = MAX_SLUG_LEN) -> str:
    """
    Convert an arbitrary string to a safe, deterministic filesystem name.

    SLUG_RULE
    ---------
    1. Strip leading/trailing whitespace.
    2. Replace any run of characters NOT in [A-Za-z0-9._-] with '-'.
    3. Collapse consecutive hyphens to one.
    4. Strip leading/trailing hyphens.
    5. Truncate to `max_len` characters (default 80).

    Logical compound names (e.g. target + biosample) should be joined by '__'
    (double-underscore) BEFORE calling this function so the separator survives.

    Examples
    --------
    >>> filesystem_slug("QKI eCLIP / K562")
    'QKI-eCLIP-K562'
    >>> filesystem_slug("CTCF__ChIP-seq__HepG2__ENCSR000BKN")
    'CTCF__ChIP-seq__HepG2__ENCSR000BKN'
    >>> filesystem_slug("my dataset (v2) [hg38]")
    'my-dataset-v2-hg38'
    """
    s = s.strip()
    s = re.sub(r"[^A-Za-z0-9._\-]+", "-", s)
    s = re.sub(r"-{2,}", "-", s)
    # Preserve __ separators: they were inserted before calling slug, so any
    # __ that survived the above (they will, since _ is safe) stays.
    s = s.strip("-")
    return s[:max_len]


# ---------------------------------------------------------------------------
# 5. Download + provenance writer
# ---------------------------------------------------------------------------

# Layout (section 7):
#   <out_root>/<SOURCE>/<genome>/<slug>/
#       <files>
#       manifest.tsv
#       metadata.json
#       README.md
#   <out_root>/_index/biotrax_downloads_index.tsv

INDEX_FNAME = "biotrax_downloads_index.tsv"
INDEX_COLS = [
    "source", "dataset_id", "target", "assay", "biosample",
    "genome", "n_files", "local_path", "retrieved", "doi", "pmid",
]

MANIFEST_COLS = [
    "filename", "url", "md5", "size_bytes", "file_format", "output_type", "file_id",
]


@dataclass
class DownloadResult:
    """Result of downloading one TrackFile or SeqRun FASTQ."""
    file_id: str
    url: str
    local_path: Path
    md5: str
    size_bytes: int
    success: bool
    error: Optional[str] = None


def _leaf_dir(out_root: Path, item: "TrackFile | SeqRun") -> Path:
    """
    Compute the leaf directory path for a download item.

    TrackFile layout: <out_root>/<SOURCE>/<genome>/<slug>/
    SeqRun layout:    <out_root>/SRA-ENA/<study>/<run_accession>/
    """
    if isinstance(item, TrackFile):
        genome = normalize_genome(item.genome)
        parts = [
            p for p in [item.target, item.assay, item.biosample, item.dataset_id]
            if p
        ]
        slug = filesystem_slug("__".join(parts))
        return out_root / filesystem_slug(item.source) / genome / slug
    else:  # SeqRun
        study = item.study or item.parent.dataset_id if item.parent else "unknown"
        return out_root / "SRA-ENA" / filesystem_slug(study) / item.run_accession


def _write_manifest(leaf: Path, results: list[DownloadResult], files: list) -> None:
    """Write/append manifest.tsv in the leaf directory."""
    manifest_path = leaf / "manifest.tsv"
    write_header = not manifest_path.exists()
    with open(manifest_path, "a", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=MANIFEST_COLS, delimiter="\t")
        if write_header:
            writer.writeheader()
        for res, f in zip(results, files):
            if not res.success:
                continue
            writer.writerow({
                "filename": res.local_path.name,
                "url": res.url,
                "md5": res.md5,
                "size_bytes": res.size_bytes,
                "file_format": getattr(f, "file_format", None) or "",
                "output_type": getattr(f, "output_type", None) or "",
                "file_id": getattr(f, "file_id", None) or getattr(f, "run_accession", ""),
            })


def _write_metadata(leaf: Path, dataset: Dataset) -> None:
    """Write metadata.json for the dataset in the leaf directory."""
    meta_path = leaf / "metadata.json"
    with open(meta_path, "w", encoding="utf-8") as fh:
        json.dump(dataset.to_dict(), fh, indent=2)


def _write_readme(leaf: Path, dataset: Dataset, results: list[DownloadResult]) -> None:
    """Write a human-readable README.md in the leaf directory."""
    ok = [r for r in results if r.success]
    lines = [
        f"# BioTrax Download — {dataset.dataset_id}",
        "",
        f"**Source:** {dataset.source}  ",
        f"**Target:** {dataset.target or 'N/A'}  ",
        f"**Assay:** {dataset.assay or 'N/A'}  ",
        f"**Biosample:** {dataset.biosample or 'N/A'}  ",
        f"**Organism:** {dataset.organism}  ",
        f"**Genome:** {dataset.genome or 'N/A'}  ",
        f"**Retrieved:** {dataset.retrieved}  ",
        "",
    ]
    if dataset.design_note:
        lines += [f"## Experiment Design", "", dataset.design_note, ""]
    if dataset.publication_doi or dataset.pmid:
        lines += ["## Publication", ""]
        if dataset.publication_doi:
            lines.append(f"- DOI: https://doi.org/{dataset.publication_doi}")
        if dataset.pmid:
            lines.append(f"- PMID: https://pubmed.ncbi.nlm.nih.gov/{dataset.pmid}/")
        lines.append("")
    if dataset.source_url:
        lines += [f"## Source Portal", "", f"- {dataset.source_url}", ""]
    lines += [
        "## Files",
        "",
        "| Filename | MD5 | Size (bytes) |",
        "|----------|-----|--------------|",
    ]
    for r in ok:
        lines.append(f"| {r.local_path.name} | {r.md5} | {r.size_bytes} |")
    lines += ["", "_Generated by BioTrax._"]
    (leaf / "README.md").write_text("\n".join(lines), encoding="utf-8")


def _append_index(out_root: Path, dataset: Dataset, leaf: Path, n_files: int) -> None:
    """Append one row to the master downloads index TSV."""
    index_dir = out_root / "_index"
    index_dir.mkdir(parents=True, exist_ok=True)
    index_path = index_dir / INDEX_FNAME
    write_header = not index_path.exists()
    with open(index_path, "a", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=INDEX_COLS, delimiter="\t")
        if write_header:
            writer.writeheader()
        writer.writerow({
            "source": dataset.source,
            "dataset_id": dataset.dataset_id,
            "target": dataset.target or "",
            "assay": dataset.assay or "",
            "biosample": dataset.biosample or "",
            "genome": dataset.genome or "",
            "n_files": n_files,
            "local_path": str(leaf),
            "retrieved": dataset.retrieved,
            "doi": dataset.publication_doi or "",
            "pmid": dataset.pmid or "",
        })


def download_items(
    items: list["TrackFile | SeqRun"],
    out_root: Path | str,
    *,
    gunzip: bool = False,
    progress: bool = True,
    client: BioTraxHTTPClient | None = None,
) -> list[DownloadResult]:
    """
    Download a list of TrackFile or SeqRun objects.

    Parameters
    ----------
    items    : list of TrackFile or SeqRun instances
    out_root : root download directory.  Callers should pass
               ``get_default_download_root()`` when no explicit path is given
               (env var ``BIOTRAX_DOWNLOAD_ROOT`` > ``~/BioTrax``).
    gunzip   : if True, decompress .gz files after download
    progress : if True, print progress to stdout
    client   : optional shared BioTraxHTTPClient; one is created if not provided

    Returns
    -------
    list[DownloadResult] — one per URL attempted

    Side effects
    ------------
    - Writes files into the section-7 layout under out_root
    - Writes/appends manifest.tsv + metadata.json + README.md per leaf dir
    - Appends to <out_root>/_index/biotrax_downloads_index.tsv
    """
    import gzip
    import shutil

    out_root = Path(out_root)
    own_client = client is None
    if own_client:
        client = BioTraxHTTPClient()

    results: list[DownloadResult] = []
    # Group by dataset for provenance writing
    by_dataset: dict[str, list] = {}

    try:
        for item in items:
            leaf = _leaf_dir(out_root, item)
            leaf.mkdir(parents=True, exist_ok=True)

            # Determine URLs to download
            if isinstance(item, TrackFile):
                urls = [(item.url, item.file_id, item.md5)]
            else:  # SeqRun — may have multiple FASTQ URLs
                urls = list(zip(
                    item.fastq_urls,
                    [f"{item.run_accession}_{i+1}" for i in range(len(item.fastq_urls))],
                    item.fastq_md5 + [None] * max(0, len(item.fastq_urls) - len(item.fastq_md5)),
                ))

            item_results = []
            for url, fid, expected_md5 in urls:
                if not url:
                    continue
                fname = url.split("/")[-1].split("?")[0] or fid
                dest = leaf / fname

                if progress:
                    print(f"  Downloading {fname} ...", end=" ", flush=True)

                try:
                    actual_md5 = client.stream_download(
                        url, dest, expected_md5=expected_md5
                    )
                    size = dest.stat().st_size

                    if gunzip and dest.suffix == ".gz":
                        out_path = dest.with_suffix("")
                        with gzip.open(dest, "rb") as f_in, open(out_path, "wb") as f_out:
                            shutil.copyfileobj(f_in, f_out)
                        dest.unlink()
                        dest = out_path

                    if progress:
                        print(f"OK ({size:,} bytes, md5={actual_md5[:8]}…)")

                    item_results.append(DownloadResult(
                        file_id=fid, url=url, local_path=dest,
                        md5=actual_md5, size_bytes=size, success=True,
                    ))
                except Exception as exc:
                    if progress:
                        print(f"FAILED: {exc}")
                    item_results.append(DownloadResult(
                        file_id=fid, url=url, local_path=dest,
                        md5="", size_bytes=0, success=False, error=str(exc),
                    ))

            results.extend(item_results)

            # Provenance — write per-dataset artifacts
            dataset = item.parent
            if dataset is not None:
                key = dataset.dataset_id
                if key not in by_dataset:
                    by_dataset[key] = (dataset, leaf, [], [])
                _, _, ds_items, ds_results = by_dataset[key]
                ds_items.append(item)
                ds_results.extend(item_results)

        # Write provenance for each dataset group
        for dataset, leaf, ds_items, ds_results in by_dataset.values():
            _write_manifest(leaf, ds_results, ds_items)
            _write_metadata(leaf, dataset)
            _write_readme(leaf, dataset, ds_results)
            ok_count = sum(1 for r in ds_results if r.success)
            _append_index(out_root, dataset, leaf, ok_count)

    finally:
        if own_client:
            client.close()

    return results
