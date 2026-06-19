"""
biotrax/sources/encode.py — ENCODE portal REST adapter.

Source: https://www.encodeproject.org
API:    REST/JSON — search endpoint + per-experiment fetch for full file objects.

Capabilities
------------
  search      : /search/?type=Experiment   — all assays (eCLIP, ChIP-seq, ATAC, DNase, ...)
  list_files  : /search/?type=File         — file-level query per experiment accession
  doi_resolve : PMID -> DOI extracted from references[].identifiers (e.g. "doi:10.xxxx")
  design_note : assay_title + biosample + lab + description summary (<=2 sentences)
  download    : direct HTTPS URLs via /files/<accession>/@@download/<accession>.<ext>

Schema notes (observed 2026-06-19 against live ENCODE portal)
-------------------------------------------------------------
- Search returns experiment stubs; file fields are @id stubs only — must fetch /experiments/<ACC>/
  OR use /search/?type=File&dataset=/experiments/<ACC>/ to get full file objects.
- references[] are embedded objects containing identifiers like:
    "doi:10.1038/s41586-020-2077-3"    -> DOI
    "PMID:32728246"                     -> PMID
    "PMCID:PMC7410833"                  -> PMCID (not stored, but PMID preferred)
- biosample_ontology is an embedded dict with .term_name (e.g. "K562")
- target is an embedded dict or string with .label (e.g. "QKI")
- assembly filter on file search: "GRCh38" (not "hg38" — portal accepts either but
  canonical ENCODE label is "GRCh38")
- Download URL pattern: https://www.encodeproject.org/files/<ACC>/@@download/<ACC>.<fmt>[.gz]
  (derived from href field: /files/<ACC>/@@download/<ACC>.<fmt>.gz)
- cloud_metadata.url (S3) is NOT always present in file search results; use href-derived URL.

Supported filters (ENCODE-specific)
------------------------------------
  lab              : lab name slug or title  (e.g. "gene-yeo", "Gene Yeo, UCSD")
  assay_title      : exact ENCODE assay_title (e.g. "eCLIP", "TF ChIP-seq", "ATAC-seq")
  biosample_ontology: cell type term (e.g. "K562", "HepG2")
  assembly         : genome assembly string (e.g. "GRCh38")
  status           : experiment status (default "released")
  date_released    : date filter (e.g. "2020-01-01")
  output_type      : for list_files — filter by output_type (e.g. "peaks", "IDR thresholded peaks")
"""

from __future__ import annotations

import re
from datetime import date
from typing import Any, Optional

from biotrax.core import (
    BioTraxHTTPClient,
    Dataset,
    TrackFile,
    normalize_genome,
)
from biotrax.sources.base import SourceAdapter

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

ENCODE_BASE = "https://www.encodeproject.org"
ENCODE_SEARCH = f"{ENCODE_BASE}/search/"

# Genome aliases from UCSC to ENCODE portal labels (ENCODE uses both, GRCh38 is canonical)
_GENOME_TO_ENCODE: dict[str, str] = {
    "GRCh38": "GRCh38",
    "hg38":   "GRCh38",
    "GRCh37": "hg19",
    "hg19":   "hg19",
    "GRCm38": "mm10",
    "mm10":   "mm10",
    "GRCm39": "mm39",
    "mm39":   "mm39",
}

# Track-relevant output types for filtering
PEAK_OUTPUT_TYPES = {
    "peaks",
    "IDR thresholded peaks",
    "IDR ranked peaks",
    "pseudoreplicated IDR thresholded peaks",
    "conservative IDR thresholded peaks",
    "optimal IDR thresholded peaks",
    "replicated peaks",
    "stable peaks",
}

# Default output type filter for list_files (caller can override)
DEFAULT_PEAK_OUTPUT_TYPES = {"peaks", "IDR thresholded peaks", "IDR ranked peaks"}

# Track file formats we care about
TRACK_FORMATS = {"bed", "narrowPeak", "bigBed", "bigWig"}

# Supported ENCODE-specific filter keys
_SUPPORTED_FILTERS = [
    "lab",
    "assay_title",
    "biosample_ontology",
    "assembly",
    "status",
    "date_released",
    "output_type",
]


# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

def _extract_pmid_doi(references: list[dict]) -> tuple[Optional[str], Optional[str]]:
    """
    Extract the best PMID and DOI from a list of ENCODE reference objects.

    ENCODE references carry an `identifiers` list with entries like:
      "PMID:32728246"
      "doi:10.1038/s41586-020-2077-3"
      "PMCID:PMC7410833"

    Strategy: prefer the reference that has BOTH a PMID and a DOI;
    fall back to first PMID found + first DOI found across all references.

    Returns (pmid_str, doi_str) — both may be None.
    """
    all_pmids: list[str] = []
    all_dois: list[str] = []
    # Prefer references that have both
    for ref in references:
        idents = ref.get("identifiers", [])
        ref_pmids = [i[5:] for i in idents if i.upper().startswith("PMID:")]
        ref_dois  = [i[4:] for i in idents if i.lower().startswith("doi:")]
        all_pmids.extend(ref_pmids)
        all_dois.extend(ref_dois)
        if ref_pmids and ref_dois:
            return ref_pmids[0], ref_dois[0]
    # Fallback: first PMID + first DOI found anywhere
    pmid = all_pmids[0] if all_pmids else None
    doi  = all_dois[0]  if all_dois  else None
    return pmid, doi


def _make_design_note(exp: dict) -> Optional[str]:
    """
    Build a <=2-sentence design note from ENCODE experiment metadata.

    Uses: assay_title, biosample_ontology.term_name, target.label, lab.title,
    and description (if short enough and informative).
    """
    parts: list[str] = []
    assay = exp.get("assay_title") or ""
    biosample = ""
    bsont = exp.get("biosample_ontology")
    if isinstance(bsont, dict):
        biosample = bsont.get("term_name", "")
    elif isinstance(bsont, str):
        biosample = bsont

    target_label = ""
    tgt = exp.get("target")
    if isinstance(tgt, dict):
        target_label = tgt.get("label", "")
    elif isinstance(tgt, str):
        target_label = tgt

    lab_title = ""
    lab = exp.get("lab")
    if isinstance(lab, dict):
        lab_title = lab.get("title", "")

    # Sentence 1: assay + target + biosample
    s1_parts = [p for p in [assay, target_label, biosample] if p]
    if s1_parts:
        parts.append(f"{', '.join(s1_parts)} experiment from ENCODE.")

    # Sentence 2: lab + release date (if available) or description excerpt
    desc = exp.get("description", "").strip()
    if lab_title or exp.get("date_released"):
        s2 = f"Lab: {lab_title}; released {exp.get('date_released', 'N/A')}."
        if desc and len(desc) < 160:
            s2 = desc
        parts.append(s2)
    elif desc and len(desc) < 200:
        parts.append(desc)

    return " ".join(parts) if parts else None


def _target_label(exp: dict) -> Optional[str]:
    """Extract target label from experiment dict."""
    tgt = exp.get("target")
    if isinstance(tgt, dict):
        return tgt.get("label") or tgt.get("name")
    if isinstance(tgt, str):
        # Sometimes it's just a /targets/QKI-human/ path
        m = re.search(r"/targets/([^/]+)/", tgt)
        if m:
            return m.group(1).split("-")[0]
        return tgt
    return None


def _biosample_name(exp: dict) -> Optional[str]:
    """Extract biosample term_name from experiment dict."""
    bsont = exp.get("biosample_ontology")
    if isinstance(bsont, dict):
        return bsont.get("term_name")
    if isinstance(bsont, str):
        return bsont
    return None


def _file_download_url(file_obj: dict) -> str:
    """
    Build a direct download URL from an ENCODE file object.

    Uses `href` field (/files/<ACC>/@@download/<ACC>.<ext>.gz) prepended with
    ENCODE_BASE. Falls back to constructing from accession + file_format.
    """
    href = file_obj.get("href", "")
    if href:
        return f"{ENCODE_BASE}{href}"
    # Fallback: construct from accession + file_format
    acc = file_obj.get("accession", "")
    fmt = file_obj.get("file_format", "bed")
    return f"{ENCODE_BASE}/files/{acc}/@@download/{acc}.{fmt}.gz"


def _normalize_output_type(output_type: Optional[str]) -> Optional[str]:
    """Map caller-friendly output_type aliases to ENCODE canonical names."""
    if output_type is None:
        return None
    _MAP = {
        "peaks":       "peaks",
        "peak":        "peaks",
        "idr peaks":   "IDR thresholded peaks",
        "idr":         "IDR thresholded peaks",
        "signal":      "signal of unique reads",
        "bigwig":      "signal of unique reads",
    }
    return _MAP.get(output_type.lower(), output_type)


def _normalize_assay_title(assay: Optional[str]) -> Optional[str]:
    """
    Map caller-friendly assay strings to ENCODE assay_title values.

    ENCODE uses specific assay_title labels; the most common mismatch is
    "ChIP-seq" vs the ENCODE-specific "TF ChIP-seq" / "Histone ChIP-seq".
    When the caller passes generic "ChIP-seq", we omit the assay_title filter
    so ENCODE returns all ChIP flavors — use filters["assay_title"] for precision.
    Callers who need an exact match should pass filters={"assay_title": "TF ChIP-seq"}.
    """
    if assay is None:
        return None
    a = assay.strip().lower()
    _EXACT = {
        "eclip":        "eCLIP",
        "eclip-seq":    "eCLIP",
        "atac-seq":     "ATAC-seq",
        "atac_seq":     "ATAC-seq",
        "atac":         "ATAC-seq",
        "dnase-seq":    "DNase-seq",
        "dnase":        "DNase-seq",
        "rna-seq":      "total RNA-seq",
        "rnaseq":       "total RNA-seq",
        "scrna-seq":    "scRNA-seq",
        "wgbs":         "WGBS",
        "bisulfite-seq":"WGBS",
        "hi-c":         "Hi-C",
        "hic":          "Hi-C",
        # ChIP variants: return None (no assay_title filter) to match all ChIP types
        "chip-seq":     None,
        "chip_seq":     None,
        "chipseq":      None,
        "chip":         None,
        "tf chip-seq":  "TF ChIP-seq",
        "tf chipseq":   "TF ChIP-seq",
        "histone chip-seq": "Histone ChIP-seq",
        "histone chipseq":  "Histone ChIP-seq",
    }
    if a in _EXACT:
        return _EXACT[a]
    # Unknown assay — pass through as-is (user may know the exact ENCODE label)
    return assay


def _encode_genome(genome: Optional[str]) -> str:
    """
    Convert a normalized genome label (e.g. 'GRCh38') to ENCODE assembly string.

    ENCODE portal accepts both 'GRCh38' and 'hg38'; we use 'GRCh38' as canonical.
    """
    norm = normalize_genome(genome)
    return _GENOME_TO_ENCODE.get(norm, norm)


# ---------------------------------------------------------------------------
# ENCODEAdapter
# ---------------------------------------------------------------------------

class ENCODEAdapter(SourceAdapter):
    """
    BioTrax adapter for the ENCODE portal REST API.

    Searches all assay types (eCLIP, ChIP-seq, ATAC-seq, DNase-seq, RNA-seq, ...).
    Fetches per-experiment full file objects via the /search/?type=File endpoint
    (avoids fetching the full experiment JSON for each result, which is faster).

    Publications: extracted from references[].identifiers in the full experiment record.
    Design note:  assay + biosample + target + lab + description.
    Download URLs: direct HTTPS from ENCODE portal (/files/<ACC>/@@download/).
    """

    name = "ENCODE"
    description = (
        "ENCODE portal REST API — all assays: eCLIP, ChIP-seq, ATAC-seq, "
        "DNase-seq, RNA-seq, Hi-C, and more. Human GRCh38 default."
    )
    supported_filters = _SUPPORTED_FILTERS
    capabilities = {
        "search",
        "list_files",
        "download",
        "doi_resolve",
        "design_note",
    }

    # ------------------------------------------------------------------
    # search()
    # ------------------------------------------------------------------

    def search(
        self,
        target: Optional[str] = None,
        assay: Optional[str] = None,
        biosample: Optional[str] = None,
        genome: Optional[str] = "GRCh38",
        organism: str = "Homo sapiens",
        filters: Optional[dict[str, Any]] = None,
        raw_query: Optional[str] = None,
        limit: int = 50,
    ) -> list[Dataset]:
        """
        Search ENCODE experiments.

        Maps common params to ENCODE API params:
          target    -> target.label
          assay     -> assay_title
          biosample -> biosample_ontology.term_name
          genome    -> assembly (on the file level — used here to pre-filter exps
                       that have files in this assembly)
          organism  -> replicates.library.biosample.donor.organism.scientific_name

        ENCODE-specific `filters` keys (see supported_filters):
          lab             : lab slug or title substring
          assay_title     : exact ENCODE assay_title (overrides `assay` param)
          biosample_ontology: exact term_name (overrides `biosample` param)
          assembly        : ENCODE assembly string (overrides genome param)
          status          : default "released"
          date_released   : ISO date string (>=)

        Parameters
        ----------
        raw_query : if provided, appended verbatim to the ENCODE query string
                    (e.g. "&lab.title=Gene+Yeo%2C+UCSD&files.output_type=peaks")

        Returns
        -------
        list[Dataset] — each Dataset has:
            publication_doi, pmid populated from experiment references
            design_note populated
            extra["encode_files"] = file count from the stub list
            ignored_filters populated for unrecognized keys
        """
        filters = filters or {}
        ignored = self._extract_ignored(filters, self.supported_filters)

        # Build ENCODE search params
        params: dict[str, Any] = {
            "type": "Experiment",
            "status": filters.get("status", "released"),
            "format": "json",
            "limit": min(limit, 200),  # ENCODE enforces max 200 per page
        }

        # Map common params
        if target:
            params["target.label"] = target
        # Normalize assay to ENCODE vocabulary; None means "don't filter by assay_title"
        enc_assay = _normalize_assay_title(assay)
        if enc_assay:
            params["assay_title"] = enc_assay
        if biosample:
            params["biosample_ontology.term_name"] = biosample
        if organism and organism != "Homo sapiens":
            # Map organism to ENCODE's scientific name field
            params["replicates.library.biosample.donor.organism.scientific_name"] = organism

        # Genome -> assembly filter
        enc_assembly = _encode_genome(genome)
        if enc_assembly:
            params["assembly"] = enc_assembly

        # ENCODE-specific filters (override common params where applicable)
        if "assay_title" in filters:
            params["assay_title"] = filters["assay_title"]
        if "biosample_ontology" in filters:
            params["biosample_ontology.term_name"] = filters["biosample_ontology"]
        if "assembly" in filters:
            params["assembly"] = filters["assembly"]
        if "lab" in filters:
            params["lab.title"] = filters["lab"]
        if "date_released" in filters:
            params[f"date_released!lte"] = filters["date_released"]

        # Append raw_query passthrough (strip leading '?' or '&')
        url = ENCODE_SEARCH
        if raw_query:
            raw_query = raw_query.lstrip("?&")
            url = f"{ENCODE_SEARCH}?{raw_query}"
            # params are added as additional query args by httpx
            # but for raw_query we want them merged — pass as extra string
            # We'll fetch via params dict + append raw string manually
            raw_url = f"{ENCODE_SEARCH}?{raw_query}&" + "&".join(
                f"{k}={v}" for k, v in params.items()
            )
            resp = self._client.get(raw_url)
        else:
            resp = self._client.get(url, params=params)

        # ENCODE returns 404 when no results match the query (not an error)
        if resp.status_code == 404:
            return []

        data = resp.json()
        experiments = data.get("@graph", [])
        total = data.get("total", len(experiments))

        datasets: list[Dataset] = []
        for exp in experiments[:limit]:
            acc = exp.get("accession", "")
            if not acc:
                continue

            target_lbl = _target_label(exp)
            biosample_name = _biosample_name(exp)
            assay_title = exp.get("assay_title") or assay

            # File count from stubs (full file objects need separate fetch)
            file_stubs = exp.get("files", [])
            n_files = len(file_stubs)

            # Genome from experiment-level assembly (may not be in stub — use param)
            exp_genome = normalize_genome(enc_assembly) if enc_assembly else normalize_genome(genome)

            # References — stubs only in search result; fetch full experiment for DOIs
            # We do NOT fetch per-experiment here (too slow for large result sets).
            # PMIDs/DOIs are populated lazily when user calls list_files() or get_dataset().
            # For search results, we extract what's in the stub.
            refs = exp.get("references", [])
            pmid, doi = _extract_pmid_doi(refs) if isinstance(refs, list) and refs and isinstance(refs[0], dict) else (None, None)

            design_note = _make_design_note(exp)

            ds = Dataset(
                source="ENCODE",
                dataset_id=acc,
                target=target_lbl,
                assay=assay_title,
                biosample=biosample_name,
                organism=organism,
                genome=exp_genome,
                n_files=n_files,
                publication_doi=doi,
                pmid=pmid,
                design_note=design_note,
                source_url=f"{ENCODE_BASE}/experiments/{acc}/",
                retrieved=date.today().isoformat(),
                extra={
                    "lab": (exp.get("lab") or {}).get("title") if isinstance(exp.get("lab"), dict) else exp.get("lab"),
                    "date_released": exp.get("date_released"),
                    "dbxrefs": exp.get("dbxrefs", []),
                    "status": exp.get("status"),
                    "encode_search_total": total,
                },
                ignored_filters=ignored,
            )
            datasets.append(ds)

        return datasets

    # ------------------------------------------------------------------
    # get_dataset() — fetch full experiment record (publications + all files)
    # ------------------------------------------------------------------

    def get_dataset(self, dataset_id: str) -> Dataset:
        """
        Fetch the full ENCODE experiment record for a single accession.

        Populates publication_doi / pmid from the embedded references objects
        (which contain identifiers like "doi:..." and "PMID:...").

        Parameters
        ----------
        dataset_id : ENCODE experiment accession (e.g. "ENCSR366YOG")

        Returns
        -------
        Dataset with all fields populated
        """
        url = f"{ENCODE_BASE}/experiments/{dataset_id}/?format=json"
        resp = self._client.get(url)
        exp = resp.json()

        acc = exp.get("accession", dataset_id)
        target_lbl = _target_label(exp)
        biosample_name = _biosample_name(exp)
        assay_title = exp.get("assay_title")

        # Extract assembly from files
        files = exp.get("files", [])
        assemblies = set()
        for f in files:
            if isinstance(f, dict):
                asm = f.get("assembly")
                if asm:
                    assemblies.add(asm)

        # Prefer GRCh38 if present
        chosen_assembly = "GRCh38" if "GRCh38" in assemblies else (assemblies.pop() if assemblies else None)
        exp_genome = normalize_genome(chosen_assembly) if chosen_assembly else "GRCh38"

        # Publications from full experiment references
        refs = exp.get("references", [])
        pmid, doi = _extract_pmid_doi([r for r in refs if isinstance(r, dict)])

        design_note = _make_design_note(exp)

        return Dataset(
            source="ENCODE",
            dataset_id=acc,
            target=target_lbl,
            assay=assay_title,
            biosample=biosample_name,
            organism="Homo sapiens",
            genome=exp_genome,
            n_files=len(files),
            publication_doi=doi,
            pmid=pmid,
            design_note=design_note,
            source_url=f"{ENCODE_BASE}/experiments/{acc}/",
            retrieved=date.today().isoformat(),
            extra={
                "lab": (exp.get("lab") or {}).get("title") if isinstance(exp.get("lab"), dict) else exp.get("lab"),
                "date_released": exp.get("date_released"),
                "dbxrefs": exp.get("dbxrefs", []),
                "status": exp.get("status"),
                "description": exp.get("description", ""),
                "assemblies": sorted(assemblies),
            },
            ignored_filters=[],
        )

    # ------------------------------------------------------------------
    # list_files()
    # ------------------------------------------------------------------

    def list_files(
        self,
        dataset_or_id: "Dataset | str",
        *,
        output_type: Optional[str] = None,
        file_format: Optional[str] = None,
        genome: Optional[str] = "GRCh38",
    ) -> list[TrackFile]:
        """
        List downloadable track/peak files for an ENCODE experiment.

        Uses /search/?type=File&dataset=/experiments/<ACC>/ to get full file
        objects WITHOUT needing to re-fetch the entire experiment record.

        Parameters
        ----------
        dataset_or_id : Dataset object or ENCODE experiment accession string
        output_type   : filter by output_type. Common values:
                          "peaks"                    — narrowPeak / bed peaks
                          "IDR thresholded peaks"    — IDR-merged peak calls
                          "signal"                   — bigWig signal tracks
                        Aliases accepted: "idr" -> "IDR thresholded peaks",
                                          "peak" -> "peaks"
                        If None: returns peaks + IDR peaks (default useful set).
        file_format   : filter by format ("bed", "bigBed", "bigWig", "narrowPeak")
                        If None: returns bed + bigBed + bigWig.
        genome        : filter by assembly (default "GRCh38")

        Returns
        -------
        list[TrackFile] with:
            url        = full HTTPS download URL (from href)
            md5        = md5sum from ENCODE metadata
            size       = file_size in bytes
            output_type, file_format, genome populated
        """
        acc = self._dataset_id(dataset_or_id)
        enc_assembly = _encode_genome(genome)

        # Resolve output_type alias
        enc_output_type = _normalize_output_type(output_type)

        # Build file search params
        params: dict[str, Any] = {
            "type": "File",
            "dataset": f"/experiments/{acc}/",
            "assembly": enc_assembly,
            "status": "released",
            "format": "json",
            "limit": 200,
        }

        # Output type filter
        if enc_output_type:
            params["output_type"] = enc_output_type
        # else: no filter — caller can filter the returned list

        # File format filter
        if file_format:
            params["file_format"] = file_format

        resp = self._client.get(ENCODE_SEARCH, params=params)
        # ENCODE returns 404 when no files match (bad accession or no-result query)
        if resp.status_code == 404:
            return []
        data = resp.json()
        file_objs = data.get("@graph", [])

        # If no output_type specified, default to peaks + IDR peaks only
        if not enc_output_type:
            file_objs = [
                f for f in file_objs
                if f.get("output_type") in DEFAULT_PEAK_OUTPUT_TYPES
            ]

        # If no file_format specified, filter to track-relevant formats
        if not file_format:
            file_objs = [
                f for f in file_objs
                if f.get("file_format") in TRACK_FORMATS
            ]

        # Build parent Dataset for back-reference (lightweight — from what we have)
        parent: Optional[Dataset] = None
        if isinstance(dataset_or_id, Dataset):
            parent = dataset_or_id
        else:
            # Build minimal parent from what we can infer
            parent = Dataset(
                source="ENCODE",
                dataset_id=acc,
                genome=normalize_genome(genome),
                source_url=f"{ENCODE_BASE}/experiments/{acc}/",
                retrieved=date.today().isoformat(),
            )

        track_files: list[TrackFile] = []
        for f in file_objs:
            file_acc = f.get("accession", "")
            if not file_acc:
                continue

            # Extract target from file object (the /search?type=File endpoint embeds it)
            # Fall back to parent Dataset if available
            file_target = f.get("target")
            if isinstance(file_target, dict):
                target_lbl: Optional[str] = file_target.get("label") or file_target.get("name")
            elif isinstance(file_target, str):
                target_lbl = file_target
            elif isinstance(dataset_or_id, Dataset):
                target_lbl = dataset_or_id.target
            else:
                target_lbl = None

            # Extract biosample from file object
            file_bs = f.get("biosample_ontology")
            if isinstance(file_bs, dict):
                biosample_name: Optional[str] = file_bs.get("term_name")
            elif isinstance(dataset_or_id, Dataset):
                biosample_name = dataset_or_id.biosample
            else:
                biosample_name = None

            # File genome
            file_asm = f.get("assembly") or enc_assembly
            file_genome = normalize_genome(file_asm)

            # Download URL (built from href field — md5sum not returned by file search,
            # available only via /files/<ACC>/?format=json individual fetch)
            dl_url = _file_download_url(f)

            tf = TrackFile(
                source="ENCODE",
                dataset_id=acc,
                file_id=file_acc,
                target=target_lbl,
                assay=f.get("assay_term_name"),  # per-file assay field in search results
                biosample=biosample_name,
                genome=file_genome,
                output_type=f.get("output_type"),
                file_format=f.get("file_format"),
                url=dl_url,
                size=f.get("file_size"),
                md5=f.get("md5sum"),  # None from search — use fetch_file_md5() if needed
                parent=parent,
            )
            track_files.append(tf)

        return track_files

    # ------------------------------------------------------------------
    # fetch_file_md5() — resolve md5 for a single file (individual record fetch)
    # ------------------------------------------------------------------

    def fetch_file_md5(self, file_accession: str) -> Optional[str]:
        """
        Fetch the md5sum for a single ENCODE file accession.

        The /search/?type=File endpoint does NOT return md5sum in its graph results.
        This method fetches the individual file record to retrieve it.

        Parameters
        ----------
        file_accession : ENCODE file accession (e.g. "ENCFF786UOW")

        Returns
        -------
        str | None — hex md5 string, or None if not available
        """
        url = f"{ENCODE_BASE}/files/{file_accession}/?format=json"
        try:
            resp = self._client.get(url)
            return resp.json().get("md5sum")
        except Exception:
            return None
