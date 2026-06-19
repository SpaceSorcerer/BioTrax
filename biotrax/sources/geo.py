"""
biotrax/sources/geo.py — GEO adapter via NCBI Entrez.

Queries the Gene Expression Omnibus (GEO) database using NCBI Entrez
(esearch / esummary / efetch) for series-level metadata and supplementary
track files.

Heaviest provenance burden of all adapters:
  - Pulls title, summary, overall_design from the SOFT header
  - Enumerates per-GSM supplementary files from the series filelist.txt
  - Filters to track-like formats (BED, BW/BigWig, narrowPeak, bedGraph, bedpe)
  - Resolves series PubMed ID(s) → DOI via Entrez pubmed esummary
  - Populates design_note richly (≤2 sentences from summary + overall_design)

Supported filters (documented in supported_filters):
  "gpl_platform"          : GPL platform accession (e.g. "GPL18573")
  "study_type"            : GDS type keyword (e.g. "Expression profiling")
  "author"                : Author name (added to Entrez query as free text)
  "supplementary_file_type": File-type token to require (e.g. "BW", "BED")
  "gse"                   : Exact GSE accession (overrides other search)
  "min_samples"           : Minimum number of samples (int, post-filter)
  "max_samples"           : Maximum number of samples (int, post-filter)
  "date_from"             : NCBI PDAT filter, e.g. "2020/01/01" (mindate)
  "date_to"               : NCBI PDAT filter (maxdate)

Filter transparency: any unrecognized key → recorded in Dataset.ignored_filters.

URL construction for supplementary files
-----------------------------------------
Series-level FTP base (from esummary ftplink):
  ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSExxxnnn/GSExxxxx/

HTTPS mirror:
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSExxxnnn/GSExxxxx/

File-list manifest (ALWAYS fetched):
  <https_base>/suppl/filelist.txt

Individual supplement files live at the sample (GSM) level:
  https://ftp.ncbi.nlm.nih.gov/geo/samples/GSMxxxnnn/GSMxxxxx/suppl/<filename>

Where <prefix>nnn = first (len-3) chars of GSM accession + "nnn".
e.g. GSM2071742 → GSM2071nnn.

SOFT header (overall_design)
-----------------------------
Streamed from:
  <https_base>/soft/GSExxxxx_family.soft.gz
Only the first ~64 KB of decompressed text is read to extract the
!Series_summary and !Series_overall_design lines efficiently.
"""

from __future__ import annotations

import gzip
import io
import re
import time
from typing import Any, Optional
from datetime import date

from biotrax.core import (
    BioTraxHTTPClient,
    Dataset,
    TrackFile,
    SeqRun,
    normalize_genome,
)
from biotrax.sources.base import SourceAdapter

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

ENTREZ_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GEO_FTP_HTTPS = "https://ftp.ncbi.nlm.nih.gov/geo"
GEO_SERIES_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}"

# File types we treat as track/peak files (lower-cased for matching)
TRACK_FORMATS: set[str] = {
    "bed", "bed.gz", "bw", "bigwig", "bigwig.gz", "narrowpeak", "narrowpeak.gz",
    "broadpeak", "broadpeak.gz", "bedgraph", "bedgraph.gz", "bedpe", "bedpe.gz",
    "bb", "bigbed", "bigbed.gz",
}

# Mapping from filelist.txt Type column token to canonical file_format
_TYPE_TO_FORMAT: dict[str, str] = {
    "BED": "bed",
    "BW": "bigWig",
    "BIGWIG": "bigWig",
    "NARROWPEAK": "narrowPeak",
    "BROADPEAK": "broadPeak",
    "BEDGRAPH": "bedGraph",
    "BEDPE": "bedpe",
    "BB": "bigBed",
    "BIGBED": "bigBed",
}

# Infer file_format from filename extension when Type column doesn't cover it
_EXT_TO_FORMAT: dict[str, str] = {
    ".bed": "bed",
    ".bed.gz": "bed",
    ".bw": "bigWig",
    ".bigwig": "bigWig",
    ".bigwig.gz": "bigWig",
    ".narrowpeak": "narrowPeak",
    ".narrowpeak.gz": "narrowPeak",
    ".broadpeak": "broadPeak",
    ".broadpeak.gz": "broadPeak",
    ".bedgraph": "bedGraph",
    ".bedgraph.gz": "bedGraph",
    ".bedpe": "bedpe",
    ".bedpe.gz": "bedpe",
    ".bb": "bigBed",
    ".bigbed": "bigBed",
    ".bigbed.gz": "bigBed",
}

SOFT_SCAN_BYTES = 65536   # decompress up to 64 KB to find Series_ header lines
SOFT_MAX_READ   = 131072  # fetch up to 128 KB of compressed data for the SOFT scan

# Minimum inter-request gap for Entrez (NCBI policy: ≤3 req/s without API key)
ENTREZ_DELAY = 0.34  # seconds


# ---------------------------------------------------------------------------
# GEO Adapter
# ---------------------------------------------------------------------------

class GEOAdapter(SourceAdapter):
    """
    GEO adapter: search via NCBI Entrez (GDS database), list supplementary
    track files from the FTP HTTPS mirror, resolve PMID→DOI, and populate
    design_note from the series SOFT header.

    Parameters
    ----------
    client : BioTraxHTTPClient | None
        Shared HTTP client. If None, creates its own.
    entrez_api_key : str | None
        NCBI API key (optional). Raises request cap to 10/s when provided.
        Pass via environment variable NCBI_API_KEY or constructor arg.
    """

    name = "GEO"
    description = (
        "NCBI Gene Expression Omnibus - supplementary track/peak files "
        "(BED, BigWig, narrowPeak) with rich experiment provenance, "
        "PMID-to-DOI resolution, and design notes from series SOFT headers."
    )
    supported_filters: list[str] = [
        "gpl_platform",
        "study_type",
        "author",
        "supplementary_file_type",
        "gse",
        "min_samples",
        "max_samples",
        "date_from",
        "date_to",
    ]
    capabilities: set[str] = {
        "search",
        "list_files",
        "download",
        "doi_resolve",
        "design_note",
    }

    def __init__(
        self,
        client: Optional[BioTraxHTTPClient] = None,
        entrez_api_key: Optional[str] = None,
    ):
        super().__init__(client)
        self._api_key = entrez_api_key
        self._last_request: float = 0.0

    # ------------------------------------------------------------------
    # Public interface
    # ------------------------------------------------------------------

    def search(
        self,
        target: Optional[str] = None,
        assay: Optional[str] = None,
        biosample: Optional[str] = None,
        genome: Optional[str] = None,
        organism: str = "Homo sapiens",
        filters: Optional[dict[str, Any]] = None,
        raw_query: Optional[str] = None,
        limit: int = 50,
    ) -> list[Dataset]:
        """
        Search GEO for series datasets.

        Builds an Entrez GDS query from the common params plus supported
        filters. If `raw_query` is provided, it overrides the constructed
        query entirely (power-user passthrough to Entrez query syntax).

        Returns
        -------
        list[Dataset]
            Each Dataset has .ignored_filters set for any unrecognized keys.
        """
        filters = filters or {}
        ignored = self._extract_ignored(filters, self.supported_filters)

        # If caller supplied an exact GSE accession, use direct fetch
        if "gse" in filters:
            gse_id = filters["gse"].strip().upper()
            ds = self._fetch_series(gse_id, ignored_filters=ignored)
            return [ds] if ds is not None else []

        # Build Entrez query
        if raw_query:
            term = raw_query
        else:
            term = self._build_term(
                target=target,
                assay=assay,
                biosample=biosample,
                organism=organism,
                filters=filters,
            )

        # esearch → UIDs
        uids = self._esearch(term, retmax=min(limit * 2, 200))

        # esummary per batch
        datasets: list[Dataset] = []
        for batch_start in range(0, len(uids), 20):
            batch = uids[batch_start: batch_start + 20]
            summaries = self._esummary_batch(batch)
            for uid, entry in summaries.items():
                # Only GSE-level (not GSM, GDS, GPL)
                if entry.get("entrytype", "").upper() != "GSE":
                    continue

                # Post-filter: genome isn't indexed in GEO Entrez, so we can
                # only apply supplementary file type filtering here
                suppfile_raw = entry.get("suppfile", "") or ""
                supp_types = {t.strip().upper() for t in suppfile_raw.split(",")}

                if "supplementary_file_type" in filters:
                    want = filters["supplementary_file_type"].upper()
                    if want not in supp_types:
                        continue

                if "min_samples" in filters:
                    if int(entry.get("n_samples", 0)) < int(filters["min_samples"]):
                        continue
                if "max_samples" in filters:
                    if int(entry.get("n_samples", 0)) > int(filters["max_samples"]):
                        continue

                ds = self._entry_to_dataset(entry, ignored_filters=ignored)
                datasets.append(ds)
                if len(datasets) >= limit:
                    break

            if len(datasets) >= limit:
                break

        return datasets[:limit]

    def list_files(
        self,
        dataset_or_id: "Dataset | str",
        *,
        output_type: Optional[str] = None,
        file_format: Optional[str] = None,
        genome: Optional[str] = None,
    ) -> list[TrackFile]:
        """
        List supplementary track files for a GEO series.

        Fetches the series filelist.txt, filters to track-like formats
        (BED, BigWig, narrowPeak, bedGraph, etc.), and constructs
        per-GSM HTTPS download URLs.

        Also enriches the parent Dataset with overall_design (from the
        SOFT header) and a resolved DOI when not already present — so
        that callers who call list_files() without a prior search() still
        get full provenance.

        Parameters
        ----------
        dataset_or_id : Dataset or GSE accession string (e.g. "GSE78509")
        output_type   : optional filter (e.g. "peaks", "signal") — compared
                        against filename tokens; imprecise for GEO but applied
                        as a case-insensitive substring match on the filename.
        file_format   : optional format filter (e.g. "bigWig", "bed")
        genome        : optional genome filter — compared against genome
                        token embedded in filenames (e.g. "_hg38.", "_mm10.")

        Returns
        -------
        list[TrackFile]
        """
        gse_id = self._dataset_id(dataset_or_id).strip().upper()

        # Fetch or re-fetch the Dataset for provenance
        if isinstance(dataset_or_id, Dataset):
            ds = dataset_or_id
        else:
            ds = self._fetch_series(gse_id, ignored_filters=[])
            if ds is None:
                return []

        # Enrich dataset: SOFT header for overall_design + DOI resolution
        if not ds.design_note:
            ds.design_note = self._get_design_note(gse_id, ds)
        if not ds.publication_doi and ds.pmid:
            ds.publication_doi = self._resolve_doi(ds.pmid)

        # Fetch filelist.txt
        https_base = self._ftp_to_https(ds.extra.get("ftplink", ""))
        if not https_base:
            return []

        filelist_url = https_base.rstrip("/") + "/suppl/filelist.txt"
        raw = self._get_text(filelist_url)
        if not raw:
            return []

        files = self._parse_filelist(raw)

        # Filter to track-like formats
        track_files: list[TrackFile] = []
        genome_norm = normalize_genome(genome) if genome else None

        for fname, size_bytes, ftype in files:
            fmt = self._resolve_format(fname, ftype)
            if fmt is None:
                continue  # not a track-like file

            # Optional filters
            if file_format and fmt.lower() != file_format.lower():
                continue

            # Genome filter: look for _hg38. / _GRCh38. / _mm10. etc. in filename
            if genome_norm:
                file_genome = self._infer_genome_from_name(fname)
                if file_genome and file_genome != genome_norm:
                    continue

            # Output type filter: approximate substring match on filename
            if output_type and output_type.lower() not in fname.lower():
                continue

            # Extract GSM accession from filename prefix
            gsm = self._extract_gsm(fname)
            if not gsm:
                continue

            url = self._build_gsm_url(gsm, fname)
            # Infer output_type from filename
            otype = self._infer_output_type(fname, fmt)
            # Infer genome from filename
            file_genome = self._infer_genome_from_name(fname)

            tf = TrackFile(
                source="GEO",
                dataset_id=gse_id,
                file_id=fname,
                target=ds.target,
                assay=ds.assay,
                biosample=ds.biosample,
                genome=file_genome or ds.genome,
                output_type=otype,
                file_format=fmt,
                url=url,
                size=size_bytes if size_bytes else None,
                md5=None,  # GEO filelist.txt does not provide md5
                parent=ds,
            )
            track_files.append(tf)

        return track_files

    def list_runs(self, dataset_or_id: "Dataset | str") -> list[SeqRun]:
        raise NotImplementedError(
            "GEO adapter does not implement list_runs(). "
            "Use the SRA-ENA adapter to pull sequencing runs by GSE/GSM accession."
        )

    # ------------------------------------------------------------------
    # Direct dataset fetch by accession
    # ------------------------------------------------------------------

    def _fetch_series(
        self,
        gse_id: str,
        *,
        ignored_filters: list[str],
    ) -> Optional[Dataset]:
        """Fetch a single GSE by accession via esearch + esummary."""
        # esearch for the accession
        uid_list = self._esearch(f"{gse_id}[Accession] AND gse[Entry Type]", retmax=5)
        if not uid_list:
            # Fallback: numeric UID = "200" + GSE number
            gse_num = re.sub(r"[^0-9]", "", gse_id)
            uid_list = [f"200{gse_num}"]

        summaries = self._esummary_batch(uid_list[:3])
        for uid, entry in summaries.items():
            if entry.get("accession", "").upper() == gse_id:
                return self._entry_to_dataset(entry, ignored_filters=ignored_filters)
            if entry.get("entrytype", "").upper() == "GSE":
                return self._entry_to_dataset(entry, ignored_filters=ignored_filters)
        return None

    # ------------------------------------------------------------------
    # Entrez helpers
    # ------------------------------------------------------------------

    def _esearch(self, term: str, retmax: int = 50) -> list[str]:
        """Run Entrez esearch on the GDS database, return list of UIDs."""
        self._rate_limit()
        params: dict[str, Any] = {
            "db": "gds",
            "term": term,
            "retmode": "json",
            "retmax": retmax,
        }
        if self._api_key:
            params["api_key"] = self._api_key

        try:
            resp = self._client.get(f"{ENTREZ_BASE}/esearch.fcgi", params=params)
            data = resp.json()
            return data.get("esearchresult", {}).get("idlist", [])
        except Exception:
            return []

    def _esummary_batch(self, uids: list[str]) -> dict[str, dict]:
        """
        Fetch esummary for a batch of UIDs (GDS database).
        Returns {uid: entry_dict}.
        """
        if not uids:
            return {}
        self._rate_limit()
        params: dict[str, Any] = {
            "db": "gds",
            "id": ",".join(uids),
            "retmode": "json",
        }
        if self._api_key:
            params["api_key"] = self._api_key

        try:
            resp = self._client.get(f"{ENTREZ_BASE}/esummary.fcgi", params=params)
            result = resp.json().get("result", {})
            # result has "uids" key + one entry per uid
            return {uid: result[uid] for uid in uids if uid in result}
        except Exception:
            return {}

    def _esummary_pubmed(self, pmid: str) -> dict:
        """Fetch a single PubMed esummary entry for DOI resolution."""
        self._rate_limit()
        params: dict[str, Any] = {
            "db": "pubmed",
            "id": pmid,
            "retmode": "json",
        }
        if self._api_key:
            params["api_key"] = self._api_key

        try:
            resp = self._client.get(f"{ENTREZ_BASE}/esummary.fcgi", params=params)
            return resp.json().get("result", {}).get(pmid, {})
        except Exception:
            return {}

    def _resolve_doi(self, pmid: str) -> Optional[str]:
        """Resolve a PubMed ID to a DOI via Entrez pubmed esummary articleids."""
        entry = self._esummary_pubmed(pmid)
        for aid in entry.get("articleids", []):
            if aid.get("idtype") == "doi":
                return aid.get("value") or None
        return None

    def _rate_limit(self) -> None:
        """Enforce minimum inter-request gap (NCBI policy: ≤3/s without API key)."""
        now = time.monotonic()
        wait = ENTREZ_DELAY - (now - self._last_request)
        if wait > 0:
            time.sleep(wait)
        self._last_request = time.monotonic()

    # ------------------------------------------------------------------
    # Query builder
    # ------------------------------------------------------------------

    def _build_term(
        self,
        target: Optional[str],
        assay: Optional[str],
        biosample: Optional[str],
        organism: str,
        filters: dict[str, Any],
    ) -> str:
        """
        Construct an Entrez GDS query string from common params + supported filters.

        GEO does not have structured fields for all concepts, so we use free-text
        AND combinations. The [Organism] field is well-indexed; others are full-text.
        """
        parts: list[str] = []

        if target:
            parts.append(target)
        if assay:
            parts.append(assay)
        if biosample:
            parts.append(biosample)

        # Organism — use indexed field
        if organism:
            parts.append(f'"{organism}"[Organism]')

        # Supported filter keys
        if "author" in filters:
            parts.append(f'"{filters["author"]}"[Author]')
        if "gpl_platform" in filters:
            parts.append(f'{filters["gpl_platform"]}[Platform]')
        if "study_type" in filters:
            parts.append(f'"{filters["study_type"]}"')
        if "supplementary_file_type" in filters:
            # GEO does not index suppl types in Entrez; we add it as free text
            # but rely on post-filter in search() for reliable filtering
            parts.append(filters["supplementary_file_type"])

        # Always restrict to Series level for cleaner results
        parts.append("gse[Entry Type]")

        # Date range
        date_params: dict[str, str] = {}
        if "date_from" in filters:
            date_params["mindate"] = filters["date_from"]
        if "date_to" in filters:
            date_params["maxdate"] = filters["date_to"]
        # Date params are appended to the Entrez URL separately, but we encode
        # them into the term as a datetype filter (PDAT)
        if "date_from" in filters or "date_to" in filters:
            min_d = filters.get("date_from", "1990/01/01")
            max_d = filters.get("date_to", date.today().isoformat().replace("-", "/"))
            parts.append(f"{min_d}:{max_d}[PDAT]")

        return " AND ".join(parts) if parts else "gse[Entry Type]"

    # ------------------------------------------------------------------
    # Data model construction
    # ------------------------------------------------------------------

    def _entry_to_dataset(
        self,
        entry: dict,
        *,
        ignored_filters: list[str],
    ) -> Dataset:
        """Convert an Entrez GDS esummary entry dict into a Dataset."""
        gse_id = entry.get("accession", "")
        title = entry.get("title", "") or ""
        summary_raw = entry.get("summary", "") or ""
        taxon = entry.get("taxon", "") or ""
        suppfile = entry.get("suppfile", "") or ""
        ftplink = entry.get("ftplink", "") or ""
        pubmedids = entry.get("pubmedids") or []
        n_samples = entry.get("n_samples", 0) or 0
        gse_type = entry.get("gdstype", "") or ""

        # PubMed / DOI
        pmid: Optional[str] = pubmedids[0] if pubmedids else None
        doi: Optional[str] = None
        if pmid:
            doi = self._resolve_doi(pmid)

        # design_note: keep short — just a placeholder here; list_files() enriches
        # it with SOFT header content if called subsequently.
        design_note = self._quick_design_note(summary_raw, gse_type, n_samples)

        # Infer assay from gdstype / title
        assay = self._infer_assay(gse_type, title)

        # Organism normalization
        organism = taxon.split(";")[0].strip() if taxon else "Homo sapiens"

        return Dataset(
            source="GEO",
            dataset_id=gse_id,
            target=None,        # GEO series don't have a clean indexed target
            assay=assay,
            biosample=None,     # Populated from sample characteristics if needed
            organism=organism,
            genome=None,        # Genome inferred per-file from supplementary names
            n_files=0,          # Will be set by list_files()
            publication_doi=doi,
            pmid=pmid,
            design_note=design_note,
            source_url=GEO_SERIES_URL.format(acc=gse_id) if gse_id else None,
            extra={
                "title": title,
                "suppfile_types": suppfile,
                "ftplink": ftplink,
                "n_samples": n_samples,
                "gdstype": gse_type,
                "all_pubmedids": pubmedids,
            },
            ignored_filters=list(ignored_filters),
        )

    # ------------------------------------------------------------------
    # Provenance: SOFT header for overall_design
    # ------------------------------------------------------------------

    def _get_design_note(self, gse_id: str, ds: Dataset) -> Optional[str]:
        """
        Stream the gzipped SOFT file header, extract !Series_summary and
        !Series_overall_design, then distill into ≤2 sentences.

        Falls back to the truncated summary from esummary if SOFT is unavailable.
        """
        ftplink = ds.extra.get("ftplink", "") or ""
        https_base = self._ftp_to_https(ftplink)
        if not https_base:
            return self._quick_design_note(
                ds.extra.get("title", ""), ds.extra.get("gdstype", ""), 0
            )

        soft_url = (
            https_base.rstrip("/") + f"/soft/{gse_id}_family.soft.gz"
        )
        summary_text: Optional[str] = None
        overall_design: Optional[str] = None

        try:
            resp = self._client.get(soft_url)
            # Read only the first SOFT_MAX_READ bytes of compressed data
            compressed = resp.content[:SOFT_MAX_READ]
            buf = io.BytesIO(compressed)
            with gzip.open(buf) as gz:
                raw_text = gz.read(SOFT_SCAN_BYTES).decode("utf-8", errors="replace")
            for line in raw_text.split("\n"):
                ls = line.strip()
                if ls.startswith("!Series_summary ="):
                    summary_text = ls.split("=", 1)[1].strip()
                elif ls.startswith("!Series_overall_design ="):
                    overall_design = ls.split("=", 1)[1].strip()
                # Stop once we hit the first ^SAMPLE or ^PLATFORM block
                if ls.startswith("^SAMPLE") or ls.startswith("^PLATFORM"):
                    break
        except Exception:
            pass

        return self._distill_design_note(summary_text, overall_design)

    def _get_overall_design(self, gse_id: str, ftplink: str) -> Optional[str]:
        """
        Public-facing convenience: fetch only !Series_overall_design from SOFT.
        Returns the raw text or None.
        """
        https_base = self._ftp_to_https(ftplink)
        if not https_base:
            return None
        soft_url = https_base.rstrip("/") + f"/soft/{gse_id}_family.soft.gz"
        try:
            resp = self._client.get(soft_url)
            compressed = resp.content[:SOFT_MAX_READ]
            buf = io.BytesIO(compressed)
            with gzip.open(buf) as gz:
                raw_text = gz.read(SOFT_SCAN_BYTES).decode("utf-8", errors="replace")
            for line in raw_text.split("\n"):
                ls = line.strip()
                if ls.startswith("!Series_overall_design ="):
                    return ls.split("=", 1)[1].strip()
        except Exception:
            return None
        return None

    # ------------------------------------------------------------------
    # filelist.txt parsing
    # ------------------------------------------------------------------

    def _parse_filelist(
        self, raw: str
    ) -> list[tuple[str, Optional[int], str]]:
        """
        Parse the filelist.txt format returned by NCBI GEO.

        Format (tab-separated):
            #Archive/File  Name  Time  Size  Type
            Archive        GSExxxxxx_RAW.tar  ...  TAR
            File           GSMxxxxxxx_....bw  ...  BW

        Returns list of (filename, size_bytes, type_token) for File entries only.
        """
        results = []
        for line in raw.split("\n"):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 5:
                continue
            row_type = cols[0].strip()
            if row_type != "File":
                continue
            fname = cols[1].strip()
            try:
                size_bytes: Optional[int] = int(cols[3].strip())
            except (ValueError, IndexError):
                size_bytes = None
            ftype = cols[4].strip().upper() if len(cols) >= 5 else ""
            results.append((fname, size_bytes, ftype))
        return results

    # ------------------------------------------------------------------
    # URL construction
    # ------------------------------------------------------------------

    @staticmethod
    def _build_gsm_url(gsm_acc: str, filename: str) -> str:
        """
        Construct the HTTPS download URL for a per-GSM supplementary file.

        URL pattern:
            https://ftp.ncbi.nlm.nih.gov/geo/samples/<prefix>nnn/<gsm>/suppl/<filename>

        Where <prefix>nnn = first (len-3) characters of gsm_acc + "nnn".
        e.g. GSM2071742 → GSM2071nnn
        """
        prefix = gsm_acc[:-3] + "nnn"
        return f"{GEO_FTP_HTTPS}/samples/{prefix}/{gsm_acc}/suppl/{filename}"

    @staticmethod
    def _ftp_to_https(ftplink: str) -> str:
        """
        Convert a GEO FTP link to the equivalent HTTPS FTP mirror URL.

        e.g. ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78509/
             -> https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78509/

        GEO_FTP_HTTPS = "https://ftp.ncbi.nlm.nih.gov/geo", so we only
        replace the host prefix (ftp://ftp.ncbi.nlm.nih.gov) with the
        HTTPS host (https://ftp.ncbi.nlm.nih.gov), NOT GEO_FTP_HTTPS,
        to avoid doubling the /geo/ path component.
        """
        if not ftplink:
            return ""
        return ftplink.replace("ftp://ftp.ncbi.nlm.nih.gov", "https://ftp.ncbi.nlm.nih.gov")

    # ------------------------------------------------------------------
    # Format / genome inference
    # ------------------------------------------------------------------

    @staticmethod
    def _resolve_format(filename: str, ftype_token: str) -> Optional[str]:
        """
        Determine the canonical file_format for a supplementary file.
        Returns None if the file is NOT a track-like format.

        Priority:
        1. Type token from filelist.txt (e.g. "BW" → "bigWig")
        2. Filename extension matching (e.g. ".bw" → "bigWig")
        """
        mapped = _TYPE_TO_FORMAT.get(ftype_token.upper())
        if mapped:
            return mapped

        fname_lower = filename.lower()
        # Check compound extensions first (longest match)
        for ext, fmt in sorted(_EXT_TO_FORMAT.items(), key=lambda x: -len(x[0])):
            if fname_lower.endswith(ext):
                return fmt

        return None  # not a track file

    @staticmethod
    def _infer_genome_from_name(filename: str) -> Optional[str]:
        """
        Infer genome assembly from tokens in the filename.
        Returns a normalized assembly string or None.

        Looks for _hg38., _hg19., _mm10., _GRCh38. etc. (case-insensitive).
        """
        fname_lower = filename.lower()
        _GENOME_TOKENS: list[tuple[str, str]] = [
            ("hg38", "GRCh38"),
            ("grch38", "GRCh38"),
            ("hg19", "GRCh37"),
            ("grch37", "GRCh37"),
            ("hg18", "NCBI36"),
            ("mm10", "GRCm38"),
            ("grcm38", "GRCm38"),
            ("mm39", "GRCm39"),
            ("grcm39", "GRCm39"),
            ("mm9", "NCBI37"),
            ("dm3", "dm3"),
            ("dm6", "dm6"),
        ]
        for token, canonical in _GENOME_TOKENS:
            # Match token surrounded by non-alphanumeric chars or at string boundaries
            if re.search(rf"(?<![a-z0-9]){re.escape(token)}(?![a-z0-9])", fname_lower):
                return canonical
        return None

    @staticmethod
    def _extract_gsm(filename: str) -> Optional[str]:
        """
        Extract the GSM accession from a supplementary file name.
        GEO convention: filename starts with "GSMxxxxxxx_".
        Returns the GSM accession string or None.
        """
        m = re.match(r"^(GSM\d+)_", filename, re.IGNORECASE)
        return m.group(1).upper() if m else None

    @staticmethod
    def _infer_output_type(filename: str, fmt: str) -> str:
        """
        Infer a coarse output_type from the filename and format.

        This is approximate for GEO (no structured output_type field).
        Returns one of: "peaks", "signal", "reads", "other".
        """
        fname_lower = filename.lower()
        if any(tok in fname_lower for tok in ("peak", "narrowpeak", "broadpeak", "idr", "cluster")):
            return "peaks"
        if any(tok in fname_lower for tok in (".bw", "bigwig", "signal", "coverage", "density", "rpm")):
            return "signal"
        if fmt in ("bigWig", "bedGraph"):
            return "signal"
        if fmt in ("narrowPeak", "broadPeak"):
            return "peaks"
        return "other"

    # ------------------------------------------------------------------
    # design_note helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _quick_design_note(
        summary: str, gse_type: str, n_samples: int
    ) -> Optional[str]:
        """
        Construct a brief design_note from the esummary-provided summary text.
        Truncates the summary to ≤1 sentence and appends the type/sample count.
        """
        if not summary:
            return None
        # Take first sentence (up to the first period + space)
        m = re.search(r"\.(\s|$)", summary)
        first_sentence = summary[: m.start() + 1].strip() if m else summary[:250].strip()
        tail_parts = []
        if gse_type:
            tail_parts.append(gse_type)
        if n_samples:
            tail_parts.append(f"{n_samples} samples")
        tail = " | ".join(tail_parts)
        return f"{first_sentence} [{tail}]" if tail else first_sentence

    @staticmethod
    def _distill_design_note(
        summary: Optional[str], overall_design: Optional[str]
    ) -> Optional[str]:
        """
        Distill a ≤2-sentence design_note from SOFT header fields.

        Uses the first sentence of overall_design (most informative for what
        was done) and, if short, appends the first sentence of summary.
        Falls back to summary alone if no overall_design found.
        """
        def first_sentence(text: str) -> str:
            text = text.strip()
            # Fix encoding artefacts from Latin-1 in SOFT files
            text = text.encode("latin-1", errors="replace").decode("utf-8", errors="replace")
            text = re.sub(r"\s+", " ", text)
            m = re.search(r"\.(\s|$)", text)
            return text[: m.start() + 1].strip() if m else text[:300].strip()

        parts: list[str] = []
        if overall_design and overall_design.lower() not in (
            "refer to individual series", ""
        ):
            parts.append(first_sentence(overall_design))
        if summary and len(" ".join(parts)) < 200:
            fs = first_sentence(summary)
            if fs not in parts:
                parts.append(fs)

        note = " ".join(parts[:2])
        return note if note else None

    @staticmethod
    def _infer_assay(gse_type: str, title: str) -> Optional[str]:
        """
        Coarse assay inference from GEO's gdstype field and series title.
        Returns a standardized assay string or None.
        """
        combined = f"{gse_type} {title}".lower()
        if "eclip" in combined or "enhanced clip" in combined:
            return "eCLIP"
        if "clip" in combined:
            return "CLIP-seq"
        if "chip" in combined:
            return "ChIP-seq"
        if "atac" in combined:
            return "ATAC-seq"
        if "rna-seq" in combined or "expression profiling" in combined:
            return "RNA-seq"
        if "ribosome profiling" in combined or "ribo-seq" in combined:
            return "Ribo-seq"
        if "cut&run" in combined or "cut and run" in combined:
            return "CUT&RUN"
        if "cut&tag" in combined:
            return "CUT&TAG"
        if "bisulfite" in combined or "wgbs" in combined:
            return "WGBS"
        return None

    # ------------------------------------------------------------------
    # HTTP helper
    # ------------------------------------------------------------------

    def _get_text(self, url: str) -> Optional[str]:
        """GET a URL and return the response text, or None on failure."""
        try:
            resp = self._client.get(url, headers={"Accept": "text/plain, text/html, */*"})
            return resp.text
        except Exception:
            return None
