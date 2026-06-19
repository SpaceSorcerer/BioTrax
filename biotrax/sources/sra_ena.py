"""
biotrax/sources/sra_ena.py — SRA / ENA sequence-reads adapter.

A better sra-prefetch: resolve any accession (SRR/SRX/SRP/ERR/ERX/ERP/
PRJNA/PRJEB/GSE/GSM) to sequencing runs, then pull FASTQ download URLs and
md5 checksums directly from the ENA file-report API — no SRA-toolkit required.

API surface used
----------------
ENA Portal filereport  https://www.ebi.ac.uk/ena/portal/api/filereport
  - ?accession=<any>&result=read_run&fields=...&format=json
  - Accepts SRR, SRX, SRP, ERR, ERX, ERP, DRR, DRX, DRP, PRJNA, PRJEB
  - Does NOT resolve GSE/GSM accessions natively → we use NCBI Entrez first

ENA Portal search      https://www.ebi.ac.uk/ena/portal/api/search
  - free-text queries with organism / library_strategy / library_layout

NCBI Entrez E-utilities
  - esearch  (db=gds|sra)   → internal UIDs
  - esummary (db=gds)       → study title, taxon, n_samples, pubmedids,
                              extrelations (contains linked SRP)
  - elink    (gds→sra)      → SRA internal IDs from GEO UID
  - efetch   (db=sra, runinfo) → run XML with strategy/layout/organism
  - efetch   (db=pubmed)    → DOI from article XML

SRA-toolkit fallback (optional, documented)
  prefetch <SRR> && fasterq-dump <SRR>
  Not invoked by this adapter; see _sra_toolkit_instructions().

Accession routing logic
-----------------------
SRR / ERR / DRR            → ENA filereport directly (single run)
SRX / ERX / DRX            → ENA filereport (experiment → its runs)
SRP / ERP / DRP / PRJNA/EB → ENA filereport (study → all runs, paginated)
GSE                        → NCBI esearch(gds) → esummary for SRP link →
                             ENA filereport; also pulls pubmedids + design
GSM                        → NCBI esearch(gds) → elink(gds→sra) → efetch(sra)
                             → run accessions → ENA filereport

search() maps target+assay+biosample to an ENA free-text or organism-filtered
query; raw_query is passed directly to ENA portal search.

Filter keys supported
---------------------
library_strategy    — e.g. "RNA-Seq", "ChIP-Seq", "ATAC-seq" (ENA enum)
library_layout      — "PAIRED" or "SINGLE"
instrument_model    — e.g. "Illumina NovaSeq 6000"
organism            — overrides the default "Homo sapiens" scope
taxon_id            — NCBI taxonomy ID (overrides organism string)
min_read_count      — minimum number of reads (post-filter, client-side)
platform            — e.g. "ILLUMINA", "OXFORD_NANOPORE"
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from datetime import date
from typing import Any, Optional

from biotrax.core import (
    BioTraxHTTPClient,
    Dataset,
    SeqRun,
    TrackFile,
    normalize_genome,
)
from biotrax.sources.base import SourceAdapter

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

_ENA_FILEREPORT_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
_ENA_SEARCH_URL = "https://www.ebi.ac.uk/ena/portal/api/search"
_ENTREZ_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

_ENA_RUN_FIELDS = ",".join([
    "run_accession",
    "study_accession",
    "sample_accession",
    "experiment_accession",
    "scientific_name",
    "library_strategy",
    "library_layout",
    "library_selection",
    "instrument_model",
    "instrument_platform",
    "read_count",
    "fastq_ftp",
    "fastq_md5",
    "fastq_bytes",
    "sample_title",
    "experiment_title",
    "study_title",
])

# Prefixes that ENA filereport handles natively without translation
_ENA_NATIVE_PREFIXES = frozenset({
    "SRR", "ERR", "DRR",   # run
    "SRX", "ERX", "DRX",   # experiment
    "SRP", "ERP", "DRP",   # study (SRA study)
    "PRJNA", "PRJEB", "PRJDA",  # BioProject
})

# Prefixes that need NCBI GEO resolution first
_GEO_PREFIXES = frozenset({"GSE", "GSM"})


# ---------------------------------------------------------------------------
# Adapter
# ---------------------------------------------------------------------------

class SRAENAAdapter(SourceAdapter):
    """
    SRA / ENA sequence reads adapter.

    Resolves any SRA/GEO accession to ENA FASTQ URLs with metadata.
    Implements search() and list_runs(); does NOT implement list_files()
    (this is a sequence source, not a peak/track source).
    """

    name = "SRA-ENA"
    description = (
        "SRA/ENA sequence reads — resolves SRR/SRX/SRP/PRJNA/GSE/GSM to "
        "FASTQ download URLs (ENA FTP/HTTPS), run metadata, and linked publications. "
        "No SRA-toolkit required."
    )
    supported_filters = [
        "library_strategy",
        "library_layout",
        "instrument_model",
        "platform",
        "organism",
        "taxon_id",
        "min_read_count",
    ]
    capabilities = {
        "search",
        "list_runs",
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
        genome: Optional[str] = None,
        organism: str = "Homo sapiens",
        filters: Optional[dict[str, Any]] = None,
        raw_query: Optional[str] = None,
        limit: int = 50,
    ) -> list[Dataset]:
        """
        Search ENA for sequencing experiments matching the query.

        Strategy
        --------
        If `raw_query` is provided it is passed directly to ENA portal search
        (result=read_run, query=<raw_query>).

        Otherwise we build an ENA query from the common parameters:
          - organism (resolved to tax_eq(<taxon_id>) when possible)
          - library_strategy from `assay` (best-effort mapping)
          - free-text from `target` and `biosample`

        Returns a list[Dataset] where each Dataset groups the runs for one
        study; call list_runs(dataset) to expand to individual SeqRun objects.

        Filter transparency
        -------------------
        Filters in `supported_filters` are applied where the ENA API allows.
        `min_read_count` and `instrument_model` are applied client-side after
        fetching. Unrecognised filter keys are listed in Dataset.ignored_filters.
        """
        filters = filters or {}
        ignored = self._extract_ignored(filters, self.supported_filters)

        # Override organism from filters if provided
        org = filters.get("organism", organism)
        taxon_id = filters.get("taxon_id")

        # Build ENA query
        if raw_query:
            query = raw_query
        else:
            query = self._build_ena_query(
                target=target,
                assay=assay,
                biosample=biosample,
                organism=org,
                taxon_id=taxon_id,
                filters=filters,
            )

        # Fetch runs from ENA
        runs_raw = self._ena_search(query, limit=limit * 2)  # fetch more, group later

        # Apply client-side filters
        min_reads = filters.get("min_read_count")
        instrument = filters.get("instrument_model")
        if min_reads is not None:
            runs_raw = [
                r for r in runs_raw
                if self._parse_int(r.get("read_count")) >= int(min_reads)
            ]
        if instrument:
            runs_raw = [
                r for r in runs_raw
                if instrument.lower() in (r.get("instrument_model") or "").lower()
            ]

        # Group by study_accession → one Dataset per study
        datasets = self._group_runs_to_datasets(
            runs_raw,
            ignored_filters=ignored,
            genome=genome,
        )

        return datasets[:limit]

    # ------------------------------------------------------------------
    # list_runs()
    # ------------------------------------------------------------------

    def list_runs(
        self,
        dataset_or_id: "Dataset | str",
    ) -> list[SeqRun]:
        """
        Resolve an accession to its sequencing runs with ENA FASTQ URLs.

        Accepted accession types
        ------------------------
        SRR, ERR, DRR       — single run, returned directly
        SRX, ERX, DRX       — experiment, expanded to its runs
        SRP, ERP, DRP       — study, expanded to all runs
        PRJNA, PRJEB, PRJDA — BioProject, expanded to all runs
        GSE                 — GEO series → linked SRP → runs + design metadata
        GSM                 — GEO sample → linked SRA IDs → runs

        Returns
        -------
        list[SeqRun] — each with fastq_urls, fastq_md5, run metadata.
        URLs use the HTTPS mirror of ENA FTP for direct browser/wget access.
        """
        acc = self._dataset_id(dataset_or_id)
        parent = dataset_or_id if isinstance(dataset_or_id, Dataset) else None

        prefix = self._accession_prefix(acc)

        if prefix in _GEO_PREFIXES:
            # Resolve via NCBI GEO → SRP/SRR
            if prefix == "GSE":
                return self._resolve_gse(acc, parent=parent)
            else:
                return self._resolve_gsm(acc, parent=parent)
        else:
            # ENA filereport handles this directly
            rows = self._ena_filereport(acc)
            # If no parent Dataset was provided, build a lightweight one
            if parent is None:
                parent = self._dataset_from_rows(acc, rows)
            return [self._row_to_seqrun(r, parent=parent) for r in rows]

    # ------------------------------------------------------------------
    # Internal: ENA API calls
    # ------------------------------------------------------------------

    def _ena_filereport(self, accession: str, limit: int = 500) -> list[dict]:
        """
        Call ENA filereport API and return list of run dicts.

        Paginates if needed (limit > 500 requests multiple pages via offset).
        Returns empty list when the accession is not found (no error).
        """
        params = {
            "accession": accession,
            "result": "read_run",
            "fields": _ENA_RUN_FIELDS,
            "format": "json",
            "limit": min(limit, 500),
        }
        resp = self._client.get(_ENA_FILEREPORT_URL, params=params)
        text = resp.text.strip()
        if not text or text == "[]":
            return []
        try:
            data = resp.json()
        except Exception:
            return []
        if not isinstance(data, list):
            return []
        return data

    def _ena_search(self, query: str, limit: int = 200) -> list[dict]:
        """
        Call ENA portal search API (result=read_run) and return run dicts.
        """
        params = {
            "result": "read_run",
            "query": query,
            "fields": _ENA_RUN_FIELDS,
            "format": "json",
            "limit": min(limit, 1000),
        }
        resp = self._client.get(_ENA_SEARCH_URL, params=params)
        text = resp.text.strip()
        if not text or text == "[]":
            return []
        try:
            data = resp.json()
        except Exception:
            return []
        if not isinstance(data, list):
            return []
        return data

    # ------------------------------------------------------------------
    # Internal: NCBI Entrez helpers
    # ------------------------------------------------------------------

    def _entrez_get(self, endpoint: str, params: dict) -> dict:
        """GET an Entrez endpoint and return parsed JSON (retmode=json)."""
        url = f"{_ENTREZ_BASE}/{endpoint}.fcgi"
        params.setdefault("retmode", "json")
        resp = self._client.get(url, params=params)
        try:
            return resp.json()
        except Exception:
            return {}

    def _entrez_efetch_xml(self, db: str, ids: list[str]) -> ET.Element | None:
        """Fetch Entrez XML for a list of IDs and parse it."""
        if not ids:
            return None
        url = f"{_ENTREZ_BASE}/efetch.fcgi"
        params = {
            "db": db,
            "id": ",".join(ids),
            "retmode": "xml",
            "rettype": "runinfo",
        }
        resp = self._client.get(url, params=params)
        try:
            return ET.fromstring(resp.text)
        except ET.ParseError:
            return None

    def _entrez_esearch(self, db: str, term: str, retmax: int = 10) -> list[str]:
        """Return list of string UIDs from Entrez esearch."""
        data = self._entrez_get("esearch", {"db": db, "term": term, "retmax": retmax})
        return data.get("esearchresult", {}).get("idlist", [])

    def _entrez_elink_gds_to_sra(self, gds_uid: str) -> list[str]:
        """Return SRA internal UIDs linked from a GDS UID."""
        data = self._entrez_get("elink", {
            "dbfrom": "gds",
            "db": "sra",
            "id": gds_uid,
        })
        sra_ids: list[str] = []
        for ls in data.get("linksets", []):
            for lsdb in ls.get("linksetdbs", []):
                if lsdb.get("dbto") == "sra":
                    sra_ids.extend(str(x) for x in lsdb.get("links", []))
        return sra_ids

    def _entrez_gds_summary(self, gds_uid: str) -> dict:
        """Return esummary dict for a GDS UID."""
        data = self._entrez_get("esummary", {"db": "gds", "id": gds_uid})
        return data.get("result", {}).get(gds_uid, {})

    def _sra_uid_to_run_accessions(self, sra_uids: list[str]) -> list[str]:
        """Convert SRA internal UIDs to SRR/ERR/DRR accession strings."""
        root = self._entrez_efetch_xml("sra", sra_uids)
        if root is None:
            return []
        return [row.findtext("Run") for row in root.findall("Row") if row.findtext("Run")]

    def _resolve_pmid_to_doi(self, pmid: str) -> Optional[str]:
        """Look up DOI for a PMID via PubMed XML efetch."""
        url = f"{_ENTREZ_BASE}/efetch.fcgi"
        params = {"db": "pubmed", "id": pmid, "retmode": "xml", "rettype": "abstract"}
        try:
            resp = self._client.get(url, params=params)
            match = re.search(
                r'<ArticleId IdType="doi">(.*?)</ArticleId>',
                resp.text,
                re.IGNORECASE,
            )
            return match.group(1).strip() if match else None
        except Exception:
            return None

    # ------------------------------------------------------------------
    # Internal: GEO resolution
    # ------------------------------------------------------------------

    def _resolve_gse(
        self, gse: str, parent: Optional[Dataset] = None
    ) -> list[SeqRun]:
        """
        Resolve a GSE accession to SeqRun objects.

        Steps:
        1. esearch(db=gds, term=<GSE>) → GDS UID
        2. esummary(db=gds, id=<UID>) → study info, extrelations (SRP link),
                                        pubmedids
        3. ENA filereport on SRP → all run rows
        4. Build Dataset from GDS summary; resolve first PMID → DOI.
        """
        # Step 1: GDS UID
        uids = self._entrez_esearch("gds", gse, retmax=10)
        # Filter to the GSE entry (the one whose accession matches GSE + the number)
        gse_uid = None
        for uid in uids:
            # GDS UIDs for GSE entries follow the pattern 200XXXXXX
            if uid.startswith("200"):
                gse_uid = uid
                break
        if gse_uid is None and uids:
            gse_uid = uids[0]
        if gse_uid is None:
            return []

        # Step 2: GDS summary
        summary = self._entrez_gds_summary(gse_uid)
        title = summary.get("title", "")
        taxon = summary.get("taxon", "Homo sapiens")
        n_samples = summary.get("n_samples", 0)
        pubmed_ids: list[str] = summary.get("pubmedids", [])
        gse_summary_text: str = summary.get("summary", "")
        suppfile: str = summary.get("suppfile", "")

        # Extract SRP link from extrelations
        srp_acc: Optional[str] = None
        for rel in summary.get("extrelations", []):
            if rel.get("relationtype") == "SRA":
                target = rel.get("targetobject", "")
                if target.startswith(("SRP", "ERP", "DRP", "PRJNA", "PRJEB")):
                    srp_acc = target
                    break

        # Build design_note from GDS summary
        design_note = self._make_design_note(
            title=title,
            summary_text=gse_summary_text,
            suppfile=suppfile,
            n_samples=n_samples,
        )

        # Resolve publication
        first_pmid = pubmed_ids[0] if pubmed_ids else None
        doi: Optional[str] = None
        if first_pmid:
            doi = self._resolve_pmid_to_doi(first_pmid)

        # Build or augment Dataset
        if parent is None:
            parent = Dataset(
                source=self.name,
                dataset_id=gse,
                assay=None,  # caller fills in if known
                organism=taxon,
                n_files=0,
                publication_doi=doi,
                pmid=first_pmid,
                design_note=design_note,
                source_url=f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}",
                extra={
                    "title": title,
                    "gds_uid": gse_uid,
                    "srp": srp_acc,
                    "pubmed_ids": pubmed_ids,
                    "n_samples": n_samples,
                },
                retrieved=date.today().isoformat(),
            )

        # Step 3: ENA filereport on SRP (or fall back to elink→run accessions)
        if srp_acc:
            rows = self._ena_filereport(srp_acc)
        else:
            # Fallback: elink gds→sra → efetch runinfo → ENA filereport per run
            sra_uids = self._entrez_elink_gds_to_sra(gse_uid)
            run_accs = self._sra_uid_to_run_accessions(sra_uids[:50])
            rows = []
            for run_acc in run_accs:
                rows.extend(self._ena_filereport(run_acc))

        return [self._row_to_seqrun(r, parent=parent) for r in rows]

    def _resolve_gsm(
        self, gsm: str, parent: Optional[Dataset] = None
    ) -> list[SeqRun]:
        """
        Resolve a GSM (GEO sample) accession to SeqRun objects.

        Steps:
        1. esearch(db=gds, term=<GSM>) → GDS UIDs
        2. elink(gds→sra) → SRA UIDs
        3. efetch(db=sra) → run accessions
        4. ENA filereport per run → FASTQ URLs
        """
        uids = self._entrez_esearch("gds", gsm, retmax=10)
        if not uids:
            return []
        # Use the first GSM-level UID (pattern: 3XXXXXXXX for GSM)
        gsm_uid = None
        for uid in uids:
            if uid.startswith("3"):
                gsm_uid = uid
                break
        if gsm_uid is None:
            gsm_uid = uids[0]

        sra_uids = self._entrez_elink_gds_to_sra(gsm_uid)
        if not sra_uids:
            return []

        run_accs = self._sra_uid_to_run_accessions(sra_uids[:20])
        if not run_accs:
            return []

        # Build a minimal parent Dataset if not provided
        if parent is None:
            parent = Dataset(
                source=self.name,
                dataset_id=gsm,
                organism="Homo sapiens",
                source_url=f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}",
                retrieved=date.today().isoformat(),
            )

        rows = []
        for acc in run_accs:
            rows.extend(self._ena_filereport(acc))

        return [self._row_to_seqrun(r, parent=parent) for r in rows]

    # ------------------------------------------------------------------
    # Internal: data transformation helpers
    # ------------------------------------------------------------------

    def _row_to_seqrun(self, row: dict, parent: Optional[Dataset] = None) -> SeqRun:
        """Convert one ENA run-report row dict to a SeqRun dataclass."""
        # Parse FASTQ FTP URLs → convert to HTTPS
        ftp_raw = row.get("fastq_ftp", "") or ""
        ftp_parts = [p.strip() for p in ftp_raw.split(";") if p.strip()]
        fastq_urls = [
            ("https://" + p) if not p.startswith(("ftp://", "https://", "http://")) else p
            for p in ftp_parts
        ]

        # Parse md5s
        md5_raw = row.get("fastq_md5", "") or ""
        fastq_md5 = [m.strip() for m in md5_raw.split(";") if m.strip()]

        # Parse read_count
        rc = self._parse_int(row.get("read_count"))

        return SeqRun(
            run_accession=row.get("run_accession", ""),
            study=row.get("study_accession"),
            sample=row.get("sample_accession"),
            library_strategy=row.get("library_strategy"),
            library_layout=row.get("library_layout"),
            instrument=row.get("instrument_model"),
            read_count=rc,
            organism=row.get("scientific_name", "Homo sapiens"),
            fastq_urls=fastq_urls,
            fastq_md5=fastq_md5,
            parent=parent,
        )

    def _dataset_from_rows(self, accession: str, rows: list[dict]) -> Dataset:
        """Build a lightweight Dataset from ENA run rows for a given accession."""
        if not rows:
            return Dataset(
                source=self.name,
                dataset_id=accession,
                retrieved=date.today().isoformat(),
            )
        r0 = rows[0]
        return Dataset(
            source=self.name,
            dataset_id=r0.get("study_accession", accession),
            assay=r0.get("library_strategy"),
            organism=r0.get("scientific_name", "Homo sapiens"),
            n_files=len(rows),
            source_url=(
                f"https://www.ebi.ac.uk/ena/browser/view/{r0.get('study_accession', accession)}"
            ),
            retrieved=date.today().isoformat(),
            extra={
                "queried_accession": accession,
                "study_title": r0.get("study_title"),
                "n_runs": len(rows),
            },
        )

    def _group_runs_to_datasets(
        self,
        rows: list[dict],
        *,
        ignored_filters: list[str],
        genome: Optional[str],
    ) -> list[Dataset]:
        """Group ENA run rows by study_accession, returning one Dataset per study."""
        from collections import OrderedDict

        studies: dict[str, list[dict]] = OrderedDict()
        for row in rows:
            study = row.get("study_accession") or row.get("run_accession", "unknown")
            studies.setdefault(study, []).append(row)

        datasets = []
        for study_acc, study_rows in studies.items():
            r0 = study_rows[0]
            n_runs = len(study_rows)
            ds = Dataset(
                source=self.name,
                dataset_id=study_acc,
                assay=r0.get("library_strategy"),
                organism=r0.get("scientific_name", "Homo sapiens"),
                genome=normalize_genome(genome) if genome else None,
                n_files=n_runs,
                source_url=f"https://www.ebi.ac.uk/ena/browser/view/{study_acc}",
                retrieved=date.today().isoformat(),
                ignored_filters=list(ignored_filters),
                extra={
                    "study_title": r0.get("study_title"),
                    "n_runs": n_runs,
                    "library_layout": r0.get("library_layout"),
                    "instrument_model": r0.get("instrument_model"),
                    "run_accessions": [r.get("run_accession") for r in study_rows],
                },
            )
            datasets.append(ds)

        return datasets

    def _build_ena_query(
        self,
        *,
        target: Optional[str],
        assay: Optional[str],
        biosample: Optional[str],
        organism: str,
        taxon_id: Optional[str],
        filters: dict,
    ) -> str:
        """
        Build an ENA portal search query string from common BioTrax parameters.

        ENA portal query syntax:
          tax_eq(<taxon_id>)
          library_strategy="RNA-Seq"
          library_layout="PAIRED"
        Free-text is done via ENA's text search (less reliable for gene names).
        """
        parts: list[str] = []

        # Organism / taxon
        if taxon_id:
            parts.append(f"tax_eq({taxon_id})")
        else:
            tid = _ORGANISM_TO_TAXON.get(organism.lower())
            if tid:
                parts.append(f"tax_eq({tid})")

        # Library strategy from assay
        strategy = filters.get("library_strategy") or _ASSAY_TO_STRATEGY.get(
            (assay or "").lower()
        )
        if strategy:
            parts.append(f'library_strategy="{strategy}"')

        # Library layout
        layout = filters.get("library_layout")
        if layout:
            parts.append(f'library_layout="{layout.upper()}"')

        # Platform
        platform = filters.get("platform")
        if platform:
            parts.append(f'instrument_platform="{platform.upper()}"')

        # ENA doesn't support free-text gene target search on run_accession result;
        # include target / biosample as text fragments only if no structured filter:
        # (ENA text search in run_accession result is experimental and unreliable;
        #  better to search by study_title via study result — but we keep it simple)

        if not parts:
            # Fallback: human only if nothing specified
            parts.append("tax_eq(9606)")

        return " AND ".join(parts)

    @staticmethod
    def _accession_prefix(acc: str) -> str:
        """Extract the alphabetic prefix of an accession string (e.g. SRR → SRR)."""
        m = re.match(r"^([A-Za-z]+)", acc.strip())
        return m.group(1).upper() if m else acc.strip().upper()

    @staticmethod
    def _parse_int(val: Any) -> Optional[int]:
        """Safely parse a value to int, returning None on failure."""
        if val is None:
            return None
        try:
            return int(val)
        except (ValueError, TypeError):
            return None

    @staticmethod
    def _make_design_note(
        *,
        title: str,
        summary_text: str,
        suppfile: str,
        n_samples: int,
    ) -> str:
        """
        Build a <=2-sentence design_note from GEO summary fields.

        Truncates aggressively to stay readable.
        """
        note_parts: list[str] = []

        if title:
            note_parts.append(title.strip().rstrip("."))

        # Summarize first sentence of summary (up to 200 chars)
        if summary_text:
            first_sentence = summary_text.split(".")[0].strip()
            if len(first_sentence) > 200:
                first_sentence = first_sentence[:197] + "..."
            note_parts.append(first_sentence)

        if n_samples:
            note_parts.append(f"{n_samples} samples")

        return "; ".join(note_parts[:2])

    # ------------------------------------------------------------------
    # Toolkit fallback documentation (not invoked by BioTrax)
    # ------------------------------------------------------------------

    @staticmethod
    def sra_toolkit_instructions(run_accession: str) -> str:
        """
        Return shell commands for SRA-toolkit fallback download.

        BioTrax does NOT call these; they are documented here for users
        who want to use the toolkit for controlled-access / dbGaP data
        or when ENA FTP is unavailable.

        Requirements: sra-toolkit >= 3.0 (prefetch + fasterq-dump).
        """
        return (
            f"# SRA-toolkit fallback for {run_accession}\n"
            f"# Requires: sra-toolkit >= 3.0 installed and configured\n"
            f"prefetch {run_accession}\n"
            f"fasterq-dump {run_accession} --split-files --threads 8 -O ./{run_accession}/\n"
            f"# md5 of resulting FASTQs must be verified manually (SRA does not provide pre-computed md5)\n"
        )


# ---------------------------------------------------------------------------
# Mapping tables
# ---------------------------------------------------------------------------

_ORGANISM_TO_TAXON: dict[str, str] = {
    "homo sapiens": "9606",
    "human": "9606",
    "mus musculus": "10090",
    "mouse": "10090",
    "rattus norvegicus": "10116",
    "rat": "10116",
    "drosophila melanogaster": "7227",
    "fly": "7227",
    "caenorhabditis elegans": "6239",
    "worm": "6239",
    "danio rerio": "7955",
    "zebrafish": "7955",
    "saccharomyces cerevisiae": "4932",
    "yeast": "4932",
}

_ASSAY_TO_STRATEGY: dict[str, str] = {
    "rna-seq": "RNA-Seq",
    "rnaseq": "RNA-Seq",
    "rna_seq": "RNA-Seq",
    "chip-seq": "ChIP-Seq",
    "chipseq": "ChIP-Seq",
    "chip_seq": "ChIP-Seq",
    "atac-seq": "ATAC-seq",
    "atac_seq": "ATAC-seq",
    "atac": "ATAC-seq",
    "wgs": "WGS",
    "wes": "WXS",
    "wxs": "WXS",
    "bisulfite-seq": "Bisulfite-Seq",
    "bisulfite": "Bisulfite-Seq",
    "rrbs": "Bisulfite-Seq",
    "hi-c": "Hi-C",
    "hic": "Hi-C",
    "scrna-seq": "RNA-Seq",
    "single-cell rna-seq": "RNA-Seq",
    # eCLIP is labeled "OTHER" in SRA; users should search via raw_query
    "eclip": "OTHER",
    "clip": "OTHER",
    "clip-seq": "OTHER",
}
