"""
biotrax/sources/base.py — SourceAdapter ABC.

Every source adapter subclasses SourceAdapter and implements the methods
appropriate for its data type. The ABC documents which methods are required
vs optional so that:
  - The MCP server can introspect capabilities via list_sources().
  - Callers know what to expect from each adapter.
  - Missing capabilities raise NotImplementedError with a clear message.

Public API
----------
SourceAdapter           ABC class
  Attributes (class-level, required):
    name              : str          — e.g. "ENCODE", "GEO", "SRA-ENA"
    description       : str          — one-line human description
    supported_filters : list[str]    — filter keys this adapter recognizes
    capabilities      : set[str]     — subset of KNOWN_CAPABILITIES

  Methods:
    search(target?, assay?, biosample?, genome?, organism?,
           filters?, raw_query?, limit?) -> list[Dataset]

    list_files(dataset_or_id, *, output_type?, file_format?,
               genome?) -> list[TrackFile]

    list_runs(dataset_or_id) -> list[SeqRun]

    capabilities_dict() -> dict   (for list_sources introspection)

KNOWN_CAPABILITIES
------------------
"search"       — adapter.search() is implemented
"list_files"   — adapter.list_files() is implemented (peak/track sources)
"list_runs"    — adapter.list_runs() is implemented (sequence sources)
"download"     — adapter provides direct download URLs (not all do)
"doi_resolve"  — adapter resolves PMID -> DOI
"design_note"  — adapter populates Dataset.design_note

Which sources support what
--------------------------
Source       search  list_files  list_runs  download  doi_resolve  design_note
ENCODE         ✓        ✓           —          ✓          ✓            ✓
ChIP-Atlas     ✓        ✓           —          ✓          —            —
ReMap          ✓        ✓           —          ✓          —            —
GEO            ✓        ✓           —          ✓          ✓            ✓
SRA-ENA        ✓        —           ✓          ✓          ✓            ✓
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import Any, Optional

from biotrax.core import Dataset, TrackFile, SeqRun, BioTraxHTTPClient

# ---------------------------------------------------------------------------
# Capability constants
# ---------------------------------------------------------------------------

KNOWN_CAPABILITIES = frozenset({
    "search",       # adapter.search() implemented
    "list_files",   # adapter.list_files() implemented
    "list_runs",    # adapter.list_runs() implemented (sequence sources)
    "download",     # provides direct download URLs
    "doi_resolve",  # resolves PMID -> DOI
    "design_note",  # populates Dataset.design_note
})


# ---------------------------------------------------------------------------
# SourceAdapter ABC
# ---------------------------------------------------------------------------

class SourceAdapter(ABC):
    """
    Abstract base class for BioTrax source adapters.

    Subclass Requirements
    ---------------------
    - Set class attributes: `name`, `description`, `supported_filters`,
      `capabilities` (subset of KNOWN_CAPABILITIES).
    - Implement `search(...)` — returns list[Dataset].
    - Implement `list_files(...)` if "list_files" in capabilities.
    - Implement `list_runs(...)` if "list_runs" in capabilities.

    Constructor
    -----------
    __init__(self, client: BioTraxHTTPClient | None = None)
        If `client` is None, the adapter creates its own. Pass a shared
        client to reduce connection overhead across adapters.

    Filter Transparency
    -------------------
    Any key in `filters` that the adapter does not recognize MUST be added
    to Dataset.ignored_filters on every returned Dataset. This is non-
    negotiable: BioTrax must never silently drop user constraints.
    """

    # --- Required class attributes (subclasses must override) ---
    name: str = ""
    description: str = ""
    supported_filters: list[str] = []
    capabilities: set[str] = set()

    def __init__(self, client: BioTraxHTTPClient | None = None):
        self._client = client or BioTraxHTTPClient()
        self._own_client = client is None

    def __del__(self):
        if self._own_client:
            try:
                self._client.close()
            except Exception:
                pass

    # ------------------------------------------------------------------
    # Core interface
    # ------------------------------------------------------------------

    @abstractmethod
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
        Search for datasets matching the given criteria.

        Parameters
        ----------
        target      : protein / antigen / gene target (e.g. "QKI", "CTCF")
        assay       : assay type (e.g. "eCLIP", "ChIP-seq", "RNA-seq")
        biosample   : cell line or tissue (e.g. "K562", "HepG2")
        genome      : genome assembly (e.g. "GRCh38", "hg38") — normalized internally
        organism    : species (default "Homo sapiens")
        filters     : dict of adapter-specific key:value constraints.
                      Keys not in self.supported_filters MUST be recorded in
                      Dataset.ignored_filters for every returned Dataset.
        raw_query   : source-specific passthrough query string / dict (power users)
        limit       : max number of Datasets to return

        Returns
        -------
        list[Dataset] — each with .ignored_filters populated for transparency
        """
        raise NotImplementedError

    # ------------------------------------------------------------------

    def list_files(
        self,
        dataset_or_id: "Dataset | str",
        *,
        output_type: Optional[str] = None,
        file_format: Optional[str] = None,
        genome: Optional[str] = None,
    ) -> list[TrackFile]:
        """
        List downloadable track/peak files for a dataset.

        Parameters
        ----------
        dataset_or_id : Dataset object or dataset_id string
        output_type   : filter by output_type (e.g. "peaks", "signal", "IDR peaks")
        file_format   : filter by format (e.g. "narrowPeak", "bigWig", "bed")
        genome        : filter by genome assembly

        Returns
        -------
        list[TrackFile]

        Notes
        -----
        Required for sources with "list_files" in self.capabilities.
        Raises NotImplementedError for sources that don't provide track files
        (e.g. pure sequence sources like SRA-ENA).
        """
        raise NotImplementedError(
            f"{self.name} does not implement list_files(). "
            f"Capabilities: {self.capabilities}"
        )

    # ------------------------------------------------------------------

    def list_runs(
        self,
        dataset_or_id: "Dataset | str",
    ) -> list[SeqRun]:
        """
        List sequencing runs (SRR/ERR) for a dataset.

        Parameters
        ----------
        dataset_or_id : Dataset object or dataset_id string

        Returns
        -------
        list[SeqRun]

        Notes
        -----
        Required for sources with "list_runs" in self.capabilities.
        Raises NotImplementedError for peak/track sources.
        """
        raise NotImplementedError(
            f"{self.name} does not implement list_runs(). "
            f"Capabilities: {self.capabilities}"
        )

    # ------------------------------------------------------------------
    # Introspection
    # ------------------------------------------------------------------

    def capabilities_dict(self) -> dict[str, Any]:
        """
        Return a dict describing this adapter for use by list_sources().

        Used by the MCP server and CLI to show users what each source
        supports and which filter keys are recognized.

        Returns
        -------
        dict with keys:
            name              : str
            description       : str
            capabilities      : list[str]   (sorted)
            supported_filters : list[str]   (sorted)
        """
        return {
            "name": self.name,
            "description": self.description,
            "capabilities": sorted(self.capabilities),
            "supported_filters": sorted(self.supported_filters),
        }

    # ------------------------------------------------------------------
    # Helpers shared by all adapters
    # ------------------------------------------------------------------

    @staticmethod
    def _extract_ignored(
        filters: dict[str, Any] | None,
        supported: list[str],
    ) -> list[str]:
        """
        Return list of filter keys the adapter does NOT support.

        Call this at the start of search() and attach the result to
        every returned Dataset.ignored_filters.
        """
        if not filters:
            return []
        supported_set = set(supported)
        return [k for k in filters if k not in supported_set]

    @staticmethod
    def _dataset_id(dataset_or_id: "Dataset | str") -> str:
        """Extract the string ID from a Dataset object or bare string."""
        if isinstance(dataset_or_id, Dataset):
            return dataset_or_id.dataset_id
        return str(dataset_or_id)
