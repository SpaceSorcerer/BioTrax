"""
biotrax/sources/chipatlas.py — ChIP-Atlas adapter.

Source: https://chip-atlas.org / https://chip-atlas.dbcls.jp
API:    REST/JSON — live discovery endpoints + POST /download for assembled peak BED URLs.

What ChIP-Atlas provides
------------------------
ChIP-Atlas assembles all publicly available ChIP-seq, ATAC-seq, DNase-seq, and
bisulfite-seq experiments into per-antigen / per-cell-type merged BED files. The
adapter exposes:

  search      : discover available antigen + cell-type combinations and their
                assembled BED URLs via the /data/chip_antigen and /data/cell_type
                discovery endpoints + POST /download.
  list_files  : return the assembled BED TrackFile(s) for a given Dataset.
  download    : direct HTTPS URLs at chip-atlas.dbcls.jp (files up to tens of GB).

API endpoint map (verified 2026-06-19 against live chip-atlas.org)
-------------------------------------------------------------------
  GET  /data/list_of_genome.json
       Returns list of genome assembly strings (e.g. ["hg38","hg19","mm10",...]).

  GET  /data/experiment_types?genome=<g>
       Returns list of {id, label, count} for antigen classes
       (e.g. "TFs and others", "Histone", "RNA polymerase", "ATAC-Seq", ...).

  GET  /data/sample_types?genome=<g>[&agClass=<agClass>]
       Returns list of {id, label, count} for cell type classes
       (e.g. "All cell types", "Blood", "Breast", "Pluripotent stem cell", ...).

  GET  /data/chip_antigen?genome=<g>&agClass=<agClass>&clClass=<clClass>
       Returns list of {id, label, count} for specific antigens (e.g. "CTCF", "H3K27ac").

  GET  /data/cell_type?genome=<g>&clClass=<clClass>&agClass=<agClass>
       Returns list of {id, label, count} for specific cell types within a class.

  POST /download   Content-Type: application/json
       Body: {"condition":{"genome","agClass","agSubClass","clClass","clSubClass","qval"}}
       Returns: {"url": "<assembled_bed_url>"}  or {"url": null} if no BED exists.

Assembled BED URL pattern
-------------------------
  https://chip-atlas.dbcls.jp/data/{genome}/assembled/{agPrefix}.{clPrefix}.{qval}.{antigen}.AllCell.bed

  agPrefix: His (Histone), Oth (TFs and others), Pol (RNA polymerase),
            InP (Input control), ATC (ATAC-Seq), DNS (DNase-seq)
  clPrefix: ALL, Adp, Bld, Bon, Brs, CDV, Dig, Epd, Gon, Kid, Liv, Lng,
            Myo, Neu, Oth, Pan, Plc, PSC, Prs, Utr (derived from API)
  qval:     "05"=1e-5, "10"=1e-10, "20"=1e-20 (MACS2 -10*log10[q-value] threshold)

  The API generates these prefixes; this adapter does not hardcode them —
  it always queries /download to obtain the canonical URL.

Supported filters (chipatlas-specific, via filters= dict)
----------------------------------------------------------
  antigen_class    : ChIP-Atlas agClass  (e.g. "TFs and others", "Histone")
  cell_type_class  : ChIP-Atlas clClass  (e.g. "Blood", "Pluripotent stem cell")
  threshold        : MACS2 q-value threshold string: "05", "10", or "20" (default "05")

Notes
-----
- ChIP-Atlas does NOT expose per-experiment metadata through a programmatic API;
  assembled BEDs merge many underlying SRA experiments. For experiment-level provenance,
  use the GEO or SRA-ENA adapter.
- publication_doi and pmid are populated with the canonical ChIP-Atlas papers
  (Oki et al. 2018 NAR; Zou et al. 2022 NAR; updated 2024 NAR).
- design_note is populated from the agClass/antigen/cell-type context.
- The ChIP-Atlas genome vocabulary uses UCSC names (hg38, hg19, mm10, ...);
  BioTrax normalizes incoming genomes (GRCh38 -> hg38 for API calls) and stores
  the canonical GRCh38/GRCm38 form in Dataset.genome.
- /data/search endpoint (also present on chip-atlas.org) returns 0 results for all
  queries tested (2026-06-19); it appears non-functional. All search is done via
  chip_antigen + /download.
"""

from __future__ import annotations

import json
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

CHIPATLAS_BASE = "https://chip-atlas.org"
CHIPATLAS_DATA = f"{CHIPATLAS_BASE}/data"
CHIPATLAS_DOWNLOAD_URL = f"{CHIPATLAS_BASE}/download"

# Canonical ChIP-Atlas publications (verified via chip-atlas.org/publications)
# Oki et al. 2018 NAR, Zou et al. 2022 NAR, Oki et al. 2024 NAR (gkae358)
_CHIPATLAS_DOIS = [
    "10.1093/nar/gky488",    # Oki 2018 — original ChIP-Atlas paper
    "10.1093/nar/gkac199",   # Zou 2022 — ChIP-Atlas 2.0
    "10.1093/nar/gkae358",   # Oki 2024 — ChIP-Atlas 3.0
]
_CHIPATLAS_PMIDS = ["29912270", "35325188", "38783591"]

# Map BioTrax/UCSC canonical genome labels to ChIP-Atlas UCSC names
_BIOTRAX_TO_CHIPATLAS_GENOME: dict[str, str] = {
    "GRCh38": "hg38",
    "GRCh37": "hg19",
    "GRCm39": "mm39",
    "GRCm38": "mm10",
    "Rnor_6.0": "rn6",
    "dm6": "dm6",
    "dm3": "dm3",
    "WBcel235": "ce11",
    "sacCer3": "sacCer3",
}

# ChIP-Atlas UCSC genome names -> BioTrax canonical
_CHIPATLAS_TO_BIOTRAX_GENOME: dict[str, str] = {
    v: k for k, v in _BIOTRAX_TO_CHIPATLAS_GENOME.items()
}
# Add extras that normalize_genome already handles
_CHIPATLAS_TO_BIOTRAX_GENOME.update({
    "hg38": "GRCh38",
    "hg19": "GRCh37",
    "mm10": "GRCm38",
    "mm9":  "NCBI37",
    "rn6":  "Rnor_6.0",
    "dm6":  "dm6",
    "dm3":  "dm3",
    "ce11": "WBcel235",
    "ce10": "WBcel235",
    "sacCer3": "sacCer3",
})

# Supported qval thresholds
VALID_QVALS = {"05", "10", "20"}
DEFAULT_QVAL = "05"

# Human-readable qval labels
_QVAL_LABEL: dict[str, str] = {
    "05": "Q-value < 1e-5 (MACS2 score >= 50)",
    "10": "Q-value < 1e-10 (MACS2 score >= 100)",
    "20": "Q-value < 1e-20 (MACS2 score >= 200)",
}


# ---------------------------------------------------------------------------
# Helper
# ---------------------------------------------------------------------------

def _to_chipatlas_genome(genome: Optional[str]) -> str:
    """
    Convert a genome string (any form) to ChIP-Atlas UCSC format.

    ChIP-Atlas API uses UCSC names (hg38, mm10, etc.).
    BioTrax stores canonical names (GRCh38, GRCm38, etc.).
    normalize_genome() first canonicalizes, then we map to UCSC.
    """
    canonical = normalize_genome(genome)
    return _BIOTRAX_TO_CHIPATLAS_GENOME.get(canonical, canonical.lower())


def _to_biotrax_genome(ca_genome: str) -> str:
    """Convert ChIP-Atlas UCSC genome name to BioTrax canonical form."""
    return _CHIPATLAS_TO_BIOTRAX_GENOME.get(ca_genome, normalize_genome(ca_genome))


def _make_design_note(ag_class: str, antigen: str, cl_class: str, qval: str) -> str:
    """Construct a short design_note for a ChIP-Atlas assembled BED."""
    ag_label = antigen if antigen and antigen != "-" else ag_class
    cl_label = cl_class if cl_class else "all cell types"
    qval_desc = _QVAL_LABEL.get(qval, f"threshold={qval}")
    return (
        f"ChIP-Atlas assembled peaks for {ag_label} in {cl_label} "
        f"({qval_desc}). "
        f"Merged from all matching public experiments in the ChIP-Atlas database."
    )


# ---------------------------------------------------------------------------
# Adapter
# ---------------------------------------------------------------------------

class ChipAtlasAdapter(SourceAdapter):
    """
    BioTrax adapter for ChIP-Atlas assembled peak BED files.

    ChIP-Atlas merges all public ChIP-seq, ATAC-seq, and DNase-seq experiments
    per antigen / cell-type class into large assembled BED files. This adapter
    discovers available combinations and returns their download URLs.

    search() queries available antigens matching the target name (case-insensitive
    partial match against the antigen list), then calls POST /download to resolve
    the assembled BED URL.  When target is None, it returns available agClass-level
    entries (one Dataset per agClass / clClass combination found).

    list_files() returns the TrackFile(s) for a given Dataset.
    """

    name = "ChIP-Atlas"
    description = (
        "ChIP-Atlas assembled peak BED files — merged from all public ChIP-seq, "
        "ATAC-seq, and DNase-seq experiments by antigen / cell-type class."
    )
    supported_filters = ["antigen_class", "cell_type_class", "threshold"]
    capabilities = {"search", "list_files", "download"}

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
        Search ChIP-Atlas for assembled BED files matching the given criteria.

        Parameters
        ----------
        target      : antigen name (case-insensitive partial match, e.g. "CTCF", "QKI").
                      If None, searches at the antigen-class level.
        assay       : mapped to antigen_class if it matches a known class name
                      (e.g. "ChIP-seq", "ATAC-Seq", "ATAC-seq", "DNase-seq").
                      Overridden by filters["antigen_class"] if present.
        biosample   : mapped to cell_type_class if it matches a known class
                      (e.g. "Blood", "Pluripotent stem cell").
                      Overridden by filters["cell_type_class"] if present.
        genome      : genome assembly (default GRCh38/hg38).
        organism    : used for genome validation; ChIP-Atlas genome vocabulary
                      covers human, mouse, rat, fly, worm, yeast.
        filters     : recognized keys: antigen_class, cell_type_class, threshold.
        raw_query   : not used; logged to ignored_filters if provided.
        limit       : max Datasets to return.

        Returns
        -------
        list[Dataset] — each backed by one assembled BED URL.
        """
        filters = filters or {}
        ignored = self._extract_ignored(filters, self.supported_filters)
        if raw_query is not None:
            ignored.append("raw_query")

        ca_genome = _to_chipatlas_genome(genome)

        # --- Resolve antigen class ---
        ag_class = filters.get("antigen_class") or self._assay_to_ag_class(assay)
        cl_class = filters.get("cell_type_class") or self._biosample_to_cl_class(biosample)
        qval = filters.get("threshold", DEFAULT_QVAL)
        if qval not in VALID_QVALS:
            qval = DEFAULT_QVAL  # silently coerce

        # --- Fetch available experiment types for this genome ---
        ag_classes = self._fetch_ag_classes(ca_genome)
        if not ag_classes:
            return []

        # Filter by ag_class if provided
        if ag_class:
            ag_classes = [a for a in ag_classes if ag_class.lower() in a["id"].lower()
                          or ag_class.lower() in a["label"].lower()]
        # Remove annotation tracks (not peak data) and Bisulfite-Seq (null BED URLs)
        ag_classes = [a for a in ag_classes if a["id"] not in {"Annotation tracks", "Bisulfite-Seq"}]

        # Fetch available cell type classes
        cl_classes_by_agclass: dict[str, list[dict]] = {}

        datasets: list[Dataset] = []

        for ag in ag_classes:
            ag_id = ag["id"]

            # If target given, search within this ag class for antigens matching target
            if target:
                antigens = self._fetch_antigens(ca_genome, ag_id, cl_class or "All cell types")
                # Case-insensitive partial match
                matched = [
                    a for a in antigens
                    if a["id"] != "-" and target.upper() in a["id"].upper()
                ]
                if not matched:
                    continue

                # Determine cell type classes to query
                cl_classes = self._fetch_cl_classes(ca_genome, ag_id)
                if cl_class:
                    cl_classes = [c for c in cl_classes if cl_class.lower() in c["id"].lower()]
                if not cl_classes:
                    cl_classes = [{"id": "All cell types"}]

                for antigen in matched:
                    for cl in cl_classes:
                        if len(datasets) >= limit:
                            break
                        ds = self._resolve_to_dataset(
                            ca_genome=ca_genome,
                            ag_class=ag_id,
                            antigen=antigen["id"],
                            cl_class=cl["id"],
                            qval=qval,
                            ignored=ignored,
                        )
                        if ds is not None:
                            datasets.append(ds)
                    if len(datasets) >= limit:
                        break

            else:
                # No target: return one Dataset per ag_class / cl_class combo
                cl_classes = self._fetch_cl_classes(ca_genome, ag_id)
                if cl_class:
                    cl_classes = [c for c in cl_classes if cl_class.lower() in c["id"].lower()]
                if not cl_classes:
                    cl_classes = [{"id": "All cell types"}]

                for cl in cl_classes:
                    if len(datasets) >= limit:
                        break
                    ds = self._resolve_to_dataset(
                        ca_genome=ca_genome,
                        ag_class=ag_id,
                        antigen="-",
                        cl_class=cl["id"],
                        qval=qval,
                        ignored=ignored,
                    )
                    if ds is not None:
                        datasets.append(ds)

            if len(datasets) >= limit:
                break

        return datasets[:limit]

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
        Return the assembled BED TrackFile(s) for a ChIP-Atlas Dataset.

        The Dataset.extra dict must contain the keys populated by search():
            ca_genome, ag_class, antigen, cl_class, qval, url

        If dataset_or_id is a Dataset with extra["url"] already set, that URL
        is returned directly. Otherwise the adapter re-resolves the URL via
        POST /download.

        Parameters
        ----------
        dataset_or_id : Dataset (with extra populated) or dataset_id string.
                        String format: "{ag_class}|{antigen}|{cl_class}|{qval}|{ca_genome}"
        output_type   : if provided, only returns "peaks" type files (ChIP-Atlas
                        assembled BEDs are always peaks; other types are ignored).
        file_format   : if provided, only "bed" is returned (assembled BEDs are
                        always BED format).
        genome        : optional genome override.

        Returns
        -------
        list[TrackFile] — one TrackFile per resolved URL (usually one).
        """
        if isinstance(dataset_or_id, Dataset):
            ds = dataset_or_id
            extra = ds.extra or {}
            ca_genome = extra.get("ca_genome") or _to_chipatlas_genome(genome or ds.genome)
            ag_class = extra.get("ag_class", "")
            antigen = extra.get("antigen", "-")
            cl_class = extra.get("cl_class", "All cell types")
            qval = extra.get("qval", DEFAULT_QVAL)
            bed_url = extra.get("url")
        else:
            # Parse packed dataset_id: "{ag_class}|{antigen}|{cl_class}|{qval}|{ca_genome}"
            parts = str(dataset_or_id).split("|")
            ag_class = parts[0] if len(parts) > 0 else ""
            antigen = parts[1] if len(parts) > 1 else "-"
            cl_class = parts[2] if len(parts) > 2 else "All cell types"
            qval = parts[3] if len(parts) > 3 else DEFAULT_QVAL
            ca_genome = parts[4] if len(parts) > 4 else _to_chipatlas_genome(genome)
            bed_url = None
            ds = None

        # Apply output_type / file_format filters — assembled BEDs are always
        # "peaks" in BED format; skip if caller asked for something incompatible.
        if output_type and "peak" not in output_type.lower():
            return []
        if file_format and file_format.lower() not in ("bed", "bed.gz"):
            return []

        # Resolve URL if not already known
        if not bed_url:
            bed_url = self._call_download_api(ca_genome, ag_class, antigen, cl_class, qval)
        if not bed_url:
            return []

        # Build dataset id for back-reference
        dataset_id = f"{ag_class}|{antigen}|{cl_class}|{qval}|{ca_genome}"
        canonical_genome = _to_biotrax_genome(ca_genome)
        target_label = antigen if antigen and antigen != "-" else ag_class

        tf = TrackFile(
            source=self.name,
            dataset_id=dataset_id,
            file_id=bed_url.split("/")[-1],  # filename as file_id
            target=target_label,
            assay=_ag_class_to_assay(ag_class),
            biosample=cl_class if cl_class != "All cell types" else None,
            genome=canonical_genome,
            output_type="peaks",
            file_format="bed",
            url=bed_url,
            size=None,  # size not available via API; do HEAD if needed
            md5=None,   # ChIP-Atlas does not provide md5 for assembled BEDs
            parent=ds,
        )
        return [tf]

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    def _fetch_ag_classes(self, ca_genome: str) -> list[dict]:
        """Fetch available agClass entries for the given genome."""
        try:
            resp = self._client.get(
                f"{CHIPATLAS_DATA}/experiment_types",
                params={"genome": ca_genome},
            )
            return resp.json()
        except Exception:
            return []

    def _fetch_antigens(self, ca_genome: str, ag_class: str, cl_class: str) -> list[dict]:
        """Fetch available agSubClass (antigen) entries."""
        try:
            resp = self._client.get(
                f"{CHIPATLAS_DATA}/chip_antigen",
                params={
                    "genome": ca_genome,
                    "agClass": ag_class,
                    "clClass": cl_class,
                },
            )
            return resp.json()
        except Exception:
            return []

    def _fetch_cl_classes(self, ca_genome: str, ag_class: str) -> list[dict]:
        """Fetch available clClass (cell-type class) entries."""
        try:
            resp = self._client.get(
                f"{CHIPATLAS_DATA}/sample_types",
                params={"genome": ca_genome, "agClass": ag_class},
            )
            return resp.json()
        except Exception:
            return [{"id": "All cell types"}]

    def _call_download_api(
        self,
        ca_genome: str,
        ag_class: str,
        antigen: str,
        cl_class: str,
        qval: str,
    ) -> Optional[str]:
        """
        POST to /download and return the assembled BED URL, or None if unavailable.

        The API returns {"url": null} when no BED file has been assembled for the
        given combination (e.g. antigen too rare in that cell type class, or the
        specific cell subtype is not indexed).
        """
        body = {
            "condition": {
                "genome": ca_genome,
                "agClass": ag_class,
                "agSubClass": antigen if antigen else "-",
                "clClass": cl_class,
                "clSubClass": "-",   # specific-cell-type BEDs not indexed; class level only
                "qval": qval,
            }
        }
        try:
            resp = self._client.post(
                CHIPATLAS_DOWNLOAD_URL,
                content=json.dumps(body),
                headers={"Content-Type": "application/json"},
            )
            data = resp.json()
            return data.get("url") or None
        except Exception:
            return None

    def _resolve_to_dataset(
        self,
        ca_genome: str,
        ag_class: str,
        antigen: str,
        cl_class: str,
        qval: str,
        ignored: list[str],
    ) -> Optional[Dataset]:
        """
        Resolve one ag_class/antigen/cl_class combination to a Dataset.

        Returns None if no assembled BED URL is available for this combination.
        """
        bed_url = self._call_download_api(ca_genome, ag_class, antigen, cl_class, qval)
        if not bed_url:
            return None

        target_label = antigen if antigen and antigen != "-" else ag_class
        canonical_genome = _to_biotrax_genome(ca_genome)
        assay = _ag_class_to_assay(ag_class)

        # Packed dataset_id for round-tripping through list_files()
        dataset_id = f"{ag_class}|{antigen}|{cl_class}|{qval}|{ca_genome}"

        design_note = _make_design_note(ag_class, antigen, cl_class, qval)

        return Dataset(
            source=self.name,
            dataset_id=dataset_id,
            target=target_label,
            assay=assay,
            biosample=cl_class if cl_class != "All cell types" else None,
            organism=_genome_to_organism(ca_genome),
            genome=canonical_genome,
            n_files=1,
            publication_doi=_CHIPATLAS_DOIS[-1],  # cite most recent (2024) by default
            pmid=_CHIPATLAS_PMIDS[-1],
            design_note=design_note,
            source_url="https://chip-atlas.org/peak_browser",
            retrieved=date.today().isoformat(),
            extra={
                "ca_genome": ca_genome,
                "ag_class": ag_class,
                "antigen": antigen,
                "cl_class": cl_class,
                "qval": qval,
                "url": bed_url,
                "all_publication_dois": _CHIPATLAS_DOIS,
                "all_pmids": _CHIPATLAS_PMIDS,
            },
            ignored_filters=list(ignored),
        )

    @staticmethod
    def _assay_to_ag_class(assay: Optional[str]) -> Optional[str]:
        """
        Map a generic assay string to a ChIP-Atlas agClass string.

        Returns None if no mapping is found (caller then searches all ag classes).
        """
        if not assay:
            return None
        a = assay.lower().strip()
        if a in ("chip-seq", "chip seq", "chipseq", "chip"):
            return None  # too broad — could be Histone or TFs; don't pre-filter
        if "atac" in a:
            return "ATAC-Seq"
        if "dnase" in a or "dnase-seq" in a:
            return "DNase-seq"
        if "histone" in a or "h3k" in a or "h2a" in a or "h2b" in a or "h4k" in a:
            return "Histone"
        if "pol2" in a or "pol ii" in a or "rna pol" in a or "rnap" in a:
            return "RNA polymerase"
        if "input" in a:
            return "Input control"
        if "bisulfite" in a or "methylat" in a or "wgbs" in a or "rrbs" in a:
            return "Bisulfite-Seq"
        return None  # no match — search all classes

    @staticmethod
    def _biosample_to_cl_class(biosample: Optional[str]) -> Optional[str]:
        """
        Map a biosample string to a ChIP-Atlas clClass string.

        Returns None if no mapping found (caller then searches all cell classes).
        """
        if not biosample:
            return None
        b = biosample.lower().strip()
        # Direct matches first
        mapping = {
            "blood": "Blood",
            "breast": "Breast",
            "bone": "Bone",
            "adipocyte": "Adipocyte", "fat": "Adipocyte",
            "cardiovascular": "Cardiovascular", "heart": "Cardiovascular",
            "digestive": "Digestive tract", "colon": "Digestive tract",
            "intestine": "Digestive tract", "stomach": "Digestive tract",
            "epidermis": "Epidermis", "skin": "Epidermis",
            "gonad": "Gonad", "ovary": "Gonad", "testis": "Gonad",
            "kidney": "Kidney",
            "liver": "Liver", "hepatocyte": "Liver",
            "lung": "Lung",
            "muscle": "Muscle",
            "neural": "Neural", "brain": "Neural", "neuron": "Neural",
            "pancreas": "Pancreas",
            "placenta": "Placenta",
            "stem cell": "Pluripotent stem cell",
            "hesc": "Pluripotent stem cell", "ipsc": "Pluripotent stem cell",
            "es cell": "Pluripotent stem cell",
            "prostate": "Prostate",
            "uterus": "Uterus",
        }
        for key, val in mapping.items():
            if key in b:
                return val
        return None  # no match — search all classes


# ---------------------------------------------------------------------------
# Module-level helpers
# ---------------------------------------------------------------------------

def _ag_class_to_assay(ag_class: str) -> str:
    """Map ChIP-Atlas agClass to a generic BioTrax assay label."""
    mapping = {
        "Histone":        "ChIP-seq",
        "TFs and others": "ChIP-seq",
        "RNA polymerase": "ChIP-seq",
        "Input control":  "ChIP-seq",
        "ATAC-Seq":       "ATAC-seq",
        "DNase-seq":      "DNase-seq",
        "Bisulfite-Seq":  "Bisulfite-seq",
    }
    return mapping.get(ag_class, "ChIP-seq")


def _genome_to_organism(ca_genome: str) -> str:
    """Return organism name from ChIP-Atlas UCSC genome string."""
    _GENOME_ORG = {
        "hg38": "Homo sapiens", "hg19": "Homo sapiens",
        "mm10": "Mus musculus", "mm9":  "Mus musculus",
        "rn6":  "Rattus norvegicus",
        "dm6":  "Drosophila melanogaster", "dm3": "Drosophila melanogaster",
        "ce11": "Caenorhabditis elegans",  "ce10": "Caenorhabditis elegans",
        "sacCer3": "Saccharomyces cerevisiae",
    }
    return _GENOME_ORG.get(ca_genome, "Homo sapiens")
