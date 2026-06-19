"""
biotrax/sources/remap.py — ReMap adapter.

ReMap2022 (https://remap.univ-amu.fr) is a database of transcriptional
regulator peaks derived from curated ChIP-seq, ChIP-exo and DAP-seq
experiments in Human, Mouse, Fly and Arabidopsis.  It is the primary
source for TF-RELI ChIP peak libraries.

Real API (verified 2026-06-19)
-------------------------------
Base URL : https://remap2022.univ-amu.fr/api/v1
Swagger  : https://remap.univ-amu.fr:98/  (uses ./swagger_api_remap.yaml)

Key endpoints used by this adapter:

  GET /datasets/findByTarget/target={tf}&taxid={taxid}
    -> dict keyed by TF name; value has:
       target, species, aliases, web_link, bed_url (per-TF bulk BED),
       count_datasets, datasets (list of per-experiment records)

  GET /advancedQuery/target={tf}&biotype={biotype}&taxid={taxid}
    -> dict keyed by "{tf} in {biotype}"; value adds bed_url_target,
       bed_url_biotype (per-biotype bulk BED), filtered dataset list

  GET /datasets/findByBiotype/biotype={biosample}&taxid={taxid}
    -> dict keyed by biotype name; value is TF->datasets mapping

  GET /list/targets/taxid={taxid}
    -> {"species": ..., "count_targets": N, "targets": [{"target_name": ..., "count_datasets": N}, ...]}

  GET /info/byTarget/target={tf}&taxid={taxid}
    -> {"target", "species", "informations": {"full_name", "description", ...}}

  GET /datasets/findByExperiment/experiment={accession}&taxid={taxid}
    -> experiment-level lookup (GEO/ENCODE accession)

Dataset naming convention:
  "{GEO_accession}.{TF}.{biotype}_{modification}"
  e.g. "GSE78113.CTCF.MCF-7_HYPOXIA"

BED URL patterns:
  Per-TF bulk  : http://remap.univ-amu.fr/storage/remap2022/hg38/MACS2/TF/{TF}/remap2022_{TF}_all_macs2_hg38_v1_0.bed.gz
  Per-biotype  : http://remap.univ-amu.fr/storage/remap2022/hg38/MACS2/BIOTYPE/{biotype}/remap2022_{biotype}_all_macs2_hg38_v1_0.bed.gz
  Per-dataset  : http://remap.univ-amu.fr/storage/remap2022/hg38/MACS2/DATASET/{dataset_name}.bed.gz

NOTE on HTTP 401 from ReMap:
  The API returns HTTP 401 for "not found" (no authentication is required or
  used).  This adapter treats 401 as "no results" rather than an error.

Note on genome:
  ReMap2022 only provides hg38 (GRCh38) for human.  This adapter always
  reports genome as "GRCh38".  Non-human species use different taxids.

Publication:
  ReMap 2022 — DOI: 10.1093/nar/gkab996 / PMID: 34747468
"""

from __future__ import annotations

import re
from typing import Any, Optional
from datetime import date

from biotrax.core import Dataset, TrackFile, normalize_genome, BioTraxHTTPClient
from biotrax.sources.base import SourceAdapter

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

REMAP_API_BASE = "https://remap2022.univ-amu.fr/api/v1"

# Human taxid; the only one we support by default (human/GRCh38 first).
TAXID_HUMAN = 9606

# Organism->taxid mapping for species override support.
_ORGANISM_TAXID: dict[str, int] = {
    "homo sapiens": 9606,
    "human": 9606,
    "mus musculus": 10090,
    "mouse": 10090,
    "drosophila melanogaster": 7227,
    "fly": 7227,
    "arabidopsis thaliana": 3702,
}

# Genome label ReMap uses per species (for the storage URL).
_TAXID_GENOME_LABEL: dict[int, str] = {
    9606: "hg38",
    10090: "mm10",
    7227: "dm6",
    3702: "tair10",
}

# ReMap 2022 publication (pre-validated).
REMAP_DOI  = "10.1093/nar/gkab996"
REMAP_PMID = "34747468"


# ---------------------------------------------------------------------------
# Helper
# ---------------------------------------------------------------------------

def _taxid_for_organism(organism: str) -> int:
    """Return NCBI taxid for a given organism string (case-insensitive)."""
    return _ORGANISM_TAXID.get(organism.strip().lower(), TAXID_HUMAN)


def _genome_label_for_taxid(taxid: int) -> str:
    """Return ReMap's internal genome label for a taxid (e.g. 'hg38')."""
    return _TAXID_GENOME_LABEL.get(taxid, "hg38")


def _normalize_genome_for_remap(taxid: int) -> str:
    """Return the BioTrax-canonical genome string for a ReMap taxid."""
    label = _genome_label_for_taxid(taxid)
    return normalize_genome(label)


def _dataset_name_to_accession(dataset_name: str) -> str:
    """
    Extract the source experiment accession from a ReMap dataset_name.

    ReMap dataset names follow "{ACCESSION}.{TF}.{BIOTYPE}" convention.
    Examples:
        "GSE78113.CTCF.MCF-7_HYPOXIA"  -> "GSE78113"
        "ENCSR126YEB.CTCF.K562"         -> "ENCSR126YEB"
    """
    return dataset_name.split(".")[0] if "." in dataset_name else dataset_name


def _parse_biotype(dataset_name: str) -> Optional[str]:
    """Extract biotype from dataset_name (part after second dot, before _mod)."""
    parts = dataset_name.split(".")
    if len(parts) >= 3:
        # Third part may be "MCF-7_HYPOXIA" — strip modification suffix
        bio_and_mod = parts[2]
        return bio_and_mod.split("_")[0] if "_" in bio_and_mod else bio_and_mod
    return None


def _remap_is_not_found(status_code: int, data: Any) -> bool:
    """
    ReMap returns HTTP 401 (not 404) when a query matches nothing.
    Check for that pattern vs. a real auth failure (which doesn't happen on
    this public API).
    """
    if status_code == 401:
        return True
    if isinstance(data, dict) and "error" in data:
        return True
    return False


# ---------------------------------------------------------------------------
# Adapter
# ---------------------------------------------------------------------------

class RemapAdapter(SourceAdapter):
    """
    BioTrax adapter for ReMap2022 — transcriptional regulator ChIP-seq peaks.

    Capabilities
    ------------
    search     : by TF target name, biosample (biotype), organism
    list_files : returns the per-TF bulk BED + all individual dataset BEDs
    download   : direct download URLs provided for every BED file

    Supported filters
    -----------------
    tf              : alias for `target` (TF/protein name)
    biotype         : alias for `biosample` (cell line / tissue)
    taxid           : NCBI taxid override (default 9606=human)
    include_datasets: "true"/"false" — include per-experiment BEDs in results
                      (default: true)
    dataset_source  : filter datasets by source ("GEO", "ENCODE", "ENA")
    modification    : filter by biotype modification (e.g. "HYPOXIA", "")

    Ignored filters (reported transparently)
    -----------------------------------------
    assay — ReMap is exclusively ChIP-seq/ChIP-exo/DAP-seq; assay is implicit.
    lab   — not exposed by ReMap API.
    """

    name = "ReMap"
    description = (
        "ReMap2022: curated ChIP-seq transcriptional regulator peaks "
        "(human hg38 default). Per-TF bulk BED + per-experiment dataset BEDs."
    )
    supported_filters = [
        "tf",
        "biotype",
        "taxid",
        "include_datasets",
        "dataset_source",
        "modification",
    ]
    capabilities = {"search", "list_files", "download"}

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
        Search ReMap for TF datasets.

        Routing logic
        -------------
        - `raw_query` : treated as a TF name (overrides `target`).
        - `target` only : calls /datasets/findByTarget/target={tf}&taxid={taxid}
        - `target` + `biosample` : calls /advancedQuery/target={tf}&biotype={biosample}&taxid={taxid}
        - `biosample` only : calls /datasets/findByBiotype/biotype={biosample}&taxid={taxid}
          (returns one Dataset per unique TF found in that biosample)
        - Neither : returns up to `limit` TF entries from /list/targets/taxid={taxid}
          as lightweight Dataset stubs (no individual dataset details; fast).

        Returns one Dataset per TF (not per individual dataset/experiment).
        To expand to individual experiments, call list_files(dataset).
        """
        filters = filters or {}
        ignored = self._extract_ignored(filters, self.supported_filters)

        # Assay is implicit (all ChIP-seq) — always ignore it and note why.
        if assay and "assay" not in ignored:
            ignored.append(
                "assay (ReMap contains only ChIP-seq/ChIP-exo/DAP-seq; "
                "assay filter not needed)"
            )

        # Resolve effective target + biosample from filters/params
        effective_target = raw_query or filters.get("tf") or target
        effective_biosample = filters.get("biotype") or biosample
        taxid = int(filters.get("taxid", _taxid_for_organism(organism)))
        norm_genome = _normalize_genome_for_remap(taxid)
        include_ds = str(filters.get("include_datasets", "true")).lower() != "false"
        ds_source_filter = filters.get("dataset_source", "").upper() or None
        mod_filter = filters.get("modification", None)

        # ---- dispatch to correct endpoint ----
        if effective_target and effective_biosample:
            datasets = self._search_target_biotype(
                effective_target, effective_biosample, taxid,
                norm_genome, ignored, include_ds, limit,
                ds_source_filter, mod_filter,
            )
        elif effective_target:
            datasets = self._search_by_target(
                effective_target, taxid,
                norm_genome, ignored, include_ds, limit,
                ds_source_filter, mod_filter,
            )
        elif effective_biosample:
            datasets = self._search_by_biotype(
                effective_biosample, taxid,
                norm_genome, ignored, limit,
            )
        else:
            datasets = self._list_all_targets(
                taxid, norm_genome, ignored, limit,
            )

        return datasets

    # ------------------------------------------------------------------
    # list_files()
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
        Return downloadable BED files for a ReMap TF Dataset.

        For a given Dataset (TF target), returns:
        1. The per-TF bulk BED (all experiments merged, deduplicated).
        2. All individual per-experiment dataset BEDs (if the Dataset was
           fetched with include_datasets=true).

        If the Dataset was fetched from list_all_targets (no detail), this
        method re-fetches the full TF record to get the individual dataset BEDs.

        Parameters
        ----------
        dataset_or_id : Dataset from search(), or a plain TF name string.
        output_type   : optional filter; ReMap only has "peaks" — ignored
                        with a note if something else is passed.
        file_format   : optional filter; all ReMap files are "bed" (gzipped).
        genome        : optional genome filter; ReMap is hg38-only for human.
        """
        # Accept either a Dataset object or a plain TF name string.
        if isinstance(dataset_or_id, Dataset):
            ds = dataset_or_id
            tf_name = ds.target or ds.dataset_id
            taxid = int(ds.extra.get("taxid", TAXID_HUMAN))
        else:
            tf_name = str(dataset_or_id)
            taxid = TAXID_HUMAN
            ds = None

        norm_genome = _normalize_genome_for_remap(taxid)

        # Apply genome filter — ReMap is hg38-only for human.
        if genome:
            req_genome = normalize_genome(genome)
            if req_genome != norm_genome:
                # Different genome requested — return nothing (no match).
                return []

        # Apply output_type filter — ReMap only has peaks.
        if output_type and output_type.lower() not in ("peaks", "peak"):
            # No other output_type exists in ReMap.
            return []

        # Apply file_format filter — everything is bed / bed.gz.
        if file_format and file_format.lower() not in ("bed", "bed.gz", "gz"):
            return []

        # Fetch from API if we don't already have detailed data.
        raw_data = None
        if ds is not None and ds.extra.get("_remap_raw"):
            raw_data = ds.extra["_remap_raw"]
        else:
            raw_data = self._fetch_by_target(tf_name, taxid)

        if not raw_data:
            return []

        files: list[TrackFile] = []

        # 1. Per-TF (or per-biotype) bulk BED.
        bulk_url = raw_data.get("bed_url", "")
        if bulk_url:
            genome_label = _genome_label_for_taxid(taxid)
            bulk_file_id = (
                f"remap2022_{tf_name}_all_macs2_{genome_label}_bulk"
                if tf_name
                else f"remap2022_bulk_{genome_label}"
            )
            files.append(TrackFile(
                source="ReMap",
                dataset_id=ds.dataset_id if ds else f"remap2022_{tf_name}_{genome_label}",
                file_id=bulk_file_id,
                target=tf_name or None,
                assay="ChIP-seq",
                biosample=ds.biosample if ds else None,
                genome=norm_genome,
                output_type="peaks",
                file_format="bed.gz",
                url=bulk_url,
                size=None,
                md5=None,
                parent=ds,
            ))

        # 2. Individual per-experiment dataset BEDs.
        for entry in raw_data.get("datasets", []):
            ds_name = entry.get("dataset_name", "")
            ds_url = entry.get("bed_url", "")
            if not ds_url:
                continue

            # Biotype search uses "biotype_name"; target search uses "biotype_name" too.
            # The biotype-level search returns "target_name" per entry instead.
            entry_tf = entry.get("target_name") or tf_name
            biosample_val = entry.get("biotype_name") or _parse_biotype(ds_name)
            mod = entry.get("biotype_modification", "")
            biosample_full = (
                f"{biosample_val}_{mod}" if mod else biosample_val
            ) if biosample_val else (ds.biosample if ds else None)

            files.append(TrackFile(
                source="ReMap",
                dataset_id=ds_name,
                file_id=ds_name,
                target=entry_tf,
                assay="ChIP-seq",
                biosample=biosample_full,
                genome=norm_genome,
                output_type="peaks",
                file_format="bed.gz",
                url=ds_url,
                size=None,
                md5=None,
                parent=ds,
            ))

        return files

    # ------------------------------------------------------------------
    # Internal search helpers
    # ------------------------------------------------------------------

    def _fetch_by_target(self, tf: str, taxid: int, *, fetch_info: bool = True) -> Optional[dict]:
        """
        Call /datasets/findByTarget and return the raw TF data dict,
        or None if not found.

        If `fetch_info` is True, also calls /info/byTarget to get the
        full_name + description for `design_note`, and merges the
        `informations` key into the returned dict.
        """
        url = f"{REMAP_API_BASE}/datasets/findByTarget/target={tf}&taxid={taxid}"
        try:
            resp = self._client.get(url, headers={"Accept": "application/json"})
        except Exception:
            return None
        if _remap_is_not_found(resp.status_code, resp.json() if resp.content else {}):
            return None
        data = resp.json()
        raw = data.get(tf)
        if raw is None:
            return None

        # Enrich with info/byTarget if requested (adds informations + external_IDs)
        if fetch_info:
            try:
                info_url = f"{REMAP_API_BASE}/info/byTarget/target={tf}&taxid={taxid}"
                info_resp = self._client.get(info_url, headers={"Accept": "application/json"})
                if info_resp.status_code == 200:
                    info_data = info_resp.json()
                    raw["informations"] = info_data.get("informations", {})
                    raw["external_IDs"] = info_data.get("external_IDs", {})
                    raw["classification"] = info_data.get("classification", {})
            except Exception:
                pass  # Info enrichment is optional — proceed without it

        return raw

    def _search_by_target(
        self,
        tf: str,
        taxid: int,
        norm_genome: str,
        ignored: list[str],
        include_ds: bool,
        limit: int,
        ds_source_filter: Optional[str],
        mod_filter: Optional[str],
    ) -> list[Dataset]:
        """Search by TF target name."""
        raw = self._fetch_by_target(tf, taxid)
        if not raw:
            return []

        datasets = self._raw_to_datasets(
            tf, [raw], taxid, norm_genome, ignored,
            include_ds, ds_source_filter, mod_filter,
        )
        return datasets[:limit]

    def _search_target_biotype(
        self,
        tf: str,
        biosample: str,
        taxid: int,
        norm_genome: str,
        ignored: list[str],
        include_ds: bool,
        limit: int,
        ds_source_filter: Optional[str],
        mod_filter: Optional[str],
    ) -> list[Dataset]:
        """Search by TF + biotype using /advancedQuery."""
        url = (
            f"{REMAP_API_BASE}/advancedQuery/"
            f"target={tf}&biotype={biosample}&taxid={taxid}"
        )
        try:
            resp = self._client.get(url, headers={"Accept": "application/json"})
        except Exception:
            return []
        data = resp.json()
        if _remap_is_not_found(resp.status_code, data):
            return []

        # advancedQuery key is "{tf} in {biosample}"
        composite_key = f"{tf} in {biosample}"
        raw = data.get(composite_key) or (
            list(data.values())[0] if data else None
        )
        if not raw:
            return []

        datasets = self._raw_to_datasets(
            tf, [raw], taxid, norm_genome, ignored,
            include_ds, ds_source_filter, mod_filter,
            biosample_override=biosample,
        )
        return datasets[:limit]

    def _search_by_biotype(
        self,
        biosample: str,
        taxid: int,
        norm_genome: str,
        ignored: list[str],
        limit: int,
    ) -> list[Dataset]:
        """
        Search by biosample only via /datasets/findByBiotype.

        The response is keyed by biotype name and contains:
          {biotype: {"biotype", "bed_url", "count_datasets", "datasets": [...]}}

        Returns one Dataset representing the biotype-level entry (the per-biotype
        bulk BED + all individual experiment BEDs in that biosample).
        """
        url = (
            f"{REMAP_API_BASE}/datasets/findByBiotype/"
            f"biotype={biosample}&taxid={taxid}"
        )
        try:
            resp = self._client.get(url, headers={"Accept": "application/json"})
        except Exception:
            return []
        data = resp.json()
        if _remap_is_not_found(resp.status_code, data):
            return []

        # Response is keyed by biotype name.
        biotype_data = data.get(biosample)
        if not biotype_data:
            biotype_data = list(data.values())[0] if data else None
        if not biotype_data:
            return []

        bulk_url = biotype_data.get("bed_url", "")
        n_total = biotype_data.get("count_datasets", 0)
        datasets_raw = biotype_data.get("datasets", [])
        n_files = (1 if bulk_url else 0) + len(datasets_raw)

        # Build a Dataset representing this biotype (target=None, biosample=biosample).
        genome_label = _genome_label_for_taxid(taxid)
        dataset_id = f"remap2022_{biosample}_{genome_label}_biotype"
        web_link = biotype_data.get("web_link", "")
        org_map = {9606: "Homo sapiens", 10090: "Mus musculus",
                   7227: "Drosophila melanogaster", 3702: "Arabidopsis thaliana"}
        organism = org_map.get(taxid, "Homo sapiens")

        design_note = (
            f"ReMap2022 ChIP-seq peaks from {n_total} experiments in "
            f"{biosample} ({organism}). Per-biotype bulk BED + individual dataset BEDs."
        )

        extra = {
            "taxid": taxid,
            "count_datasets": n_total,
            "bulk_bed_url": bulk_url,
            "_remap_raw": {
                "bed_url": bulk_url,
                "datasets": datasets_raw[:limit],
            },
        }

        ds = Dataset(
            source="ReMap",
            dataset_id=dataset_id,
            target=None,
            assay="ChIP-seq",
            biosample=biosample,
            organism=organism,
            genome=norm_genome,
            n_files=n_files,
            publication_doi=REMAP_DOI,
            pmid=REMAP_PMID,
            design_note=design_note,
            source_url=web_link,
            retrieved=date.today().isoformat(),
            extra=extra,
            ignored_filters=list(ignored),
        )
        return [ds]

    def _list_all_targets(
        self,
        taxid: int,
        norm_genome: str,
        ignored: list[str],
        limit: int,
    ) -> list[Dataset]:
        """
        No query params given — return lightweight stubs for all TFs.

        Uses /list/targets/taxid={taxid}.  Returns Dataset stubs without
        individual experiment detail (fast; use list_files() to expand).
        """
        url = f"{REMAP_API_BASE}/list/targets/taxid={taxid}"
        try:
            resp = self._client.get(url, headers={"Accept": "application/json"})
        except Exception:
            return []
        data = resp.json()
        if _remap_is_not_found(resp.status_code, data):
            return []

        targets = data.get("targets", [])
        results: list[Dataset] = []
        for entry in targets[:limit]:
            tf_name = entry.get("target_name", "")
            n_ds = entry.get("count_datasets", 0)
            if not tf_name:
                continue

            ds = self._make_dataset(
                tf=tf_name,
                taxid=taxid,
                norm_genome=norm_genome,
                n_files=n_ds,
                ignored=ignored,
                biosample=None,
                bed_url=None,
                raw_data=entry,
            )
            results.append(ds)

        return results

    # ------------------------------------------------------------------
    # Dataset construction helpers
    # ------------------------------------------------------------------

    def _raw_to_datasets(
        self,
        tf: str,
        raw_list: list[dict],
        taxid: int,
        norm_genome: str,
        ignored: list[str],
        include_ds: bool,
        ds_source_filter: Optional[str],
        mod_filter: Optional[str],
        biosample_override: Optional[str] = None,
    ) -> list[Dataset]:
        """
        Convert a list of raw TF-level dicts from the ReMap API into Dataset objects.

        Each dict corresponds to one TF (possibly filtered to a biotype via
        advancedQuery).  Returns one Dataset per TF dict.
        """
        results: list[Dataset] = []
        for raw in raw_list:
            if not raw:
                continue

            bulk_url = raw.get("bed_url") or raw.get("bed_url_target", "")
            biosample = biosample_override or None

            # Filter individual datasets if requested
            datasets_raw = raw.get("datasets", [])
            if ds_source_filter:
                datasets_raw = [
                    d for d in datasets_raw
                    if d.get("dataset_source", "").upper() == ds_source_filter
                ]
            if mod_filter is not None:
                datasets_raw = [
                    d for d in datasets_raw
                    if d.get("biotype_modification", "") == mod_filter
                ]
            if not include_ds:
                datasets_raw = []

            # Total file count: bulk BED (1) + individual datasets
            n_files = (1 if bulk_url else 0) + len(datasets_raw)

            # Build design note from species + TF description
            info_desc = raw.get("informations", {})
            if isinstance(info_desc, dict):
                full_name = info_desc.get("full_name", "")
                desc_text = info_desc.get("description", "")
                design_note = None
                if full_name:
                    design_note = f"ReMap2022 ChIP-seq peaks for {tf} ({full_name}). "
                    if desc_text:
                        # Truncate long descriptions to ~200 chars
                        design_note += desc_text[:200].rstrip()
                        if len(desc_text) > 200:
                            design_note += "..."
            else:
                design_note = None

            ds = self._make_dataset(
                tf=tf,
                taxid=taxid,
                norm_genome=norm_genome,
                n_files=n_files,
                ignored=list(ignored),  # copy; one per Dataset
                biosample=biosample,
                bed_url=bulk_url,
                raw_data=raw,
                datasets_raw=datasets_raw if include_ds else [],
                design_note=design_note,
            )
            results.append(ds)

        return results

    def _make_dataset(
        self,
        tf: str,
        taxid: int,
        norm_genome: str,
        n_files: int,
        ignored: list[str],
        biosample: Optional[str],
        bed_url: Optional[str],
        raw_data: dict,
        datasets_raw: Optional[list[dict]] = None,
        design_note: Optional[str] = None,
    ) -> Dataset:
        """Construct a BioTrax Dataset from ReMap raw data."""
        # dataset_id: use the per-TF canonical ID (e.g. "remap2022_CTCF_hg38")
        # For list stubs we don't have a bed_url yet.
        genome_label = _genome_label_for_taxid(taxid)
        dataset_id = f"remap2022_{tf}_{genome_label}"

        # source_url: the ReMap target page
        web_link = raw_data.get("web_link") or raw_data.get("web_link_target") or (
            f"https://remap.univ-amu.fr/target_page/{tf}:{taxid}"
        )

        # Store raw data for list_files() reuse (avoid double API call)
        extra: dict = {
            "taxid": taxid,
            "aliases": raw_data.get("aliases", []),
            "count_datasets": raw_data.get("count_datasets", 0),
            "bulk_bed_url": bed_url or "",
        }
        if datasets_raw:
            extra["_remap_raw"] = {
                "bed_url": bed_url,
                "datasets": datasets_raw,
                **{k: v for k, v in raw_data.items() if k not in ("datasets",)},
            }
        else:
            extra["_remap_raw"] = raw_data if raw_data else {}

        # organism from taxid
        org_map = {9606: "Homo sapiens", 10090: "Mus musculus",
                   7227: "Drosophila melanogaster", 3702: "Arabidopsis thaliana"}
        organism = org_map.get(taxid, "Homo sapiens")

        return Dataset(
            source="ReMap",
            dataset_id=dataset_id,
            target=tf,
            assay="ChIP-seq",
            biosample=biosample,
            organism=organism,
            genome=norm_genome,
            n_files=n_files,
            publication_doi=REMAP_DOI,
            pmid=REMAP_PMID,
            design_note=design_note,
            source_url=web_link,
            retrieved=date.today().isoformat(),
            extra=extra,
            ignored_filters=ignored,
        )
