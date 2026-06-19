"""
biotrax/exporters/nfcore_rnaseq.py

Write an nf-core/rnaseq-compatible samplesheet from SeqRun and/or Dataset
records, optionally with explicit local FASTQ paths.

nf-core/rnaseq samplesheet format (v3.x+)
------------------------------------------
Columns: sample, fastq_1, fastq_2, strandedness

  sample        : unique sample label (run_accession by default; override via
                  name_map or Dataset.biosample if available)
  fastq_1       : local path or ENA/HTTP URL to R1 (or SE) FASTQ
  fastq_2       : local path or ENA/HTTP URL to R2 FASTQ — empty for SE runs
  strandedness  : "auto" | "forward" | "reverse" | "unstranded"
                  Default "auto" — let nf-core's salmon/kallisto detect it.

Auto-detection logic
--------------------
  * A SeqRun is treated as PAIRED-END when library_layout.upper() == "PAIRED"
    AND fastq_urls has >= 2 entries (or a local_paths override supplies 2 paths).
  * If library_layout is None, we fall back to counting available URL/path slots.
  * local_paths (dict run_accession -> [path1] or [path1, path2]) takes
    precedence over fastq_urls for file resolution.

Public API
----------
write_nfcore_samplesheet(
    runs       : list[SeqRun],
    out_path   : Path | str,
    *,
    strandedness : str = "auto",
    local_paths  : dict[str, list[str | Path]] | None = None,
    name_map     : dict[str, str] | None = None,
    datasets     : list[Dataset] | None = None,
) -> Path
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import TYPE_CHECKING, Optional

if TYPE_CHECKING:
    from biotrax.core import Dataset, SeqRun


NFCORE_COLUMNS = ["sample", "fastq_1", "fastq_2", "strandedness"]

_VALID_STRANDEDNESS = {"auto", "forward", "reverse", "unstranded"}


def write_nfcore_samplesheet(
    runs: "list[SeqRun]",
    out_path: "Path | str",
    *,
    strandedness: str = "auto",
    local_paths: "Optional[dict[str, list[str | Path]]]" = None,
    name_map: "Optional[dict[str, str]]" = None,
    datasets: "Optional[list[Dataset]]" = None,
) -> Path:
    """
    Write an nf-core/rnaseq samplesheet CSV from a list of SeqRun objects.

    Parameters
    ----------
    runs         : list of SeqRun (must have fastq_urls populated, or
                   local_paths must supply paths for each run_accession)
    out_path     : output file path (.csv created/overwritten)
    strandedness : nf-core strandedness value — "auto" (default), "forward",
                   "reverse", or "unstranded"
    local_paths  : optional dict mapping run_accession -> [r1_path] or
                   [r1_path, r2_path].  When provided, local paths are
                   used *instead of* fastq_urls for that run.
    name_map     : optional dict mapping run_accession -> custom sample label.
                   Falls back to biosample (if run.parent is a Dataset and
                   its biosample is set) then run_accession.
    datasets     : optional list of Dataset objects; used only to enrich
                   the sample label with biosample when name_map is absent.

    Returns
    -------
    Path to the written samplesheet

    Notes
    -----
    - nf-core/rnaseq requires fastq_1 to be non-empty; rows with no FASTQ
      path at all are skipped and a warning is emitted to stderr.
    - For reproducibility the output rows are sorted by sample name.
    - The strandedness column must be one of the four allowed values;
      an invalid value raises ValueError.

    RELI/pipeline note
    ------------------
    This samplesheet feeds directly into ``nextflow run nf-core/rnaseq``
    with ``--input samplesheet.csv``.  Strandedness "auto" is recommended
    for novel datasets; set "reverse" for typical Illumina TruSeq stranded
    PE kits used in hESC / cardiomyocyte RNA-seq.
    """
    if strandedness not in _VALID_STRANDEDNESS:
        raise ValueError(
            f"strandedness={strandedness!r} is not valid. "
            f"Choose from {sorted(_VALID_STRANDEDNESS)}."
        )

    # Build biosample lookup from datasets list (if provided)
    _biosample_by_accession: dict[str, str] = {}
    if datasets:
        for ds in datasets:
            if ds.biosample and ds.dataset_id:
                _biosample_by_accession[ds.dataset_id] = ds.biosample

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    rows: list[dict] = []
    local_paths = local_paths or {}
    name_map = name_map or {}

    for run in runs:
        acc = run.run_accession

        # --- Resolve sample label ---
        if acc in name_map:
            sample_name = name_map[acc]
        elif run.sample and acc not in name_map:
            # prefer biosample from the parent Dataset
            parent_id = run.parent.dataset_id if run.parent else None
            biosample = (
                run.parent.biosample
                if run.parent and getattr(run.parent, "biosample", None)
                else _biosample_by_accession.get(parent_id or "", None)
            )
            # Use biosample only if it is informative (not a bare accession)
            if biosample and not biosample.startswith(("SRS", "ERS", "SAMN")):
                sample_name = f"{biosample}_{acc}"
            else:
                sample_name = acc
        else:
            sample_name = acc

        # --- Resolve FASTQ paths ---
        if acc in local_paths:
            paths = [str(p) for p in local_paths[acc]]
            r1 = paths[0] if len(paths) >= 1 else ""
            r2 = paths[1] if len(paths) >= 2 else ""
        else:
            urls = run.fastq_urls or []
            r1 = urls[0] if len(urls) >= 1 else ""
            r2 = urls[1] if len(urls) >= 2 else ""

        # Skip rows with no fastq_1 — nf-core will reject them
        if not r1:
            import sys
            print(
                f"[BioTrax/nfcore_rnaseq] WARNING: {acc} has no fastq_1 path — "
                "skipped from samplesheet.",
                file=sys.stderr,
            )
            continue

        # --- Auto-detect paired-end vs single-end ---
        # Explicit library_layout takes precedence; fall back to url count.
        layout = (run.library_layout or "").upper()
        if layout == "SINGLE":
            r2 = ""  # force SE even if two URLs exist
        elif layout == "PAIRED":
            pass  # r2 already set above
        else:
            # No layout info: infer from available paths
            pass  # r2 = "" already if only one URL

        rows.append({
            "sample": sample_name,
            "fastq_1": r1,
            "fastq_2": r2,
            "strandedness": strandedness,
        })

    # Sort by sample name for deterministic output
    rows.sort(key=lambda r: r["sample"])

    with open(out_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=NFCORE_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    return out_path
