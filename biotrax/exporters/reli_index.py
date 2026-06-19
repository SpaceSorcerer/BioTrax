"""
biotrax/exporters/reli_index.py

Write an RBP-RELI / TF-RELI library index from downloaded TrackFiles.

RELI .index format
------------------
The canonical RELI library index is a **tab-delimited file, no header**, where
each line is:

    <track_name>\\t<local_file_path>

Brian's existing RELI pipeline reads only these two columns; the track_name
is the unique key used throughout permutation testing and result reporting.

This module writes the minimal two-column format that RELI itself consumes
(``write_reli_index``), plus a richer annotated index with full provenance
columns that is human-readable and can be loaded by downstream tools
(``write_reli_index_annotated``).

Annotated index columns (tab-separated, WITH header)
------------------------------------------------------
  track_name  : unique identifier — "<TARGET>_<BIOSAMPLE>_<SOURCE>_<FILE_ID>"
  file_path   : absolute local path to the BED/narrowPeak file
  target      : protein / TF target (e.g. "QKI", "CTCF")
  source      : BioTrax source (e.g. "ENCODE", "GEO", "ChIP-Atlas", "ReMap")
  assay       : assay type (e.g. "eCLIP", "ChIP-seq")
  genome      : genome assembly (e.g. "GRCh38")

Track name construction rule (documented + deterministic)
----------------------------------------------------------
  Parts: [target, biosample, source, file_id]
  Each part: strip whitespace, replace (/\\\\space) → '_', uppercase safe chars.
  Joined with '_'.
  Characters not in [A-Za-z0-9_.-] replaced with '_'.
  Consecutive underscores collapsed to one.
  Truncated to 120 characters.

This mirrors the naming convention used in Brian's existing prom50/prom60
CLIP-seq library indexes (e.g. "QKI_K562_ENCODE_ENCFF001QKI").

Public API
----------
write_reli_index(
    files       : list[TrackFile],
    local_paths : list[Path | str],
    out_path    : Path | str,
) -> Path

write_reli_index_annotated(
    files       : list[TrackFile],
    local_paths : list[Path | str],
    out_path    : Path | str,
) -> Path

track_name_for(tf: TrackFile) -> str   (also exported for use in other modules)
"""

from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from biotrax.core import TrackFile

# Annotated index columns
RELI_ANNOTATED_COLS = [
    "track_name", "file_path", "target", "source", "assay", "genome",
]

_MAX_TRACK_NAME = 120


def track_name_for(tf: "TrackFile") -> str:
    """
    Construct a deterministic RELI track name for a TrackFile.

    Format: <TARGET>_<BIOSAMPLE>_<SOURCE>_<FILE_ID>
    Safe characters: [A-Za-z0-9_.-]; everything else → '_'.
    Consecutive underscores collapsed; truncated to 120 chars.

    Parameters
    ----------
    tf : TrackFile

    Returns
    -------
    str — RELI-compatible track name
    """
    parts = [
        tf.target or "unknown",
        tf.biosample or "unknown",
        tf.source or "unknown",
        tf.file_id or "unknown",
    ]
    raw = "_".join(
        p.strip().replace(" ", "_").replace("/", "_").replace("\\", "_")
        for p in parts
    )
    # Replace non-safe chars with _
    safe = re.sub(r"[^A-Za-z0-9_.\-]", "_", raw)
    # Collapse consecutive underscores
    safe = re.sub(r"_{2,}", "_", safe)
    # Strip leading/trailing underscores
    safe = safe.strip("_")
    return safe[:_MAX_TRACK_NAME]


def write_reli_index(
    files: "list[TrackFile]",
    local_paths: "list[Path | str]",
    out_path: "Path | str",
) -> Path:
    """
    Write a minimal two-column RELI library index (no header).

    This is the format consumed by the RELI binary directly:
        <track_name>\\t<local_file_path>

    Parameters
    ----------
    files       : list of TrackFile objects (metadata source)
    local_paths : list of local Paths parallel to ``files``
    out_path    : output .index file path

    Returns
    -------
    Path to the written index

    Notes
    -----
    - Rows where local_paths[i] is empty/None are skipped.
    - track_name follows the documented rule in track_name_for().
    - For RELI promiscuity-masking pipelines, add masking *after* building
      this index using the standard RELI promiscuity filter step.
    """
    if len(files) != len(local_paths):
        raise ValueError(
            f"files ({len(files)}) and local_paths ({len(local_paths)}) "
            "must have the same length."
        )

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        for tf, lp in zip(files, local_paths):
            lp = Path(lp) if lp else None
            if not lp:
                continue
            name = track_name_for(tf)
            fh.write(f"{name}\t{lp}\n")

    return out_path


def write_reli_index_annotated(
    files: "list[TrackFile]",
    local_paths: "list[Path | str]",
    out_path: "Path | str",
) -> Path:
    """
    Write a richer annotated RELI index (TSV with header).

    Columns: track_name, file_path, target, source, assay, genome

    This format is human-readable and loadable as a pandas DataFrame for
    post-processing (filtering by target, genome, assay, etc.) before
    passing the minimal two-column version to the RELI binary.

    Parameters
    ----------
    files       : list of TrackFile objects
    local_paths : list of local Paths parallel to ``files``
    out_path    : output .tsv file path

    Returns
    -------
    Path to the written annotated index
    """
    if len(files) != len(local_paths):
        raise ValueError(
            f"files ({len(files)}) and local_paths ({len(local_paths)}) "
            "must have the same length."
        )

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=RELI_ANNOTATED_COLS, delimiter="\t")
        writer.writeheader()
        for tf, lp in zip(files, local_paths):
            lp = Path(lp) if lp else None
            if not lp:
                continue
            from biotrax.core import normalize_genome
            writer.writerow({
                "track_name": track_name_for(tf),
                "file_path": str(lp),
                "target": tf.target or "",
                "source": tf.source or "",
                "assay": tf.assay or "",
                "genome": normalize_genome(tf.genome),
            })

    return out_path
