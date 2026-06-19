"""
biotrax/exporters/worksheet.py

Write a tidy generic metadata worksheet (CSV or TSV) from a pulled set of
Datasets and/or TrackFiles / SeqRuns.

Two modes
---------
  dataset-level (default): one row per Dataset — overview of the pulled set.
  file-level             : one row per TrackFile or SeqRun — useful for
                           building manifests or audit trails.

Public API
----------
write_worksheet(
    datasets         : list[Dataset],
    out_path         : Path | str,
    *,
    fmt              : str = "tsv",
    track_files      : list[TrackFile] | None = None,
    seq_runs         : list[SeqRun] | None = None,
    include_extra    : bool = False,
) -> Path

Column sets
-----------
Dataset worksheet columns (one row per dataset):
  source, dataset_id, target, assay, biosample, organism, genome,
  n_files, publication_doi, pmid, design_note, source_url, retrieved

TrackFile worksheet columns (when track_files provided — appended sheet):
  source, dataset_id, file_id, target, assay, biosample, genome,
  output_type, file_format, url, size_bytes, md5

SeqRun worksheet columns (when seq_runs provided — appended sheet):
  run_accession, study, sample, library_strategy, library_layout,
  instrument, read_count, organism, fastq_url_1, fastq_url_2
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import TYPE_CHECKING, Optional

if TYPE_CHECKING:
    from biotrax.core import Dataset, SeqRun, TrackFile

# Column definitions for each entity type
_DATASET_COLS = [
    "source", "dataset_id", "target", "assay", "biosample",
    "organism", "genome", "n_files", "publication_doi", "pmid",
    "design_note", "source_url", "retrieved",
]

_TRACKFILE_COLS = [
    "source", "dataset_id", "file_id", "target", "assay", "biosample",
    "genome", "output_type", "file_format", "url", "size_bytes", "md5",
]

_SEQRUN_COLS = [
    "run_accession", "study", "sample", "library_strategy", "library_layout",
    "instrument", "read_count", "organism", "fastq_url_1", "fastq_url_2",
]


def _dataset_row(ds: "Dataset") -> dict:
    d = ds.to_dict()
    return {col: d.get(col, "") for col in _DATASET_COLS}


def _trackfile_row(tf: "TrackFile") -> dict:
    d = tf.to_dict()
    # to_dict() replaces parent with dataset_id string — already what we want
    return {
        "source": d.get("source", ""),
        "dataset_id": d.get("dataset_id", ""),
        "file_id": d.get("file_id", ""),
        "target": d.get("target", ""),
        "assay": d.get("assay", ""),
        "biosample": d.get("biosample", ""),
        "genome": d.get("genome", ""),
        "output_type": d.get("output_type", ""),
        "file_format": d.get("file_format", ""),
        "url": d.get("url", ""),
        "size_bytes": d.get("size", "") if d.get("size") is not None else "",
        "md5": d.get("md5", "") or "",
    }


def _seqrun_row(run: "SeqRun") -> dict:
    urls = run.fastq_urls or []
    return {
        "run_accession": run.run_accession,
        "study": run.study or "",
        "sample": run.sample or "",
        "library_strategy": run.library_strategy or "",
        "library_layout": run.library_layout or "",
        "instrument": run.instrument or "",
        "read_count": run.read_count if run.read_count is not None else "",
        "organism": run.organism,
        "fastq_url_1": urls[0] if len(urls) >= 1 else "",
        "fastq_url_2": urls[1] if len(urls) >= 2 else "",
    }


def write_worksheet(
    datasets: "list[Dataset]",
    out_path: "Path | str",
    *,
    fmt: str = "tsv",
    track_files: "Optional[list[TrackFile]]" = None,
    seq_runs: "Optional[list[SeqRun]]" = None,
    include_extra: bool = False,
) -> Path:
    """
    Write a tidy metadata worksheet for a pulled set of BioTrax records.

    The primary output is a single flat file (CSV or TSV) with one row per
    Dataset.  When track_files or seq_runs are provided, they are appended
    as additional blocks (clearly separated by a blank line + section header
    in CSV/TSV so they are visible as sections in Excel / a text editor).

    Parameters
    ----------
    datasets      : list of Dataset objects (required; may be empty list)
    out_path      : output file path (.csv or .tsv)
    fmt           : "tsv" (default) or "csv"
    track_files   : optional list of TrackFile objects to include as a
                    second block after the dataset block
    seq_runs      : optional list of SeqRun objects to include as a
                    third block
    include_extra : if True, append dataset.extra dict contents as JSON
                    in an "extra_json" column (default False — keeps the
                    worksheet clean for non-power users)

    Returns
    -------
    Path to the written worksheet

    Notes
    -----
    - The worksheet is a plain flat file; for a multi-sheet Excel workbook
      see the ``descriptor.py`` or a future Excel exporter.
    - All None values are written as empty strings.
    - Rows are written in input order (no sorting applied here — caller
      may sort before passing).
    """
    if fmt not in ("tsv", "csv"):
        raise ValueError(f"fmt must be 'tsv' or 'csv', got {fmt!r}")

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    delimiter = "\t" if fmt == "tsv" else ","

    dataset_cols = _DATASET_COLS + (["extra_json"] if include_extra else [])

    with open(out_path, "w", newline="", encoding="utf-8") as fh:
        # --- Dataset block ---
        writer = csv.DictWriter(
            fh, fieldnames=dataset_cols, delimiter=delimiter, extrasaction="ignore"
        )
        writer.writeheader()
        for ds in datasets:
            row = _dataset_row(ds)
            if include_extra:
                import json
                row["extra_json"] = json.dumps(ds.extra) if ds.extra else ""
            writer.writerow(row)

        # --- TrackFile block (optional) ---
        if track_files:
            fh.write("\n")
            fh.write(f"# TrackFiles ({len(track_files)} records)\n")
            tf_writer = csv.DictWriter(
                fh, fieldnames=_TRACKFILE_COLS, delimiter=delimiter
            )
            tf_writer.writeheader()
            for tf in track_files:
                tf_writer.writerow(_trackfile_row(tf))

        # --- SeqRun block (optional) ---
        if seq_runs:
            fh.write("\n")
            fh.write(f"# SeqRuns ({len(seq_runs)} records)\n")
            sr_writer = csv.DictWriter(
                fh, fieldnames=_SEQRUN_COLS, delimiter=delimiter
            )
            sr_writer.writeheader()
            for run in seq_runs:
                sr_writer.writerow(_seqrun_row(run))

    return out_path
