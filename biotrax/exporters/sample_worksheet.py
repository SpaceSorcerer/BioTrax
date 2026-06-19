"""
biotrax/exporters/sample_worksheet.py

Write a generic tidy sample worksheet (CSV/TSV) from Datasets and their files.

Public API
----------
write_sample_worksheet(
    datasets: list[Dataset],
    out_path: Path | str,
    *,
    fmt: str = "tsv",
    include_files: bool = True,
) -> Path
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from biotrax.core import Dataset


def write_sample_worksheet(
    datasets: "list[Dataset]",
    out_path: "Path | str",
    *,
    fmt: str = "tsv",
    include_files: bool = True,
) -> Path:
    """
    Write a tidy sample worksheet from a list of Datasets.

    Parameters
    ----------
    datasets      : list of Dataset objects
    out_path      : output file path
    fmt           : "tsv" (default) or "csv"
    include_files : if True, one row per file (long form); else one row per dataset

    Returns
    -------
    Path to written file
    """
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    delimiter = "\t" if fmt == "tsv" else ","
    cols = [
        "source", "dataset_id", "target", "assay", "biosample",
        "organism", "genome", "n_files", "publication_doi", "pmid",
        "design_note", "source_url", "retrieved",
    ]

    with open(out_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter=delimiter,
                                extrasaction="ignore")
        writer.writeheader()
        for ds in datasets:
            writer.writerow(ds.to_dict())

    return out_path
