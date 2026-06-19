"""
biotrax/exporters/nfcore_samplesheet.py

Write an nf-core/rnaseq-compatible samplesheet from a list of SeqRun objects.

Public API
----------
write_nfcore_samplesheet(
    runs: list[SeqRun],
    out_path: Path | str,
    *,
    strandedness: str = "auto",
) -> Path

Columns: sample, fastq_1, fastq_2, strandedness
  - sample      : run_accession (or biosample if available)
  - fastq_1     : local path or ENA URL to R1 FASTQ
  - fastq_2     : local path or ENA URL to R2 FASTQ (empty for SE)
  - strandedness: "auto" | "forward" | "reverse" | "unstranded"
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from biotrax.core import SeqRun


def write_nfcore_samplesheet(
    runs: "list[SeqRun]",
    out_path: "Path | str",
    *,
    strandedness: str = "auto",
) -> Path:
    """
    Write an nf-core/rnaseq samplesheet CSV from a list of SeqRun objects.

    Parameters
    ----------
    runs         : list of SeqRun (must have fastq_urls populated)
    out_path     : output file path (will be created/overwritten)
    strandedness : nf-core strandedness value (default "auto" — let nf-core detect)

    Returns
    -------
    Path to the written samplesheet

    Notes
    -----
    - For PAIRED-END runs, fastq_urls[0]=R1, fastq_urls[1]=R2.
    - For SINGLE-END runs, fastq_2 is left empty.
    - Sample name = run_accession; override downstream as needed.
    """
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with open(out_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["sample", "fastq_1", "fastq_2", "strandedness"])
        for run in runs:
            urls = run.fastq_urls or []
            r1 = urls[0] if len(urls) > 0 else ""
            r2 = urls[1] if len(urls) > 1 else ""
            writer.writerow([run.run_accession, r1, r2, strandedness])

    return out_path
