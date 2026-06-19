"""
biotrax/exporters/ — pipeline-integration exporters.

After downloading, BioTrax can emit ready-to-run pipeline inputs:

Exporters
---------
nfcore_rnaseq.py      nf-core/rnaseq samplesheet (sample,fastq_1,fastq_2,strandedness)
reli_index.py         RBP-RELI / TF-RELI library index (.index format, minimal + annotated)
worksheet.py          Generic tidy CSV/TSV metadata worksheet for any pulled set
descriptor.py         Rich human-readable README writer (per-dataset + set-level)

Legacy shims (kept for backwards compatibility)
-----------------------------------------------
nfcore_samplesheet.py     original minimal samplesheet writer
sample_worksheet.py       original dataset-only worksheet writer

Usage
-----
>>> from biotrax.exporters.nfcore_rnaseq import write_nfcore_samplesheet
>>> from biotrax.exporters.reli_index import write_reli_index, write_reli_index_annotated
>>> from biotrax.exporters.worksheet import write_worksheet
>>> from biotrax.exporters.descriptor import write_dataset_readme, write_set_readme
"""

from biotrax.exporters.nfcore_rnaseq import write_nfcore_samplesheet
from biotrax.exporters.reli_index import (
    write_reli_index,
    write_reli_index_annotated,
    track_name_for,
)
from biotrax.exporters.worksheet import write_worksheet
from biotrax.exporters.descriptor import write_dataset_readme, write_set_readme

__all__ = [
    "write_nfcore_samplesheet",
    "write_reli_index",
    "write_reli_index_annotated",
    "track_name_for",
    "write_worksheet",
    "write_dataset_readme",
    "write_set_readme",
]
