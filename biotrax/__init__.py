"""
BioTrax — unified genomic track/peak/sequence discovery and download.

Sources: ENCODE, ChIP-Atlas, ReMap, GEO, SRA/ENA.
Human (Homo sapiens) / GRCh38 (hg38) defaults with overrides.

Usage
-----
>>> from biotrax import search_tracks, list_files, download_tracks
>>> from biotrax.core import Dataset, TrackFile, SeqRun
"""

__version__ = "0.1.0"
__author__ = "Brian Amburn / BioTrax Contributors"
__license__ = "MIT"

# Public re-exports (populated as adapters are implemented)
from biotrax.core import (
    Dataset,
    TrackFile,
    SeqRun,
    BioTraxHTTPClient,
    normalize_genome,
    filesystem_slug,
)

__all__ = [
    "Dataset",
    "TrackFile",
    "SeqRun",
    "BioTraxHTTPClient",
    "normalize_genome",
    "filesystem_slug",
    "__version__",
]
