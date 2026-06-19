"""
biotrax/sources/ — one adapter per data source.

Adapters
--------
base.py        SourceAdapter ABC (import from here)
encode.py      ENCODE portal REST
chipatlas.py   ChIP-Atlas API
remap.py       ReMap bulk BEDs
geo.py         GEO / NCBI Entrez
sra_ena.py     SRA / ENA sequence reads

Usage
-----
>>> from biotrax.sources.base import SourceAdapter
>>> from biotrax.sources.encode import ENCODEAdapter
"""

from biotrax.sources.base import SourceAdapter

__all__ = ["SourceAdapter"]
