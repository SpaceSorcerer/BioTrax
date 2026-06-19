"""
examples/ctcf_peak_sources.py

Example: query CTCF peaks from all three peak sources (ENCODE, ChIP-Atlas,
ReMap) and compare the available datasets.

This is the kind of query you'd run before building a TF-RELI ChIP library:
find all available CTCF peak BEDs for hg38, inspect provenance, and decide
which sets to include.

Verified output (2026-06-19, live APIs):
  ENCODE:     CTCF ChIP-seq - returns multiple experiments per cell type
  ChIP-Atlas: CTCF assembled BEDs - Oth.ALL.05.CTCF.AllCell.bed + per cell-type
  ReMap:      remap2022_CTCF_hg38 - 1 bulk BED + 628 per-experiment BEDs
              doi=10.1093/nar/gkab996

Usage
-----
    E:\\Claude\\BioTrax\\.venv\\Scripts\\python.exe examples/ctcf_peak_sources.py
"""

from biotrax.sources.encode import ENCODEAdapter
from biotrax.sources.chipatlas import ChipAtlasAdapter
from biotrax.sources.remap import RemapAdapter


def main():
    # -----------------------------------------------------------------------
    # ENCODE: CTCF ChIP-seq
    # -----------------------------------------------------------------------
    print("=" * 60)
    print("ENCODE: CTCF ChIP-seq (GRCh38)")
    print("=" * 60)
    enc = ENCODEAdapter()
    enc_results = enc.search(
        target="CTCF",
        assay="ChIP-seq",
        genome="GRCh38",
        organism="Homo sapiens",
        limit=5,
    )
    print(f"Found {len(enc_results)} ENCODE experiments (showing 5):")
    for ds in enc_results[:5]:
        print(f"  {ds.dataset_id}  biosample={ds.biosample}  n_files={ds.n_files}")
    if enc_results:
        ds0 = enc.get_dataset(enc_results[0].dataset_id)
        print(f"\nFull record for {ds0.dataset_id}:")
        print(f"  DOI: {ds0.publication_doi}")
        print(f"  design_note: {ds0.design_note}")
        files = enc.list_files(ds0, output_type="peaks")
        print(f"  Peak files: {len(files)}")
        if files:
            print(f"  First URL: {files[0].url[:80]}")
    print()

    # -----------------------------------------------------------------------
    # ChIP-Atlas: CTCF assembled BEDs
    # -----------------------------------------------------------------------
    print("=" * 60)
    print("ChIP-Atlas: CTCF assembled BEDs (hg38)")
    print("=" * 60)
    ca = ChipAtlasAdapter()
    ca_results = ca.search(
        target="CTCF",
        genome="GRCh38",
        limit=5,
    )
    print(f"Found {len(ca_results)} ChIP-Atlas datasets (showing 5):")
    for ds in ca_results[:5]:
        files = ca.list_files(ds)
        url = files[0].url if files else "N/A"
        print(f"  [{ds.biosample or 'All cell types'}]  n_files={ds.n_files}")
        print(f"    URL: {url[:80]}")
    print()

    # -----------------------------------------------------------------------
    # ReMap: CTCF bulk BED
    # -----------------------------------------------------------------------
    print("=" * 60)
    print("ReMap: CTCF ChIP-seq peaks (hg38)")
    print("=" * 60)
    remap = RemapAdapter()
    remap_results = remap.search(
        target="CTCF",
        organism="Homo sapiens",
        limit=1,
    )
    print(f"Found {len(remap_results)} ReMap datasets:")
    for ds in remap_results:
        print(f"  {ds.dataset_id}  n_files={ds.n_files}  "
              f"doi={ds.publication_doi}  pmid={ds.pmid}")
        print(f"  design_note: {(ds.design_note or '')[:100]}")
        files = remap.list_files(ds)
        print(f"  Total TrackFiles: {len(files)}")
        # Show the bulk BED (first file)
        if files:
            print(f"  Bulk BED: {files[0].url[:80]}")
        # Show a per-experiment example
        per_exp = [f for f in files if f.file_id != files[0].file_id]
        if per_exp:
            print(f"  Per-experiment example: {per_exp[0].file_id}")
            print(f"    biosample={per_exp[0].biosample}")
            print(f"    url: {per_exp[0].url[:80]}")
    print()


if __name__ == "__main__":
    main()
