"""
examples/geo_provenance.py

Example: fetch GEO supplementary track files with full experiment provenance
(DOI, PMID, design note from series SOFT header).

Verified output (2026-06-19, live NCBI Entrez + GEO FTP):
  GSE78509: pmid=27068461  doi=10.1016/j.celrep.2016.03.052
  37 supplementary track files (BED + BigWig)

Usage
-----
    E:\\Claude\\BioTrax\\.venv\\Scripts\\python.exe examples/geo_provenance.py
"""

from biotrax.sources.geo import GEOAdapter


def main():
    adapter = GEOAdapter()

    print("Fetching GEO series GSE78509 (eCLIP — Van Nostrand et al. 2016)...")
    results = adapter.search(filters={"gse": "GSE78509"}, limit=1)

    if not results:
        print("ERROR: No results returned.")
        return

    ds = results[0]
    print(f"\nDataset: {ds.dataset_id}")
    print(f"  Title:       {ds.extra.get('title', 'N/A')}")
    print(f"  Organism:    {ds.organism}")
    print(f"  PMID:        {ds.pmid}")
    print(f"  DOI:         {ds.publication_doi}")
    print(f"  Source URL:  {ds.source_url}")
    print(f"  design_note: {(ds.design_note or 'N/A')[:120]}")
    print(f"  Supp types:  {ds.extra.get('suppfile_types', 'N/A')}")
    print()

    print("Listing supplementary track files...")
    files = adapter.list_files(ds)
    print(f"Found {len(files)} track files.\n")

    # Show by format
    by_fmt: dict[str, int] = {}
    for f in files:
        by_fmt[f.file_format] = by_fmt.get(f.file_format, 0) + 1
    print("Format breakdown:")
    for fmt, count in sorted(by_fmt.items()):
        print(f"  {fmt}: {count}")
    print()

    # Show first 5 files
    print("First 5 track files:")
    for f in files[:5]:
        print(f"  {f.file_id}")
        print(f"    format={f.file_format}  output_type={f.output_type}  "
              f"genome={f.genome}")
        print(f"    url={f.url[:80]}")
    print()


if __name__ == "__main__":
    main()
