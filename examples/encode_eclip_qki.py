"""
examples/encode_eclip_qki.py

Example: search ENCODE for QKI eCLIP datasets, list their peak files,
and show resolved DOI/PMID provenance.

Verified output (2026-06-19, live ENCODE portal):
  ENCSR366YOG  QKI  K562   doi=10.1038/s41586-020-2077-3  pmid=32728246
  ENCSR570WLM  QKI  HepG2  doi=10.1038/s41586-020-2077-3  pmid=32728246

Usage
-----
    E:\\Claude\\BioTrax\\.venv\\Scripts\\python.exe examples/encode_eclip_qki.py
"""

from biotrax.sources.encode import ENCODEAdapter


def main():
    adapter = ENCODEAdapter()

    print("Searching ENCODE for QKI eCLIP datasets (GRCh38, Homo sapiens)...")
    datasets = adapter.search(
        target="QKI",
        assay="eCLIP",
        genome="GRCh38",
        organism="Homo sapiens",
        limit=10,
    )
    print(f"Found {len(datasets)} datasets.\n")

    for ds in datasets:
        print(f"  {ds.dataset_id}  target={ds.target}  biosample={ds.biosample}")
        print(f"    DOI: {ds.publication_doi}  PMID: {ds.pmid}")
        print(f"    design_note: {ds.design_note}")
        print(f"    source_url: {ds.source_url}")
        print()

        # Enrich with DOI by fetching the full experiment record
        if not ds.publication_doi:
            full_ds = adapter.get_dataset(ds.dataset_id)
            print(f"    (enriched) DOI: {full_ds.publication_doi}  PMID: {full_ds.pmid}")
            ds = full_ds

        files = adapter.list_files(ds, output_type="peaks")
        print(f"    Peak files: {len(files)}")
        for f in files[:3]:
            print(f"      {f.file_id}  format={f.file_format}  "
                  f"size={f.size}  url={f.url[:70]}...")
        print()


if __name__ == "__main__":
    main()
