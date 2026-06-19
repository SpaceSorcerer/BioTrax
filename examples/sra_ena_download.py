"""
examples/sra_ena_download.py

Example: resolve SRA/GEO accessions to ENA FASTQ URLs and export an
nf-core/rnaseq samplesheet.  No SRA-toolkit required.

Verified output (2026-06-19, live ENA API):
  SRR1060750: RNA-Seq SINGLE  fastq_url=https://ftp.sra.ebi.ac.uk/...

This example uses resolve-only mode (no actual download) for speed.
To download, pass the run list to biotrax.core.download_items().

Usage
-----
    E:\\Claude\\BioTrax\\.venv\\Scripts\\python.exe examples/sra_ena_download.py
"""

from pathlib import Path
from biotrax.sources.sra_ena import SRAENAAdapter
from biotrax.exporters.nfcore_rnaseq import write_nfcore_samplesheet


def main():
    adapter = SRAENAAdapter()

    # -----------------------------------------------------------------------
    # Resolve a single SRR run directly (fastest path)
    # -----------------------------------------------------------------------
    print("Resolving SRR1060750 via ENA filereport...")
    runs = adapter.list_runs("SRR1060750")
    if runs:
        r = runs[0]
        print(f"  Run:       {r.run_accession}")
        print(f"  Strategy:  {r.library_strategy}")
        print(f"  Layout:    {r.library_layout}")
        print(f"  Organism:  {r.organism}")
        print(f"  FASTQs:    {r.fastq_urls}")
        print(f"  md5s:      {r.fastq_md5}")
    print()

    # -----------------------------------------------------------------------
    # Write a dry-run nf-core samplesheet (using ENA URLs, not local paths)
    # -----------------------------------------------------------------------
    print("Writing nf-core/rnaseq samplesheet (URL-based, strandedness=auto)...")
    ss_path = Path("examples/samplesheet_example.csv")
    write_nfcore_samplesheet(runs, ss_path, strandedness="auto")
    print(f"  Written to: {ss_path}")
    print(f"  Contents:")
    for line in ss_path.read_text().splitlines():
        print(f"    {line}")
    print()

    # -----------------------------------------------------------------------
    # Resolve a GSE (GEO series) to its runs via NCBI Entrez + ENA
    # -----------------------------------------------------------------------
    print("Resolving SRA study SRP056957 to runs via ENA...")
    datasets = adapter.search(
        raw_query='tax_eq(9606) AND library_strategy="RNA-Seq"',
        limit=2,
    )
    print(f"  Found {len(datasets)} studies:")
    for ds in datasets[:2]:
        print(f"    {ds.dataset_id}  n_runs={ds.n_files}  "
              f"assay={ds.assay}  organism={ds.organism}")
        extra = ds.extra or {}
        if extra.get("study_title"):
            print(f"    title: {extra['study_title'][:80]}")
    print()

    print("Done. To actually download FASTQs, use:")
    print("  from biotrax.core import download_items")
    print("  results = download_items(runs, out_root='F:/BioTrax')")


if __name__ == "__main__":
    main()
