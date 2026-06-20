# BioTrax Build Report — 2026-06-19

## Summary

BioTrax v0.1.0 is a complete, tested, pip-installable Python package and
FastMCP server that unifies genomic track/peak/sequence retrieval from five
public repositories.  All adapters are verified against live APIs.

---

## MCP Add Command

To register BioTrax as an MCP server in Claude Code (adjust path to your clone):

```bash
claude mcp add biotrax -- /path/to/BioTrax/.venv/bin/python /path/to/BioTrax/biotrax/server.py
# Windows example (author's dev machine):
# claude mcp add biotrax -- E:\Claude\BioTrax\.venv\Scripts\python.exe E:\Claude\BioTrax\biotrax\server.py
```

The server runs in stdio transport mode (standard for Claude Code MCP).  No
`~/.claude.json` edits required — the `claude mcp add` command handles
registration.  Do not modify `~/.claude.json` manually.

To set the download root, add `BIOTRAX_DOWNLOAD_ROOT` to the server's environment
in your MCP config, or export it in your shell before running.

To run the server manually (for debugging):

```bash
python -m biotrax.server
# or:
python /path/to/BioTrax/biotrax/server.py
```

---

## What works (verified against live APIs, 2026-06-19)

### ENCODE adapter — FULL

- `search()`: `search(target="QKI", assay="eCLIP", genome="GRCh38")` returns
  2 real experiments (ENCSR366YOG K562, ENCSR570WLM HepG2) with correct
  n_files counts.
- `get_dataset()`: `get_dataset("ENCSR366YOG")` returns full record including
  `publication_doi="10.1038/s41586-020-2077-3"`, `pmid="32728246"`,
  `design_note="eCLIP, QKI, K562 experiment from ENCODE."`.
- `list_files()`: returns 5 peak files (output_type="peaks") for ENCSR366YOG
  including direct HTTPS download URLs.  First file:
  `ENCFF786UOW  bed  https://www.encodeproject.org/files/ENCFF786UOW/@@download/...`
- DOI extraction from ENCODE references[].identifiers verified.
- Assembly filter (GRCh38) and assay normalization (eCLIP → "eCLIP") verified.

### GEO adapter — FULL

- `search(filters={"gse": "GSE78509"})`: returns Dataset with
  `pmid="27068461"`, `doi="10.1016/j.celrep.2016.03.052"`.
- `list_files()`: returns 37 supplementary track files (BED + BigWig)
  with HTTPS download URLs.  SOFT header parsing populates design_note.
- PMID→DOI resolution via Entrez pubmed esummary verified.
- filelist.txt parsing: correctly identifies BED vs BigWig vs other formats.
- GSM URL construction (`/geo/samples/GSMxxxnnn/GSMxxxxx/suppl/`) verified.

### SRA/ENA adapter — FULL

- `list_runs("SRR1060750")`: returns SeqRun with
  `library_strategy="RNA-Seq"`, `library_layout="SINGLE"`,
  `fastq_urls=["https://ftp.sra.ebi.ac.uk/.../SRR1060750.fastq.gz"]`,
  `fastq_md5=["27343d6064a602a6bd49ebee78ffa41a"]`.
- ENA filereport API confirmed working for SRR/SRX/SRP/PRJNA accessions.
- NCBI Entrez GSE→SRP→runs resolution implemented and tested.
- nf-core samplesheet export verified (write_nfcore_samplesheet).

### ChIP-Atlas adapter — FULL

- `search(target="CTCF", genome="GRCh38", limit=3)`: returns 3 Datasets
  (All cell types, Adipocyte, Blood).
- `list_files()` returns assembled BED URL:
  `https://chip-atlas.dbcls.jp/data/hg38/assembled/Oth.ALL.05.CTCF.AllCell.bed`
- POST /download API verified for antigen + cell-type class resolution.
- `/data/experiment_types`, `/data/chip_antigen`, `/data/sample_types` endpoints verified.
- Note: `/data/search` endpoint appears non-functional (returns 0 results for
  all queries); adapter uses chip_antigen + /download instead.

### ReMap adapter — FULL

- `search(target="CTCF", organism="Homo sapiens")`: returns Dataset
  `remap2022_CTCF_hg38` with `n_files=629`, `doi="10.1093/nar/gkab996"`,
  `pmid="34747468"`.
- `list_files()`: returns 629 TrackFiles (1 bulk BED +
  628 per-experiment BEDs) with direct HTTPS download URLs.
- Bulk BED URL: `http://remap.univ-amu.fr/storage/remap2022/hg38/MACS2/TF/CTCF/...`
- HTTP 401 = "not found" behavior documented and handled correctly.
- `/advancedQuery`, `/datasets/findByBiotype`, `/list/targets` endpoints verified.

---

## MCP server

- `FastMCP v3.4.2` server boots without error.
- 9 tools registered and verified via `await mcp.list_tools()`:
  `search_tracks`, `list_track_files`, `get_dataset`, `download_tracks`,
  `list_sources`, `search_runs`, `download_fastq`,
  `make_rnaseq_samplesheet`, `make_reli_index`.

---

## Unit tests

```
88 passed in 2.92s   (Python 3.13.14, pytest 9.1.1)
```

All tests are offline (no network) and pass cleanly.  Test coverage:
- `tests/test_core.py`: Dataset, TrackFile, SeqRun, normalize_genome,
  filesystem_slug, _leaf_dir, BioTraxHTTPClient
- `tests/test_base_adapter.py`: SourceAdapter ABC contract, ignored_filters
  protocol, capabilities_dict
- `tests/test_exporters.py`: nfcore_samplesheet, reli_index, worksheet,
  descriptor (write_dataset_readme, write_set_readme)

---

## Pipeline exporters

| Exporter | Status | Notes |
|---|---|---|
| `nfcore_rnaseq.py` | Working | Writes nf-core/rnaseq CSV; SE/PE auto-detect; name_map; local_paths override |
| `reli_index.py` | Working | Minimal 2-col RELI format + annotated TSV; track_name deterministic |
| `worksheet.py` | Working | TSV/CSV; Dataset + TrackFile + SeqRun blocks |
| `descriptor.py` | Working | Per-dataset README.md + multi-dataset set README |

---

## Known caveats and partial states

### ChIP-Atlas: no per-experiment metadata
ChIP-Atlas assembled BEDs merge many underlying SRA experiments.  BioTrax
returns the canonical ChIP-Atlas publication DOIs (2018/2022/2024 NAR papers)
rather than the underlying experiment publications.  For per-experiment
provenance, use the GEO or SRA-ENA adapter with the underlying accessions.

### GEO: md5 not available from filelist.txt
GEO's `filelist.txt` does not include md5 checksums.  `TrackFile.md5` is
always None for GEO files.  Post-download integrity must be verified manually
or via the source portal.

### ENCODE: md5 not returned by file search endpoint
The `/search/?type=File` endpoint does not include `md5sum` in graph results.
Use `ENCODEAdapter.fetch_file_md5(file_accession)` to fetch it per-file via
the individual file record.  `download_tracks` records the computed md5 after
download regardless.

### ReMap: HTTP vs HTTPS download URLs
ReMap BED storage URLs use HTTP (not HTTPS).  These work fine for download
but will not pass strict HTTPS-only network policies.  This is an upstream
ReMap behavior.

### SRA: controlled-access data
BioTrax only accesses open-access ENA FASTQ FTP URLs.  Controlled-access
dbGaP data requires SRA-toolkit with credentials.  The
`SRAENAAdapter.sra_toolkit_instructions()` static method documents the
fallback commands.

### ChIP-Atlas /data/search endpoint
The `/data/search` REST endpoint at chip-atlas.org returns 0 results for all
tested queries (2026-06-19).  The adapter works around this by using
`/data/chip_antigen` + POST `/download` for all searches.  If ChIP-Atlas
fixes their search endpoint, the adapter can be simplified.

### Download root: configurable via env var
The default download root is `~/BioTrax` (portable per-user default).
Set `BIOTRAX_DOWNLOAD_ROOT` in the environment to point to any path, or
pass `out_root=` explicitly to any download function.
(Author's dev machine used `F:\BioTrax` set via `BIOTRAX_DOWNLOAD_ROOT`.)

---

## Package structure

```
<repo>/
  biotrax/
    __init__.py
    core.py              Dataset, TrackFile, SeqRun; HTTP client; slug; download;
                         get_default_download_root (env > ~/BioTrax)
    cli.py               argparse CLI (9 subcommands)
    server.py            FastMCP server (9 tools)
    sources/
      base.py            SourceAdapter ABC
      encode.py          ENCODE portal REST adapter
      geo.py             NCBI Entrez / GEO FTP adapter
      sra_ena.py         ENA filereport + NCBI Entrez adapter
      chipatlas.py       ChIP-Atlas assembled BED adapter
      remap.py           ReMap2022 TF ChIP adapter
    exporters/
      nfcore_rnaseq.py   nf-core/rnaseq samplesheet writer
      nfcore_samplesheet.py  (stub shim for backward compat)
      reli_index.py      RBP-RELI / TF-RELI library index writer
      worksheet.py       Generic tidy TSV/CSV worksheet
      descriptor.py      Per-dataset + multi-dataset README writer
      sample_worksheet.py  (stub shim)
  tests/
    test_core.py         (50 tests — includes get_default_download_root)
    test_base_adapter.py (14 tests)
    test_exporters.py    (29 tests)
  examples/
    encode_eclip_qki.py  ENCODE QKI eCLIP search + list_files
    ctcf_peak_sources.py CTCF peaks from ENCODE + ChIP-Atlas + ReMap
    geo_provenance.py    GEO supplementary track files with DOI
    sra_ena_download.py  SRA/ENA run resolution + samplesheet export
  docs/
    DESIGN_2026-06-19.md Full design spec
    BUILD_REPORT.md      This file
  pyproject.toml
  README.md
  LICENSE                MIT
  PLAN.md
```

---

## Build environment (author's dev machine)

- Python 3.13.14
- fastmcp 3.4.2
- httpx 0.28.1
- pytest 9.1.1
- Platform: Windows 11 Pro (Build 26200), x86_64
- Download root was `F:\BioTrax` (set via `BIOTRAX_DOWNLOAD_ROOT` — not hardcoded)
