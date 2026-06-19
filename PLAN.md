# BioTrax — Phased Build Plan + Status Checklist

Last updated: 2026-06-19

---

## Phase 0 — Scaffold + Core

- [x] Package layout: `biotrax/`, `biotrax/sources/`, `biotrax/exporters/`, `tests/`, `examples/`, `docs/`
- [x] `biotrax/core.py` — Dataset, TrackFile, SeqRun dataclasses (JSON-serializable)
- [x] `biotrax/core.py` — BioTraxHTTPClient (httpx, retry, timeout, User-Agent)
- [x] `biotrax/core.py` — normalize_genome() with alias table
- [x] `biotrax/core.py` — filesystem_slug() with documented SLUG_RULE
- [x] `biotrax/core.py` — download_items() + provenance writers (manifest.tsv, metadata.json, README.md, master index)
- [x] `biotrax/sources/base.py` — SourceAdapter ABC with full interface + ignored_filters protocol
- [x] `biotrax/exporters/nfcore_samplesheet.py` — stub with full signature
- [x] `biotrax/exporters/reli_index.py` — stub with full signature
- [x] `biotrax/exporters/sample_worksheet.py` — stub
- [x] `tests/test_core.py` — unit tests for core (no network)
- [x] `tests/test_base_adapter.py` — ABC tests with DummyAdapters
- [x] `pyproject.toml` — setuptools, console_scripts entry
- [x] `LICENSE` (MIT)
- [x] `README.md` skeleton
- [x] `.venv` created and packages installed (fastmcp, httpx, pytest)
- [x] Import smoke test: `import biotrax.core; import biotrax.sources.base` — PASS

---

## Phase 1 — ENCODE Adapter — COMPLETE

- [x] `biotrax/sources/encode.py` — ENCODEAdapter
  - [x] search() via `/search/?type=Experiment&...`
  - [x] list_files() via `/search/?type=File&dataset=/experiments/<ACC>/`
  - [x] get_dataset() — full experiment fetch with DOI enrichment
  - [x] DOI resolution from references[].identifiers ("doi:..." and "PMID:...")
  - [x] design_note from assay_title + biosample + target + lab + description
  - [x] supported_filters: lab, assay_title, biosample_ontology, assembly, status, date_released, output_type
  - [x] Assay normalization: eCLIP → "eCLIP", ChIP-seq → all chip types, ATAC-seq → "ATAC-seq"
  - [x] Assembly normalization: GRCh38/hg38 → ENCODE canonical
- [x] Live API verified: QKI eCLIP (2 datasets) + CTCF ChIP-seq
  - ENCSR366YOG: doi=10.1038/s41586-020-2077-3, pmid=32728246, 5 peak files
- [x] `examples/encode_eclip_qki.py` — runs clean

---

## Phase 2 — GEO Adapter — COMPLETE

- [x] `biotrax/sources/geo.py` — GEOAdapter
  - [x] search() via NCBI Entrez esearch/esummary (GDS database)
  - [x] Direct GSE fetch via `filters={"gse": "GSE78509"}`
  - [x] list_files() via NCBI GEO FTP HTTPS mirror + filelist.txt parsing
  - [x] Filter to track-like formats (BED, BigWig, narrowPeak, broadPeak, bedGraph, bedpe)
  - [x] design_note from series SOFT header (!Series_summary + !Series_overall_design)
  - [x] PMID → DOI resolution via Entrez pubmed esummary articleids
  - [x] supported_filters: gpl_platform, study_type, author, supplementary_file_type, gse, min_samples, max_samples, date_from, date_to
  - [x] Genome inference from filename tokens (_hg38., _mm10., etc.)
  - [x] GSM URL construction (prefix nnn pattern)
  - [x] Rate limiting (NCBI ≤3 req/s without API key)
- [x] Live API verified: GSE78509 (pmid=27068461, doi=10.1016/j.celrep.2016.03.052, 37 track files)

---

## Phase 3 — SRA/ENA Adapter — COMPLETE

- [x] `biotrax/sources/sra_ena.py` — SRAENAAdapter
  - [x] Resolve SRR/ERR/DRR → ENA filereport directly
  - [x] Resolve SRX/ERX/DRX → experiment → runs
  - [x] Resolve SRP/ERP/DRP/PRJNA/PRJEB → study → all runs
  - [x] Resolve GSE → NCBI esearch/esummary → extrelations SRP → ENA filereport
  - [x] Resolve GSM → NCBI esearch → elink(gds→sra) → efetch runinfo → ENA filereport
  - [x] Primary: ENA FTP HTTPS FASTQ URLs (fastq_ftp field → HTTPS conversion)
  - [x] PMID → DOI via PubMed efetch XML
  - [x] Full run metadata: library_strategy, library_layout, instrument_model, read_count, scientific_name
  - [x] search() with ENA portal search API (tax_eq, library_strategy, library_layout, platform filters)
  - [x] SRA-toolkit fallback documented in sra_toolkit_instructions()
  - [x] supported_filters: library_strategy, library_layout, instrument_model, platform, organism, taxon_id, min_read_count
- [x] Live API verified: SRR1060750 (RNA-Seq SINGLE, ENA FASTQ URL + md5)
- [x] nf-core samplesheet export verified (write_nfcore_samplesheet)

---

## Phase 4 — ChIP-Atlas Adapter — COMPLETE

- [x] `biotrax/sources/chipatlas.py` — ChipAtlasAdapter
  - [x] `/data/experiment_types?genome=<g>` — antigen class discovery
  - [x] `/data/chip_antigen?genome=<g>&agClass=<ag>&clClass=<cl>` — antigen search
  - [x] `/data/sample_types?genome=<g>&agClass=<ag>` — cell type class discovery
  - [x] POST `/download` — assembled BED URL resolution
  - [x] search() by antigen (case-insensitive partial match) + cell-type class
  - [x] list_files() returning assembled BED TrackFile with direct URL
  - [x] supported_filters: antigen_class, cell_type_class, threshold (05/10/20)
  - [x] Genome normalization: GRCh38 ↔ hg38
  - [x] ChIP-Atlas publication DOIs populated (2018/2022/2024 NAR papers)
  - [x] Note: /data/search endpoint non-functional; adapter uses chip_antigen + /download
- [x] Live API verified: CTCF hg38 → Oth.ALL.05.CTCF.AllCell.bed URL confirmed

---

## Phase 5 — ReMap Adapter — COMPLETE

- [x] `biotrax/sources/remap.py` — RemapAdapter
  - [x] `/datasets/findByTarget/target={tf}&taxid={taxid}` — by TF name
  - [x] `/advancedQuery/target={tf}&biotype={biosample}&taxid={taxid}` — TF + biotype
  - [x] `/datasets/findByBiotype/biotype={biosample}&taxid={taxid}` — by biotype
  - [x] `/list/targets/taxid={taxid}` — enumerate all TFs
  - [x] `/info/byTarget/target={tf}&taxid={taxid}` — TF description for design_note
  - [x] Per-TF bulk BED URL + per-experiment dataset BEDs
  - [x] HTTP 401 = "not found" handling
  - [x] supported_filters: tf, biotype, taxid, include_datasets, dataset_source, modification
  - [x] ReMap DOI + PMID pre-populated (10.1093/nar/gkab996 / 34747468)
- [x] Live API verified: CTCF (n_files=629, bulk BED URL, doi confirmed)

---

## Phase 6 — MCP Server + CLI — COMPLETE

- [x] `biotrax/server.py` — FastMCP 3.4.2 server
  - [x] search_tracks() — fan-out across ENCODE, ChIP-Atlas, ReMap, GEO
  - [x] list_track_files() — per-source
  - [x] get_dataset() — full record with publication enrichment
  - [x] download_tracks() — download + provenance write
  - [x] list_sources() — introspect all adapters (capabilities + supported_filters)
  - [x] search_runs() — SRA/ENA
  - [x] download_fastq() — resolve + download + samplesheet
  - [x] make_rnaseq_samplesheet() — from SeqRun dicts
  - [x] make_reli_index() — from downloaded BED files
- [x] `biotrax/cli.py` — argparse thin wrapper (9 subcommands)
- [x] MCP smoke test: server boots, 9 tools register — PASS
- [x] CLI imports verified

---

## Phase 7 — Integration + Stress Tests — PARTIAL

- [x] Live API verification: all 5 sources return real data
- [x] nf-core samplesheet written from SRA/ENA run (verified with SRR1060750)
- [x] RELI index export: unit-tested (write_reli_index, write_reli_index_annotated)
- [ ] End-to-end download test (one small BED → manifest + metadata + index) — NOT RUN
  (requires writing to F:\BioTrax; deferred to first real use session)
- [x] All unit tests pass (88/88)
- [x] `examples/` scripts match live API outputs

---

## Phase 8 — Packaging — COMPLETE

- [x] `pip install -e .` works from venv (editable install active)
- [x] README.md — comprehensive (what/why/how, MCP add command, CLI, Python API,
      download layout, unified schema, pipeline exporters, flexible filtering,
      contributing guide, citation section)
- [x] `docs/BUILD_REPORT.md` — per-source verification proof + known caveats
- [x] pyproject.toml — pinned deps (httpx>=0.27,<1.0; fastmcp>=3.4,<4.0)
- [x] LICENSE — MIT, copyright 2026 Brian Amburn
- [x] `examples/` — 4 runnable scripts matching live API outputs
- [x] Local git initialized and committed
- [ ] Companion skill `biotrax` — deferred (docs/skill.md)
- [ ] GitHub push — awaiting Brian's explicit OK per DESIGN §12 open decisions

---

## Notes

- **Human / GRCh38 default throughout.** Every adapter default is `organism="Homo sapiens"`, `genome="GRCh38"`.
- **Never fabricate API results.** If a live API can't deliver, documented in BUILD_REPORT.md caveats.
- **ignored_filters protocol is non-negotiable.** Every adapter populates Dataset.ignored_filters.
- **Phase 0 interfaces are STABLE.** Dataset/TrackFile/SeqRun field names should not change without migration.
- **encode-eclip is NOT retired.** Per DESIGN §13.4, it coexists with BioTrax. Revisit when Brian confirms.
