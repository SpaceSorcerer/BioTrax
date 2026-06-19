"""
tests/test_exporters.py — unit tests for biotrax/exporters/.

All tests use fully synthetic in-memory data (no network calls).
Tests assert that output files are well-formed and contain expected content.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from biotrax.core import Dataset, SeqRun, TrackFile
from biotrax.exporters.nfcore_rnaseq import write_nfcore_samplesheet, NFCORE_COLUMNS
from biotrax.exporters.reli_index import (
    write_reli_index,
    write_reli_index_annotated,
    track_name_for,
    RELI_ANNOTATED_COLS,
)
from biotrax.exporters.worksheet import write_worksheet
from biotrax.exporters.descriptor import write_dataset_readme, write_set_readme


# ---------------------------------------------------------------------------
# Shared synthetic fixtures
# ---------------------------------------------------------------------------

@pytest.fixture()
def sample_dataset():
    return Dataset(
        source="ENCODE",
        dataset_id="ENCSR000ABC",
        target="QKI",
        assay="eCLIP",
        biosample="K562",
        organism="Homo sapiens",
        genome="GRCh38",
        n_files=2,
        publication_doi="10.1093/nar/gkac327",
        pmid="35544276",
        design_note=(
            "eCLIP of QKI in K562 cells. "
            "Two replicates with size-matched input control."
        ),
        source_url="https://www.encodeproject.org/experiments/ENCSR000ABC/",
    )


@pytest.fixture()
def sample_dataset_geo():
    return Dataset(
        source="GEO",
        dataset_id="GSE99999",
        target="CTCF",
        assay="ChIP-seq",
        biosample="HepG2",
        organism="Homo sapiens",
        genome="GRCh38",
        n_files=3,
        pmid="12345678",
        design_note="ChIP-seq of CTCF in HepG2 cells.",
    )


@pytest.fixture()
def sample_track_files(sample_dataset):
    return [
        TrackFile(
            source="ENCODE",
            dataset_id="ENCSR000ABC",
            file_id="ENCFF001QKI",
            target="QKI",
            assay="eCLIP",
            biosample="K562",
            genome="GRCh38",
            output_type="peaks",
            file_format="narrowPeak",
            url="https://www.encodeproject.org/files/ENCFF001QKI/@@download/ENCFF001QKI.bed.gz",
            size=123456,
            md5="abc123def456",
            parent=sample_dataset,
        ),
        TrackFile(
            source="ENCODE",
            dataset_id="ENCSR000ABC",
            file_id="ENCFF002QKI",
            target="QKI",
            assay="eCLIP",
            biosample="K562",
            genome="hg38",
            output_type="IDR peaks",
            file_format="bed",
            url="https://www.encodeproject.org/files/ENCFF002QKI/@@download/ENCFF002QKI.bed.gz",
            size=654321,
            md5="def456abc123",
            parent=sample_dataset,
        ),
    ]


@pytest.fixture()
def paired_seq_run(sample_dataset):
    return SeqRun(
        run_accession="SRR12345678",
        study="SRP001234",
        sample="SRS001234",
        library_strategy="RNA-Seq",
        library_layout="PAIRED",
        instrument="Illumina NovaSeq 6000",
        read_count=50_000_000,
        organism="Homo sapiens",
        fastq_urls=[
            "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR123/SRR12345678_1.fastq.gz",
            "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR123/SRR12345678_2.fastq.gz",
        ],
        fastq_md5=["aaa111", "bbb222"],
        parent=sample_dataset,
    )


@pytest.fixture()
def single_seq_run():
    return SeqRun(
        run_accession="SRR99999999",
        library_strategy="RNA-Seq",
        library_layout="SINGLE",
        organism="Homo sapiens",
        fastq_urls=[
            "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR999/SRR99999999.fastq.gz",
        ],
    )


@pytest.fixture()
def no_url_seq_run():
    """A run with no fastq_urls — should be skipped in the samplesheet."""
    return SeqRun(run_accession="SRR00000001")


# ===========================================================================
# 1. nfcore_rnaseq — write_nfcore_samplesheet
# ===========================================================================

class TestNfcoreRnaseq:

    def test_creates_file(self, tmp_path, paired_seq_run):
        out = tmp_path / "samplesheet.csv"
        result = write_nfcore_samplesheet([paired_seq_run], out)
        assert result == out
        assert out.exists()

    def test_header_correct(self, tmp_path, paired_seq_run):
        out = tmp_path / "samplesheet.csv"
        write_nfcore_samplesheet([paired_seq_run], out)
        with open(out, newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh)
            assert reader.fieldnames == NFCORE_COLUMNS

    def test_paired_end_has_r1_and_r2(self, tmp_path, paired_seq_run):
        out = tmp_path / "samplesheet.csv"
        write_nfcore_samplesheet([paired_seq_run], out)
        with open(out, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 1
        assert rows[0]["fastq_1"].endswith("_1.fastq.gz")
        assert rows[0]["fastq_2"].endswith("_2.fastq.gz")
        assert rows[0]["strandedness"] == "auto"

    def test_single_end_no_r2(self, tmp_path, single_seq_run):
        out = tmp_path / "samplesheet.csv"
        write_nfcore_samplesheet([single_seq_run], out)
        with open(out, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 1
        assert rows[0]["fastq_1"] != ""
        assert rows[0]["fastq_2"] == ""

    def test_run_with_no_url_skipped(self, tmp_path, no_url_seq_run):
        out = tmp_path / "samplesheet.csv"
        write_nfcore_samplesheet([no_url_seq_run], out)
        with open(out, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 0  # skipped

    def test_strandedness_override(self, tmp_path, paired_seq_run):
        out = tmp_path / "samplesheet.csv"
        write_nfcore_samplesheet([paired_seq_run], out, strandedness="reverse")
        with open(out, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert rows[0]["strandedness"] == "reverse"

    def test_invalid_strandedness_raises(self, tmp_path, paired_seq_run):
        out = tmp_path / "samplesheet.csv"
        with pytest.raises(ValueError, match="strandedness"):
            write_nfcore_samplesheet([paired_seq_run], out, strandedness="bad_value")

    def test_local_paths_override_urls(self, tmp_path, paired_seq_run):
        out = tmp_path / "samplesheet.csv"
        local = {
            "SRR12345678": [
                "/data/SRR12345678_R1.fastq.gz",
                "/data/SRR12345678_R2.fastq.gz",
            ]
        }
        write_nfcore_samplesheet([paired_seq_run], out, local_paths=local)
        with open(out, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert rows[0]["fastq_1"] == "/data/SRR12345678_R1.fastq.gz"
        assert rows[0]["fastq_2"] == "/data/SRR12345678_R2.fastq.gz"

    def test_multiple_runs_sorted(self, tmp_path, paired_seq_run, single_seq_run):
        out = tmp_path / "samplesheet.csv"
        write_nfcore_samplesheet([paired_seq_run, single_seq_run], out)
        with open(out, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        sample_names = [r["sample"] for r in rows]
        assert sample_names == sorted(sample_names)

    def test_name_map_overrides_sample_label(self, tmp_path, paired_seq_run):
        out = tmp_path / "samplesheet.csv"
        name_map = {"SRR12345678": "control_rep1"}
        write_nfcore_samplesheet([paired_seq_run], out, name_map=name_map)
        with open(out, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert rows[0]["sample"] == "control_rep1"

    def test_creates_parent_dirs(self, tmp_path, paired_seq_run):
        out = tmp_path / "subdir" / "deep" / "samplesheet.csv"
        write_nfcore_samplesheet([paired_seq_run], out)
        assert out.exists()


# ===========================================================================
# 2. reli_index — write_reli_index + write_reli_index_annotated + track_name_for
# ===========================================================================

class TestTrackNameFor:

    def test_basic_format(self):
        tf = TrackFile(
            source="ENCODE", dataset_id="ENCSR000ABC", file_id="ENCFF001QKI",
            target="QKI", biosample="K562",
        )
        name = track_name_for(tf)
        assert "QKI" in name
        assert "K562" in name
        assert "ENCODE" in name
        assert "ENCFF001QKI" in name

    def test_spaces_and_slashes_replaced(self):
        tf = TrackFile(
            source="ChIP-Atlas", dataset_id="X", file_id="file/1",
            target="NF-kB p65", biosample="HeLa S3",
        )
        name = track_name_for(tf)
        assert " " not in name
        assert "/" not in name

    def test_unknown_fallback_for_none_fields(self):
        tf = TrackFile(source="GEO", dataset_id="GSE1", file_id="f1")
        name = track_name_for(tf)
        assert "unknown" in name

    def test_max_length(self):
        tf = TrackFile(
            source="S" * 50, dataset_id="D" * 50, file_id="F" * 50,
            target="T" * 50, biosample="B" * 50,
        )
        assert len(track_name_for(tf)) <= 120


class TestWriteReliIndex:

    def test_creates_file(self, tmp_path, sample_track_files):
        out = tmp_path / "my.index"
        paths = [tmp_path / "f1.bed", tmp_path / "f2.bed"]
        result = write_reli_index(sample_track_files, paths, out)
        assert result == out
        assert out.exists()

    def test_two_column_tab_delimited_no_header(self, tmp_path, sample_track_files):
        out = tmp_path / "my.index"
        paths = [tmp_path / "f1.bed", tmp_path / "f2.bed"]
        write_reli_index(sample_track_files, paths, out)
        lines = out.read_text(encoding="utf-8").strip().splitlines()
        assert len(lines) == 2
        for line in lines:
            parts = line.split("\t")
            assert len(parts) == 2, f"Expected 2 tab-separated columns, got: {line!r}"

    def test_track_name_and_path_correct(self, tmp_path, sample_track_files):
        out = tmp_path / "my.index"
        lp1 = tmp_path / "ENCFF001QKI.narrowPeak"
        lp2 = tmp_path / "ENCFF002QKI.bed"
        write_reli_index(sample_track_files, [lp1, lp2], out)
        lines = out.read_text(encoding="utf-8").strip().splitlines()
        # First line: track name should contain QKI and path should match
        name1, path1 = lines[0].split("\t")
        assert "QKI" in name1
        assert str(lp1) == path1

    def test_mismatched_lengths_raise(self, tmp_path, sample_track_files):
        out = tmp_path / "my.index"
        with pytest.raises(ValueError, match="same length"):
            write_reli_index(sample_track_files, [tmp_path / "only_one.bed"], out)

    def test_creates_parent_dirs(self, tmp_path, sample_track_files):
        out = tmp_path / "reli" / "lib" / "tracks.index"
        paths = [tmp_path / "f1.bed", tmp_path / "f2.bed"]
        write_reli_index(sample_track_files, paths, out)
        assert out.exists()


class TestWriteReliIndexAnnotated:

    def test_creates_file_with_header(self, tmp_path, sample_track_files):
        out = tmp_path / "annotated.tsv"
        paths = [tmp_path / "f1.bed", tmp_path / "f2.bed"]
        write_reli_index_annotated(sample_track_files, paths, out)
        assert out.exists()
        with open(out, newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            assert list(reader.fieldnames) == RELI_ANNOTATED_COLS

    def test_data_rows_correct(self, tmp_path, sample_track_files):
        out = tmp_path / "annotated.tsv"
        paths = [tmp_path / "f1.bed", tmp_path / "f2.bed"]
        write_reli_index_annotated(sample_track_files, paths, out)
        with open(out, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        assert len(rows) == 2
        # genome normalization: hg38 -> GRCh38
        genomes = {r["genome"] for r in rows}
        assert genomes == {"GRCh38"}, f"Expected all GRCh38, got {genomes}"
        # targets correct
        targets = {r["target"] for r in rows}
        assert targets == {"QKI"}
        # source correct
        sources = {r["source"] for r in rows}
        assert sources == {"ENCODE"}

    def test_assay_populated(self, tmp_path, sample_track_files):
        out = tmp_path / "annotated.tsv"
        paths = [tmp_path / "f1.bed", tmp_path / "f2.bed"]
        write_reli_index_annotated(sample_track_files, paths, out)
        with open(out, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        assert all(r["assay"] == "eCLIP" for r in rows)


# ===========================================================================
# 3. worksheet — write_worksheet
# ===========================================================================

class TestWriteWorksheet:

    def test_creates_tsv_with_header(self, tmp_path, sample_dataset, sample_dataset_geo):
        out = tmp_path / "metadata.tsv"
        result = write_worksheet([sample_dataset, sample_dataset_geo], out)
        assert result == out
        assert out.exists()
        with open(out, newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            assert "source" in reader.fieldnames
            assert "dataset_id" in reader.fieldnames
            rows = list(reader)
        assert len(rows) == 2

    def test_csv_format(self, tmp_path, sample_dataset):
        out = tmp_path / "metadata.csv"
        write_worksheet([sample_dataset], out, fmt="csv")
        with open(out, newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh)  # default comma
            rows = list(reader)
        assert len(rows) == 1
        assert rows[0]["dataset_id"] == "ENCSR000ABC"

    def test_invalid_fmt_raises(self, tmp_path, sample_dataset):
        out = tmp_path / "metadata.xyz"
        with pytest.raises(ValueError, match="fmt"):
            write_worksheet([sample_dataset], out, fmt="xlsx")

    def test_dataset_fields_present(self, tmp_path, sample_dataset):
        out = tmp_path / "metadata.tsv"
        write_worksheet([sample_dataset], out)
        with open(out, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        row = rows[0]
        assert row["source"] == "ENCODE"
        assert row["dataset_id"] == "ENCSR000ABC"
        assert row["target"] == "QKI"
        assert row["assay"] == "eCLIP"
        assert row["biosample"] == "K562"
        assert row["genome"] == "GRCh38"
        assert row["publication_doi"] == "10.1093/nar/gkac327"
        assert row["pmid"] == "35544276"

    def test_track_files_block_appended(
        self, tmp_path, sample_dataset, sample_track_files
    ):
        out = tmp_path / "full_worksheet.tsv"
        write_worksheet([sample_dataset], out, track_files=sample_track_files)
        content = out.read_text(encoding="utf-8")
        assert "TrackFiles" in content
        assert "ENCFF001QKI" in content
        assert "ENCFF002QKI" in content

    def test_seq_runs_block_appended(self, tmp_path, sample_dataset, paired_seq_run):
        out = tmp_path / "full_worksheet.tsv"
        write_worksheet([sample_dataset], out, seq_runs=[paired_seq_run])
        content = out.read_text(encoding="utf-8")
        assert "SeqRuns" in content
        assert "SRR12345678" in content

    def test_empty_dataset_list(self, tmp_path):
        out = tmp_path / "empty.tsv"
        write_worksheet([], out)
        assert out.exists()
        # Should have header but no data rows
        with open(out, newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            rows = list(reader)
        assert rows == []

    def test_creates_parent_dirs(self, tmp_path, sample_dataset):
        out = tmp_path / "deep" / "nested" / "metadata.tsv"
        write_worksheet([sample_dataset], out)
        assert out.exists()


# ===========================================================================
# 4. descriptor — write_dataset_readme + write_set_readme
# ===========================================================================

class TestWriteDatasetReadme:

    def test_creates_readme(self, tmp_path, sample_dataset):
        out = tmp_path / "README.md"
        result = write_dataset_readme(sample_dataset, out)
        assert result == out
        assert out.exists()

    def test_contains_dataset_id(self, tmp_path, sample_dataset):
        out = tmp_path / "README.md"
        write_dataset_readme(sample_dataset, out)
        content = out.read_text(encoding="utf-8")
        assert "ENCSR000ABC" in content

    def test_contains_target_and_assay(self, tmp_path, sample_dataset):
        out = tmp_path / "README.md"
        write_dataset_readme(sample_dataset, out)
        content = out.read_text(encoding="utf-8")
        assert "QKI" in content
        assert "eCLIP" in content

    def test_contains_publication_doi(self, tmp_path, sample_dataset):
        out = tmp_path / "README.md"
        write_dataset_readme(sample_dataset, out)
        content = out.read_text(encoding="utf-8")
        assert "10.1093/nar/gkac327" in content
        assert "35544276" in content

    def test_contains_design_note(self, tmp_path, sample_dataset):
        out = tmp_path / "README.md"
        write_dataset_readme(sample_dataset, out)
        content = out.read_text(encoding="utf-8")
        assert "Two replicates" in content

    def test_contains_track_files_table(
        self, tmp_path, sample_dataset, sample_track_files
    ):
        out = tmp_path / "README.md"
        write_dataset_readme(sample_dataset, out, track_files=sample_track_files)
        content = out.read_text(encoding="utf-8")
        assert "Track Files" in content
        assert "ENCFF001QKI" in content
        assert "narrowPeak" in content

    def test_contains_seq_run_table(self, tmp_path, sample_dataset, paired_seq_run):
        out = tmp_path / "README.md"
        write_dataset_readme(sample_dataset, out, seq_runs=[paired_seq_run])
        content = out.read_text(encoding="utf-8")
        assert "Sequencing Runs" in content
        assert "SRR12345678" in content
        assert "PAIRED" in content

    def test_contains_metadata_json_block(self, tmp_path, sample_dataset):
        out = tmp_path / "README.md"
        write_dataset_readme(sample_dataset, out)
        content = out.read_text(encoding="utf-8")
        # JSON block should be present and parseable
        assert "```json" in content
        start = content.index("```json") + len("```json\n")
        end = content.index("\n```", start)
        json_text = content[start:end]
        parsed = json.loads(json_text)
        assert parsed["dataset_id"] == "ENCSR000ABC"

    def test_pipeline_inputs_section(self, tmp_path, sample_dataset):
        out = tmp_path / "README.md"
        ss_path = tmp_path / "samplesheet.csv"
        ri_path = tmp_path / "my.index"
        write_dataset_readme(
            sample_dataset, out,
            samplesheet_path=ss_path,
            reli_index_path=ri_path,
        )
        content = out.read_text(encoding="utf-8")
        assert "Pipeline Inputs" in content
        assert "samplesheet.csv" in content
        assert "my.index" in content

    def test_creates_parent_dirs(self, tmp_path, sample_dataset):
        out = tmp_path / "subdir" / "README.md"
        write_dataset_readme(sample_dataset, out)
        assert out.exists()


class TestWriteSetReadme:

    def test_creates_readme(self, tmp_path, sample_dataset, sample_dataset_geo):
        out = tmp_path / "SET_README.md"
        result = write_set_readme([sample_dataset, sample_dataset_geo], out)
        assert result == out
        assert out.exists()

    def test_contains_both_dataset_ids(
        self, tmp_path, sample_dataset, sample_dataset_geo
    ):
        out = tmp_path / "SET_README.md"
        write_set_readme([sample_dataset, sample_dataset_geo], out)
        content = out.read_text(encoding="utf-8")
        assert "ENCSR000ABC" in content
        assert "GSE99999" in content

    def test_summary_counts(self, tmp_path, sample_dataset, sample_dataset_geo):
        out = tmp_path / "SET_README.md"
        write_set_readme([sample_dataset, sample_dataset_geo], out)
        content = out.read_text(encoding="utf-8")
        # Should mention 2 datasets and total files (2+3=5)
        assert "2" in content  # dataset count

    def test_custom_title(self, tmp_path, sample_dataset):
        out = tmp_path / "README.md"
        write_set_readme([sample_dataset], out, title="My Custom Pull")
        content = out.read_text(encoding="utf-8")
        assert "My Custom Pull" in content

    def test_extra_notes_appended(self, tmp_path, sample_dataset):
        out = tmp_path / "README.md"
        write_set_readme([sample_dataset], out, extra_notes="Processed 2026-06-19.")
        content = out.read_text(encoding="utf-8")
        assert "Processed 2026-06-19." in content

    def test_design_notes_section(self, tmp_path, sample_dataset):
        out = tmp_path / "README.md"
        write_set_readme([sample_dataset], out)
        content = out.read_text(encoding="utf-8")
        # sample_dataset has a design_note — should appear in the set readme
        assert "Two replicates" in content

    def test_empty_dataset_list(self, tmp_path):
        out = tmp_path / "README.md"
        write_set_readme([], out)
        content = out.read_text(encoding="utf-8")
        assert "0 dataset" in content

    def test_creates_parent_dirs(self, tmp_path, sample_dataset):
        out = tmp_path / "nested" / "SET_README.md"
        write_set_readme([sample_dataset], out)
        assert out.exists()


# ===========================================================================
# 5. Integration — compose multiple exporters on a single synthetic pull
# ===========================================================================

class TestExporterIntegration:
    """
    Simulate a full "pull + export" pipeline using only in-memory data.
    Verify all four exporter outputs are well-formed and cross-reference each
    other correctly.
    """

    def test_full_pipeline_export(
        self, tmp_path,
        sample_dataset, sample_track_files,
        paired_seq_run, single_seq_run,
    ):
        out_dir = tmp_path / "pull_output"
        out_dir.mkdir()

        # 1. nf-core samplesheet
        ss_path = out_dir / "samplesheet.csv"
        write_nfcore_samplesheet(
            [paired_seq_run, single_seq_run], ss_path, strandedness="reverse"
        )
        assert ss_path.exists()
        with open(ss_path, newline="", encoding="utf-8") as fh:
            ss_rows = list(csv.DictReader(fh))
        # Only paired_seq_run and single_seq_run (both have URLs)
        assert len(ss_rows) == 2
        assert all(r["strandedness"] == "reverse" for r in ss_rows)

        # 2. RELI index (minimal)
        fake_paths = [
            out_dir / "ENCFF001QKI.narrowPeak",
            out_dir / "ENCFF002QKI.bed",
        ]
        reli_path = out_dir / "clip.index"
        write_reli_index(sample_track_files, fake_paths, reli_path)
        assert reli_path.exists()
        lines = reli_path.read_text(encoding="utf-8").strip().splitlines()
        assert len(lines) == 2
        for line in lines:
            assert "\t" in line

        # 3. Annotated RELI index
        ann_path = out_dir / "clip_annotated.tsv"
        write_reli_index_annotated(sample_track_files, fake_paths, ann_path)
        assert ann_path.exists()
        with open(ann_path, newline="", encoding="utf-8") as fh:
            ann_rows = list(csv.DictReader(fh, delimiter="\t"))
        assert len(ann_rows) == 2
        assert all(r["genome"] == "GRCh38" for r in ann_rows)

        # 4. Worksheet
        ws_path = out_dir / "metadata.tsv"
        write_worksheet(
            [sample_dataset], ws_path,
            track_files=sample_track_files,
            seq_runs=[paired_seq_run, single_seq_run],
        )
        assert ws_path.exists()
        ws_text = ws_path.read_text(encoding="utf-8")
        assert "ENCSR000ABC" in ws_text
        assert "SRR12345678" in ws_text

        # 5. Per-dataset README
        readme_path = out_dir / "README.md"
        write_dataset_readme(
            sample_dataset, readme_path,
            track_files=sample_track_files,
            seq_runs=[paired_seq_run],
            samplesheet_path=ss_path,
            reli_index_path=reli_path,
        )
        assert readme_path.exists()
        readme_text = readme_path.read_text(encoding="utf-8")
        # Must reference the generated pipeline inputs
        assert "samplesheet.csv" in readme_text
        assert "clip.index" in readme_text
        # Must contain embedded JSON
        assert "```json" in readme_text

        # 6. Set-level README
        set_readme = out_dir / "PULL_README.md"
        write_set_readme([sample_dataset], set_readme, title="QKI eCLIP Pull")
        assert set_readme.exists()
        sr_text = set_readme.read_text(encoding="utf-8")
        assert "QKI eCLIP Pull" in sr_text
        assert "ENCSR000ABC" in sr_text
