"""
tests/test_core.py — unit tests for biotrax.core (no network required).
"""

import json
import os
import pytest
from pathlib import Path
from biotrax.core import (
    Dataset,
    TrackFile,
    SeqRun,
    normalize_genome,
    filesystem_slug,
    get_default_download_root,
    BioTraxHTTPClient,
    _leaf_dir,
)


# ---------------------------------------------------------------------------
# get_default_download_root
# ---------------------------------------------------------------------------

class TestGetDefaultDownloadRoot:
    def test_returns_path_instance(self, monkeypatch):
        monkeypatch.delenv("BIOTRAX_DOWNLOAD_ROOT", raising=False)
        result = get_default_download_root()
        assert isinstance(result, Path)

    def test_home_fallback_when_env_unset(self, monkeypatch):
        monkeypatch.delenv("BIOTRAX_DOWNLOAD_ROOT", raising=False)
        result = get_default_download_root()
        assert result == Path.home() / "BioTrax"

    def test_env_var_overrides_home(self, monkeypatch, tmp_path):
        monkeypatch.setenv("BIOTRAX_DOWNLOAD_ROOT", str(tmp_path / "custom_root"))
        result = get_default_download_root()
        assert result == tmp_path / "custom_root"

    def test_empty_env_var_falls_back_to_home(self, monkeypatch):
        monkeypatch.setenv("BIOTRAX_DOWNLOAD_ROOT", "")
        result = get_default_download_root()
        assert result == Path.home() / "BioTrax"

    def test_whitespace_only_env_var_falls_back_to_home(self, monkeypatch):
        monkeypatch.setenv("BIOTRAX_DOWNLOAD_ROOT", "   ")
        result = get_default_download_root()
        assert result == Path.home() / "BioTrax"


# ---------------------------------------------------------------------------
# normalize_genome
# ---------------------------------------------------------------------------

class TestNormalizeGenome:
    def test_hg38_to_GRCh38(self):
        assert normalize_genome("hg38") == "GRCh38"

    def test_GRCh38_passthrough(self):
        assert normalize_genome("GRCh38") == "GRCh38"

    def test_case_insensitive(self):
        assert normalize_genome("HG38") == "GRCh38"
        assert normalize_genome("grch38") == "GRCh38"

    def test_hg19_to_GRCh37(self):
        assert normalize_genome("hg19") == "GRCh37"

    def test_mm10_to_GRCm38(self):
        assert normalize_genome("mm10") == "GRCm38"

    def test_none_returns_default(self):
        assert normalize_genome(None) == "GRCh38"

    def test_unknown_passes_through(self):
        assert normalize_genome("T2T-CHM13") == "T2T-CHM13"


# ---------------------------------------------------------------------------
# filesystem_slug
# ---------------------------------------------------------------------------

class TestFilesystemSlug:
    def test_spaces_to_hyphen(self):
        assert filesystem_slug("QKI eCLIP") == "QKI-eCLIP"

    def test_slash_to_hyphen(self):
        assert filesystem_slug("a/b") == "a-b"

    def test_double_underscore_preserved(self):
        s = "CTCF__ChIP-seq__HepG2__ENCSR000BKN"
        assert filesystem_slug(s) == s

    def test_parens_brackets_removed(self):
        result = filesystem_slug("my dataset (v2) [hg38]")
        assert result == "my-dataset-v2-hg38"

    def test_consecutive_hyphens_collapsed(self):
        result = filesystem_slug("a  b  c")
        assert result == "a-b-c"

    def test_truncation(self):
        s = "a" * 100
        assert len(filesystem_slug(s, max_len=80)) == 80

    def test_strips_leading_trailing_hyphens(self):
        assert filesystem_slug("-foo-") == "foo"


# ---------------------------------------------------------------------------
# Dataset dataclass
# ---------------------------------------------------------------------------

class TestDataset:
    def test_defaults(self):
        ds = Dataset(source="ENCODE", dataset_id="ENCSR000ABC")
        assert ds.organism == "Homo sapiens"
        assert ds.extra == {}
        assert ds.ignored_filters == []

    def test_to_dict_json_serializable(self):
        ds = Dataset(source="GEO", dataset_id="GSE12345", pmid="12345678")
        d = ds.to_dict()
        assert isinstance(d, dict)
        # Must be JSON-serializable
        json.dumps(d)
        assert d["pmid"] == "12345678"

    def test_to_json(self):
        ds = Dataset(source="ENCODE", dataset_id="ENCSR000ABC")
        j = ds.to_json()
        loaded = json.loads(j)
        assert loaded["dataset_id"] == "ENCSR000ABC"


# ---------------------------------------------------------------------------
# TrackFile dataclass
# ---------------------------------------------------------------------------

class TestTrackFile:
    def test_to_dict_parent_is_id(self):
        ds = Dataset(source="ENCODE", dataset_id="ENCSR000ABC")
        tf = TrackFile(
            source="ENCODE", dataset_id="ENCSR000ABC",
            file_id="ENCFF001ABC", url="https://example.com/file.bed",
            parent=ds,
        )
        d = tf.to_dict()
        # parent should be the string ID, not the full Dataset dict
        assert d["parent"] == "ENCSR000ABC"
        json.dumps(d)  # must be serializable


# ---------------------------------------------------------------------------
# SeqRun dataclass
# ---------------------------------------------------------------------------

class TestSeqRun:
    def test_defaults(self):
        run = SeqRun(run_accession="SRR12345678")
        assert run.fastq_urls == []
        assert run.fastq_md5 == []
        assert run.organism == "Homo sapiens"

    def test_to_dict_json_serializable(self):
        run = SeqRun(
            run_accession="SRR12345678",
            fastq_urls=["ftp://example.com/r1.fastq.gz"],
            fastq_md5=["abc123"],
        )
        d = run.to_dict()
        json.dumps(d)
        assert d["run_accession"] == "SRR12345678"


# ---------------------------------------------------------------------------
# _leaf_dir (layout logic)
# ---------------------------------------------------------------------------

class TestLeafDir:
    def test_trackfile_layout(self, tmp_path):
        ds = Dataset(source="ENCODE", dataset_id="ENCSR000ABC",
                     target="QKI", assay="eCLIP", biosample="K562")
        tf = TrackFile(
            source="ENCODE", dataset_id="ENCSR000ABC", file_id="ENCFF001",
            target="QKI", assay="eCLIP", biosample="K562", genome="GRCh38",
            parent=ds,
        )
        leaf = _leaf_dir(tmp_path, tf)
        # Should be: <root>/ENCODE/GRCh38/QKI__eCLIP__K562__ENCSR000ABC/
        assert leaf.parts[-3] == "ENCODE"
        assert leaf.parts[-2] == "GRCh38"
        assert "QKI" in leaf.parts[-1]

    def test_seqrun_layout(self, tmp_path):
        ds = Dataset(source="SRA-ENA", dataset_id="PRJNA12345")
        run = SeqRun(run_accession="SRR12345", study="SRP001", parent=ds)
        leaf = _leaf_dir(tmp_path, run)
        assert "SRA-ENA" in str(leaf)
        assert "SRR12345" in str(leaf)


# ---------------------------------------------------------------------------
# BioTraxHTTPClient — basic construction (no network)
# ---------------------------------------------------------------------------

class TestBioTraxHTTPClient:
    def test_instantiation(self):
        client = BioTraxHTTPClient()
        assert client is not None
        client.close()

    def test_context_manager(self):
        with BioTraxHTTPClient() as client:
            assert client is not None
