"""
tests/test_base_adapter.py — tests for SourceAdapter ABC + ignored_filters logic.
"""

import pytest
from biotrax.sources.base import SourceAdapter, KNOWN_CAPABILITIES
from biotrax.core import Dataset, TrackFile, SeqRun


# ---------------------------------------------------------------------------
# Minimal concrete adapter for testing
# ---------------------------------------------------------------------------

class DummyPeakAdapter(SourceAdapter):
    name = "DummyPeak"
    description = "A test-only peak adapter"
    supported_filters = ["target", "assay", "biosample"]
    capabilities = {"search", "list_files", "download"}

    def search(self, target=None, assay=None, biosample=None, genome=None,
               organism="Homo sapiens", filters=None, raw_query=None, limit=50):
        ignored = self._extract_ignored(filters, self.supported_filters)
        return [
            Dataset(
                source=self.name,
                dataset_id="DUMMY001",
                target=target,
                assay=assay,
                biosample=biosample,
                ignored_filters=ignored,
            )
        ]

    def list_files(self, dataset_or_id, *, output_type=None, file_format=None, genome=None):
        ds_id = self._dataset_id(dataset_or_id)
        return [
            TrackFile(
                source=self.name,
                dataset_id=ds_id,
                file_id="DUMMYFILE001",
                url="https://example.com/dummy.bed",
                output_type=output_type,
                file_format=file_format or "bed",
            )
        ]


class DummySeqAdapter(SourceAdapter):
    name = "DummySeq"
    description = "A test-only sequence adapter"
    supported_filters = ["organism", "library_strategy"]
    capabilities = {"search", "list_runs", "download", "doi_resolve"}

    def search(self, target=None, assay=None, biosample=None, genome=None,
               organism="Homo sapiens", filters=None, raw_query=None, limit=50):
        ignored = self._extract_ignored(filters, self.supported_filters)
        return [
            Dataset(
                source=self.name,
                dataset_id="PRJNA99999",
                ignored_filters=ignored,
            )
        ]

    def list_runs(self, dataset_or_id):
        return [
            SeqRun(
                run_accession="SRR99999999",
                fastq_urls=["ftp://example.com/r1.fastq.gz"],
            )
        ]


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

class TestDummyPeakAdapter:
    def test_search_returns_datasets(self):
        adapter = DummyPeakAdapter()
        results = adapter.search(target="QKI", assay="eCLIP")
        assert len(results) == 1
        assert results[0].target == "QKI"

    def test_ignored_filters_populated(self):
        adapter = DummyPeakAdapter()
        results = adapter.search(
            target="QKI",
            filters={"lab": "Yeo", "assembly": "hg38"},  # not in supported_filters
        )
        assert "lab" in results[0].ignored_filters
        assert "assembly" in results[0].ignored_filters

    def test_known_filter_not_ignored(self):
        adapter = DummyPeakAdapter()
        results = adapter.search(filters={"target": "CTCF"})
        assert "target" not in results[0].ignored_filters

    def test_list_files_returns_trackfiles(self):
        adapter = DummyPeakAdapter()
        files = adapter.list_files("DUMMY001", output_type="peaks")
        assert len(files) == 1
        assert files[0].output_type == "peaks"

    def test_list_runs_raises_not_implemented(self):
        adapter = DummyPeakAdapter()
        with pytest.raises(NotImplementedError):
            adapter.list_runs("DUMMY001")

    def test_capabilities_dict(self):
        adapter = DummyPeakAdapter()
        d = adapter.capabilities_dict()
        assert d["name"] == "DummyPeak"
        assert "search" in d["capabilities"]
        assert "list_files" in d["capabilities"]
        assert "list_runs" not in d["capabilities"]

    def test_extract_ignored_empty_filters(self):
        assert DummyPeakAdapter._extract_ignored(None, ["a", "b"]) == []
        assert DummyPeakAdapter._extract_ignored({}, ["a", "b"]) == []

    def test_dataset_id_helper_str(self):
        assert DummyPeakAdapter._dataset_id("ENCSR000ABC") == "ENCSR000ABC"

    def test_dataset_id_helper_dataset(self):
        ds = Dataset(source="ENCODE", dataset_id="ENCSR000ABC")
        assert DummyPeakAdapter._dataset_id(ds) == "ENCSR000ABC"


class TestDummySeqAdapter:
    def test_search_returns_datasets(self):
        adapter = DummySeqAdapter()
        results = adapter.search()
        assert len(results) == 1

    def test_list_runs_returns_runs(self):
        adapter = DummySeqAdapter()
        runs = adapter.list_runs("PRJNA99999")
        assert len(runs) == 1
        assert runs[0].run_accession == "SRR99999999"

    def test_list_files_raises_not_implemented(self):
        adapter = DummySeqAdapter()
        with pytest.raises(NotImplementedError):
            adapter.list_files("PRJNA99999")

    def test_ignored_filters_for_unknown_key(self):
        adapter = DummySeqAdapter()
        results = adapter.search(filters={"biosample": "K562"})  # not in supported
        assert "biosample" in results[0].ignored_filters


class TestKnownCapabilities:
    def test_all_expected_capabilities_present(self):
        expected = {"search", "list_files", "list_runs", "download", "doi_resolve", "design_note"}
        assert expected == KNOWN_CAPABILITIES
