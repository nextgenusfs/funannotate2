"""
Unit tests for the utilities module.
"""

import json
import os
from unittest.mock import MagicMock, patch

from funannotate2.utilities import (
    create_tmpdir,
    download,
    ensure_busco_lineage,
    merge_coordinates,
    naming_slug,
    readBlocks,
    runSubprocess,
)


class TestMergeCoordinates:
    """Tests for the merge_coordinates function."""

    def test_empty_list(self):
        """Test with an empty list."""
        assert merge_coordinates([]) == []

    def test_single_interval(self):
        """Test with a single interval."""
        assert merge_coordinates([[1, 3]]) == [[1, 3]]

    def test_non_overlapping_intervals(self):
        """Test with non-overlapping intervals."""
        assert merge_coordinates([[1, 3], [5, 7], [9, 11]]) == [[1, 3], [5, 7], [9, 11]]

    def test_overlapping_intervals(self):
        """Test with overlapping intervals."""
        assert merge_coordinates([[1, 3], [2, 6], [8, 10], [15, 18]]) == [
            [1, 6],
            [8, 10],
            [15, 18],
        ]

    def test_completely_overlapping_intervals(self):
        """Test with completely overlapping intervals."""
        assert merge_coordinates([[1, 10], [2, 5], [3, 7]]) == [[1, 10]]

    def test_adjacent_intervals(self):
        """Test with adjacent intervals."""
        assert merge_coordinates([[1, 3], [3, 5], [7, 9]]) == [[1, 5], [7, 9]]

    def test_unsorted_intervals(self):
        """Test with unsorted intervals."""
        assert merge_coordinates([[8, 10], [1, 3], [2, 6], [15, 18]]) == [
            [1, 6],
            [8, 10],
            [15, 18],
        ]


class TestNamingSlug:
    """Tests for the naming_slug function."""

    def test_basic_slug(self):
        """Test basic slug generation."""
        assert naming_slug("aspergillus fumigatus", "Af293") == "Aspergillus_fumigatus_Af293"

    def test_lowercase_slug(self):
        """Test lowercase slug generation."""
        assert (
            naming_slug("Aspergillus fumigatus", "Af293", lowercase=True)
            == "aspergillus_fumigatus_Af293"
        )

    def test_no_strain(self):
        """Test slug generation without strain."""
        assert naming_slug("Aspergillus fumigatus", None) == "Aspergillus_fumigatus"

    def test_strain_with_spaces(self):
        """Test slug generation with spaces in strain."""
        assert naming_slug("Aspergillus fumigatus", "Af 293") == "Aspergillus_fumigatus_Af293"


class TestCreateTmpdir:
    """Tests for the create_tmpdir function."""

    def test_create_tmpdir_with_outdir(self, temp_dir):
        """A unique <base>_<uuid> subdir is created inside the supplied volume."""
        tmpdir = create_tmpdir(temp_dir, base="test")
        assert os.path.exists(tmpdir)
        assert os.path.isdir(tmpdir)
        assert tmpdir.startswith(os.path.abspath(temp_dir) + os.sep)
        assert os.path.basename(tmpdir).startswith("test_")
        assert os.path.abspath(tmpdir) != os.path.abspath(temp_dir)

    def test_create_tmpdir_with_tmp(self):
        """Supplying /tmp still yields a unique subdir inside /tmp."""
        tmpdir = create_tmpdir("/tmp", base="test")
        try:
            assert os.path.exists(tmpdir)
            assert os.path.isdir(tmpdir)
            assert tmpdir.startswith("/tmp" + os.sep)
            assert os.path.basename(tmpdir).startswith("test_")
        finally:
            if os.path.isdir(tmpdir):
                os.rmdir(tmpdir)

    def test_create_tmpdir_without_outdir(self):
        """With no outdir, a unique subdir is created under tempfile.gettempdir()."""
        import tempfile as _tempfile

        tmpdir = create_tmpdir(None, base="test")
        try:
            assert os.path.exists(tmpdir)
            assert os.path.isdir(tmpdir)
            assert tmpdir.startswith(
                os.path.abspath(_tempfile.gettempdir()) + os.sep
            )
        finally:
            if os.path.isdir(tmpdir):
                os.rmdir(tmpdir)

    def test_create_tmpdir_calls_are_unique(self, temp_dir):
        """Successive calls with the same parent never collide."""
        a = create_tmpdir(temp_dir, base="test")
        b = create_tmpdir(temp_dir, base="test")
        assert a != b
        assert os.path.isdir(a)
        assert os.path.isdir(b)

    def test_create_tmpdir_parent_not_existing(self, temp_dir):
        """If the supplied parent does not yet exist, it is created along with the subdir."""
        missing_parent = os.path.join(temp_dir, "does", "not", "exist")
        tmpdir = create_tmpdir(missing_parent, base="test")
        assert os.path.isdir(tmpdir)
        assert tmpdir.startswith(os.path.abspath(missing_parent) + os.sep)


class TestReadBlocks:
    """Tests for the readBlocks function."""

    def test_read_blocks(self):
        """Test reading blocks from a source."""
        source = [
            "# Block 1",
            "Line 1",
            "Line 2",
            "# Block 2",
            "Line 3",
            "Line 4",
            "# Block 3",
            "Line 5",
        ]
        blocks = list(readBlocks(source, "#"))
        assert len(blocks) == 3
        assert blocks[0] == ["# Block 1", "Line 1", "Line 2"]
        assert blocks[1] == ["# Block 2", "Line 3", "Line 4"]
        assert blocks[2] == ["# Block 3", "Line 5"]

    def test_read_blocks_empty_source(self):
        """Test reading blocks from an empty source."""
        blocks = list(readBlocks([], "#"))
        assert len(blocks) == 1
        assert blocks[0] == []

    def test_read_blocks_no_pattern(self):
        """Test reading blocks with no pattern match."""
        source = ["Line 1", "Line 2", "Line 3"]
        blocks = list(readBlocks(source, "#"))
        assert len(blocks) == 1
        assert blocks[0] == ["Line 1", "Line 2", "Line 3"]


class TestRunSubprocess:
    """Regression tests for subprocess logging behavior."""

    @patch("funannotate2.utilities.subprocess.Popen")
    @patch("funannotate2.memory.MemoryMonitor")
    def test_monitoring_keeps_memory_report_out_of_callable_logs(
        self, mock_monitor_cls, mock_popen, tmp_path, monkeypatch
    ):
        """Memory monitoring should not emit formatted reports via callable logs."""
        process = MagicMock()
        process.pid = 12345
        process.returncode = 0
        process.stdout = ""
        process.stderr = ""
        process.communicate.return_value = ("", "")
        mock_popen.return_value = process

        mock_monitor = mock_monitor_cls.return_value
        mock_monitor.monitor_process.return_value = {
            "process_name": "snap-scaffold_1.fasta",
            "duration_seconds": 1.5,
            "peak_rss_mb": 10.0,
            "peak_vms_mb": 20.0,
            "avg_rss_mb": 9.0,
            "avg_vms_mb": 19.0,
            "sample_count": 2,
            "samples": [],
        }

        messages = []
        monkeypatch.setenv("FUNANNOTATE2_OUTPUT_DIR", str(tmp_path))

        runSubprocess(
            ["snap", "input.fasta"],
            messages.append,
            cwd=str(tmp_path),
            monitor_memory=True,
            process_name="snap-scaffold_1.fasta",
        )

        assert messages == []

        memory_log = tmp_path / "logfiles" / "predict-abinitio-memory-monitoring.jsonl"
        assert memory_log.exists()

        records = [json.loads(line) for line in memory_log.read_text().splitlines()]
        assert len(records) == 1
        assert records[0]["process_name"] == "snap-scaffold_1.fasta"
        assert records[0]["tool_name"] == "snap"
        assert records[0]["memory_stats"]["peak_rss_mb"] == 10.0

    @patch("funannotate2.utilities.subprocess.Popen")
    @patch("funannotate2.memory.MemoryMonitor")
    def test_monitoring_does_not_debug_log_formatted_memory_report(
        self, mock_monitor_cls, mock_popen, tmp_path, monkeypatch
    ):
        """Detailed memory reports should stay out of the normal logfile path."""
        process = MagicMock()
        process.pid = 12345
        process.returncode = 0
        process.stdout = ""
        process.stderr = ""
        process.communicate.return_value = ("", "")
        mock_popen.return_value = process

        mock_monitor = mock_monitor_cls.return_value
        mock_monitor.monitor_process.return_value = {
            "process_name": "snap-scaffold_1.fasta",
            "duration_seconds": 1.5,
            "peak_rss_mb": 10.0,
            "peak_vms_mb": 20.0,
            "avg_rss_mb": 9.0,
            "avg_vms_mb": 19.0,
            "sample_count": 2,
            "samples": [],
        }

        logger = MagicMock()
        monkeypatch.setenv("FUNANNOTATE2_OUTPUT_DIR", str(tmp_path))

        runSubprocess(
            ["snap", "input.fasta"],
            logger,
            cwd=str(tmp_path),
            monitor_memory=True,
            process_name="snap-scaffold_1.fasta",
        )

        debug_messages = [call.args[0] for call in logger.debug.call_args_list]
        assert "snap input.fasta" in debug_messages
        assert not any("Memory usage for" in message for message in debug_messages)


class TestDownload:
    """Tests for the download function."""

    @patch("funannotate2.utilities.requests.get")
    @patch("funannotate2.utilities.requests.head")
    def test_download_from_scratch(self, mock_head, mock_get, tmp_path):
        """Test downloading a file from scratch."""
        dest = tmp_path / "test_file.txt"

        # Mock requests.head
        mock_head_resp = MagicMock()
        mock_head_resp.status_code = 200
        mock_head_resp.headers = {"Content-Length": "10"}
        mock_head.return_value.__enter__.return_value = mock_head_resp

        # Mock requests.get
        mock_get_resp = MagicMock()
        mock_get_resp.status_code = 200
        mock_get_resp.iter_content.return_value = [b"0123456789"]
        mock_get.return_value.__enter__.return_value = mock_get_resp

        download("https://example.com/file.txt", str(dest))

        assert dest.exists()
        assert dest.read_bytes() == b"0123456789"
        mock_get.assert_called_once_with(
            "https://example.com/file.txt",
            stream=True,
            timeout=60,
            headers={},
        )
        assert not (tmp_path / "test_file.txt.part").exists()

    @patch("funannotate2.utilities.requests.get")
    @patch("funannotate2.utilities.requests.head")
    def test_download_resume(self, mock_head, mock_get, tmp_path):
        """Test resuming a partial download using range requests."""
        dest = tmp_path / "test_file.txt"
        part = tmp_path / "test_file.txt.part"
        part.write_bytes(b"01234")  # Partial file of 5 bytes

        # Mock requests.head
        mock_head_resp = MagicMock()
        mock_head_resp.status_code = 200
        mock_head_resp.headers = {"Content-Length": "10"}
        mock_head.return_value.__enter__.return_value = mock_head_resp

        # Mock requests.get (returns range)
        mock_get_resp = MagicMock()
        mock_get_resp.status_code = 206
        mock_get_resp.iter_content.return_value = [b"56789"]
        mock_get.return_value.__enter__.return_value = mock_get_resp

        download("https://example.com/file.txt", str(dest))

        assert dest.exists()
        assert not part.exists()
        assert dest.read_bytes() == b"0123456789"
        mock_get.assert_called_once_with(
            "https://example.com/file.txt",
            stream=True,
            timeout=60,
            headers={"Range": "bytes=5-"},
        )

    @patch("funannotate2.utilities.requests.get")
    @patch("funannotate2.utilities.requests.head")
    def test_download_already_complete(self, mock_head, mock_get, tmp_path):
        """Test that if the file is already complete, no download request is made."""
        dest = tmp_path / "test_file.txt"
        dest.write_bytes(b"0123456789")  # 10 bytes

        # Mock requests.head
        mock_head_resp = MagicMock()
        mock_head_resp.status_code = 200
        mock_head_resp.headers = {"Content-Length": "10"}
        mock_head.return_value.__enter__.return_value = mock_head_resp

        download("https://example.com/file.txt", str(dest))

        # Check that get was never called
        mock_get.assert_not_called()
        assert dest.read_bytes() == b"0123456789"


class TestEnsureBuscoLineage:
    """Tests for ensure_busco_lineage and BUSCO_DOWNLOAD_PATH handling (Issue #101)."""

    def test_uses_busco_download_path_when_set(self, tmp_path, monkeypatch):
        """Uses BUSCO_DOWNLOAD_PATH over FUNANNOTATE2_DB when set."""
        busco_cache = tmp_path / "busco_cache"
        f2_db = tmp_path / "f2_db"
        lineage_dir = busco_cache / "fungi_odb12"
        lineage_dir.mkdir(parents=True)

        monkeypatch.setitem(
            __import__("funannotate2.config", fromlist=["env"]).env,
            "BUSCO_DOWNLOAD_PATH",
            str(busco_cache),
        )
        monkeypatch.setitem(
            __import__("funannotate2.config", fromlist=["env"]).env,
            "FUNANNOTATE2_DB",
            str(f2_db),
        )
        monkeypatch.setattr("funannotate2.utilities.get_odb_version", lambda _: "odb12")
        monkeypatch.setattr(
            "funannotate2.utilities.load_json",
            lambda _: {
                "busco": {
                    "fungi": ["https://example.com/fungi_odb12.tar.gz", "fungi_odb12"]
                }
            },
        )

        logger = MagicMock()
        result = ensure_busco_lineage("fungi", logger)
        assert result == str(lineage_dir)

    def test_supports_standard_busco_lineages_subdir(self, tmp_path, monkeypatch):
        """Finds existing lineage under <BUSCO_DOWNLOAD_PATH>/lineages/<lineage>."""
        busco_cache = tmp_path / "busco_downloads"
        lineage_dir = busco_cache / "lineages" / "fungi_odb12"
        lineage_dir.mkdir(parents=True)

        monkeypatch.setitem(
            __import__("funannotate2.config", fromlist=["env"]).env,
            "BUSCO_DOWNLOAD_PATH",
            str(busco_cache),
        )
        monkeypatch.setitem(
            __import__("funannotate2.config", fromlist=["env"]).env,
            "FUNANNOTATE2_DB",
            False,
        )
        monkeypatch.setattr("funannotate2.utilities.get_odb_version", lambda _: "odb12")
        monkeypatch.setattr(
            "funannotate2.utilities.load_json",
            lambda _: {
                "busco": {
                    "fungi": ["https://example.com/fungi_odb12.tar.gz", "fungi_odb12"]
                }
            },
        )

        logger = MagicMock()
        result = ensure_busco_lineage("fungi", logger)
        assert result == str(lineage_dir)

    def test_falls_back_to_funannotate2_db_when_busco_download_path_unset(
        self, tmp_path, monkeypatch
    ):
        """Falls back to FUNANNOTATE2_DB when BUSCO_DOWNLOAD_PATH is not set."""
        f2_db = tmp_path / "f2_db"
        lineage_dir = f2_db / "fungi_odb12"
        lineage_dir.mkdir(parents=True)

        monkeypatch.setitem(
            __import__("funannotate2.config", fromlist=["env"]).env,
            "BUSCO_DOWNLOAD_PATH",
            False,
        )
        monkeypatch.delenv("BUSCO_DOWNLOAD_PATH", raising=False)
        monkeypatch.setitem(
            __import__("funannotate2.config", fromlist=["env"]).env,
            "FUNANNOTATE2_DB",
            str(f2_db),
        )
        monkeypatch.setattr("funannotate2.utilities.get_odb_version", lambda _: "odb12")
        monkeypatch.setattr(
            "funannotate2.utilities.load_json",
            lambda _: {
                "busco": {
                    "fungi": ["https://example.com/fungi_odb12.tar.gz", "fungi_odb12"]
                }
            },
        )

        logger = MagicMock()
        result = ensure_busco_lineage("fungi", logger)
        assert result == str(lineage_dir)

    @patch("funannotate2.utilities.download")
    def test_downloads_and_creates_busco_download_path_dir_when_missing(
        self, mock_download, tmp_path, monkeypatch
    ):
        """Creates BUSCO_DOWNLOAD_PATH directory and extracts lineage into it when missing."""
        import io
        import tarfile

        busco_cache = tmp_path / "new_busco_cache"

        monkeypatch.setitem(
            __import__("funannotate2.config", fromlist=["env"]).env,
            "BUSCO_DOWNLOAD_PATH",
            str(busco_cache),
        )
        monkeypatch.setitem(
            __import__("funannotate2.config", fromlist=["env"]).env,
            "FUNANNOTATE2_DB",
            str(tmp_path / "f2_db"),
        )
        monkeypatch.setattr("funannotate2.utilities.get_odb_version", lambda _: "odb12")
        monkeypatch.setattr(
            "funannotate2.utilities.load_json",
            lambda _: {
                "busco": {
                    "fungi": ["https://example.com/fungi_odb12.tar.gz", "fungi_odb12"]
                }
            },
        )

        def fake_download(url, dest, wget=False):
            with tarfile.open(dest, "w:gz") as tar:
                data = b"name=fungi_odb12\n"
                info = tarfile.TarInfo(name="fungi_odb12/dataset.cfg")
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))

        mock_download.side_effect = fake_download

        logger = MagicMock()
        result = ensure_busco_lineage("fungi", logger)
        assert result == str(busco_cache / "fungi_odb12")
        assert (busco_cache / "fungi_odb12" / "dataset.cfg").is_file()
        assert not (busco_cache / "fungi_odb12.tar.gz").exists()

