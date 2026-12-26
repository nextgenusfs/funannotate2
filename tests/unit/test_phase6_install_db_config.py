"""Phase 6 unit tests for install, database, config, help_formatter, and utilities."""

import argparse
import io
import json
import os
import subprocess
import tarfile
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import pytest
import requests

from funannotate2 import config, database, install
from funannotate2.help_formatter import MyHelpFormatter, MyParser
from funannotate2.utilities import download, ensure_busco_lineage


class TestInstallHardening:
    def test_calcmd5remote_returns_none_on_request_error(self):
        with patch(
            "funannotate2.install.requests.head",
            side_effect=requests.exceptions.ConnectionError("boom"),
        ):
            assert install.calcmd5remote("https://example.com/db.gz") is None

    def test_remote_md5_updated_three_state(self):
        with patch("funannotate2.install.calcmd5remote", return_value=None):
            assert install.remote_md5_updated("https://example.com/db", "abc") is None
        with patch("funannotate2.install.calcmd5remote", return_value="abc"):
            assert install.remote_md5_updated("https://example.com/db", "abc") is False
        with patch("funannotate2.install.calcmd5remote", return_value="def"):
            assert install.remote_md5_updated("https://example.com/db", "abc") == "def"

    def test_install_exits_nonzero_when_db_env_unset(self, monkeypatch):
        monkeypatch.setitem(config.env, "FUNANNOTATE2_DB", False)
        monkeypatch.delenv("FUNANNOTATE2_DB", raising=False)
        args = SimpleNamespace(show=False, db=["merops"], force=False, update=False, wget=False)
        with pytest.raises(SystemExit) as exc:
            install.install(args)
        assert exc.value.code == 1

    def test_install_exits_nonzero_when_no_db_specified(self, tmp_path, monkeypatch):
        monkeypatch.setitem(config.env, "FUNANNOTATE2_DB", str(tmp_path))
        args = SimpleNamespace(show=False, db=None, force=False, update=False, wget=False)
        with pytest.raises(SystemExit) as exc:
            install.install(args)
        assert exc.value.code == 1

    def test_install_update_keeps_db_when_remote_md5_none(self, tmp_path, monkeypatch):
        monkeypatch.setitem(config.env, "FUNANNOTATE2_DB", str(tmp_path))
        db_info_path = tmp_path / "funannotate-db-info.json"
        existing_entry = {
            "type": "diamond",
            "db": str(tmp_path / "merops.dmnd"),
            "version": "1.0",
            "date": "2026-01-01",
            "n_records": 10,
            "md5": "abc123",
        }
        db_info_path.write_text(json.dumps({"merops": existing_entry}))

        args = SimpleNamespace(show=False, db=["merops"], force=False, update=True, wget=False)
        with (
            patch("funannotate2.install.requests.get", side_effect=OSError("offline")),
            patch("funannotate2.install.remote_md5_updated", return_value=None),
            patch("funannotate2.install.meropsDB") as mock_merops,
        ):
            install.install(args)
            mock_merops.assert_not_called()

        saved = json.loads(db_info_path.read_text())
        assert saved["merops"] == existing_entry

    def test_curated_db_counts_records_and_uses_parsed_date(self, tmp_path, monkeypatch):
        monkeypatch.setitem(config.env, "FUNANNOTATE2_DB", str(tmp_path))
        monkeypatch.setattr(install, "DBURL", {"gene2product": "https://example.com/g2p.txt"})
        monkeypatch.setattr(install, "today", "2099-12-31")
        monkeypatch.setattr(install, "logger", MagicMock())

        def fake_download(url, dest, wget=False):
            with open(dest, "w") as fh:
                fh.write("#version 1.5\n")
                fh.write("#Date 03-14-2025\n")
                fh.write("# comment line\n")
                fh.write("\n")
                fh.write("abc1\tproduct one\n")
                fh.write("abc2\tproduct two\n")

        with (
            patch("funannotate2.install.calcmd5remote", return_value="md5val"),
            patch("funannotate2.install.download", side_effect=fake_download),
        ):
            res = install.curatedDB()

        assert res["version"] == "1.5"
        assert res["date"] == "2025-03-14"
        assert res["n_records"] == 2
        assert res["md5"] == "md5val"

    def test_interpro_db_parses_xml_and_checks_gunzip(self, tmp_path, monkeypatch):
        monkeypatch.setitem(config.env, "FUNANNOTATE2_DB", str(tmp_path))
        monkeypatch.setattr(
            install,
            "DBURL",
            {
                "interpro": "https://example.com/interpro.xml.gz",
                "interpro-tsv": "https://example.com/interpro.tsv",
            },
        )
        monkeypatch.setattr(install, "today", "2026-12-26")
        monkeypatch.setattr(install, "logger", MagicMock())

        def fake_download(url, dest, wget=False):
            with open(dest, "w") as fh:
                fh.write("placeholder")

        xml_path = tmp_path / "interpro.xml"

        def fake_run(cmd, cwd=None, check=False):
            assert check is True
            xml_path.write_text(
                '<interprodb><release>'
                '<dbinfo dbname="INTERPRO" entry_count="42" version="99.0" file_date="15-Jan-25"/>'
                '</release></interprodb>'
            )

        with (
            patch("funannotate2.install.calcmd5remote", return_value="iprmd5"),
            patch("funannotate2.install.download", side_effect=fake_download),
            patch("funannotate2.install.subprocess.run", side_effect=fake_run),
        ):
            res = install.interproDB()

        assert res["version"] == "99.0"
        assert res["n_records"] == 42
        assert res["date"] == "2025-01-15"


class TestUtilitiesHardening:
    @pytest.mark.parametrize(
        "alias,expected_dir",
        [
            ("cetartiodactyla", "artiodactyla_odb12.2"),
            ("eudicots", "eudicotyledons_odb12.2"),
        ],
    )
    def test_ensure_busco_lineage_resolves_aliases(
        self, alias, expected_dir, tmp_path, monkeypatch
    ):
        lineage_dir = tmp_path / expected_dir
        lineage_dir.mkdir(parents=True)
        monkeypatch.setitem(config.env, "BUSCO_DOWNLOAD_PATH", str(tmp_path))
        logger = MagicMock()
        result = ensure_busco_lineage(alias, logger)
        assert result == str(lineage_dir)

    def test_ensure_busco_lineage_extracts_tarball_safely(self, tmp_path, monkeypatch):
        monkeypatch.setitem(config.env, "BUSCO_DOWNLOAD_PATH", str(tmp_path))
        monkeypatch.setattr(
            "funannotate2.utilities.load_json",
            lambda _: {
                "busco": {
                    "eudicots": [
                        "https://example.com/eudicotyledons_odb12.2.tar.gz",
                        "eudicotyledons_odb12.2",
                    ]
                }
            },
        )

        def fake_download(url, dest, wget=False):
            with tarfile.open(dest, "w:gz") as tar:
                data = b"name=eudicotyledons_odb12.2\n"
                info = tarfile.TarInfo(name="eudicotyledons_odb12.2/dataset.cfg")
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))

        logger = MagicMock()
        with patch("funannotate2.utilities.download", side_effect=fake_download):
            result = ensure_busco_lineage("eudicots", logger)

        assert result == str(tmp_path / "eudicotyledons_odb12.2")
        assert (tmp_path / "eudicotyledons_odb12.2" / "dataset.cfg").is_file()

    def test_ensure_busco_lineage_exits_on_unknown(self, tmp_path, monkeypatch):
        monkeypatch.setitem(config.env, "BUSCO_DOWNLOAD_PATH", str(tmp_path))
        logger = MagicMock()
        with pytest.raises(SystemExit) as exc:
            ensure_busco_lineage("nonexistent_lineage_xyz", logger)
        assert exc.value.code == 1

    def test_download_wget_failure_raises(self, tmp_path):
        dest = tmp_path / "file.bin"
        with patch(
            "funannotate2.utilities.subprocess.run",
            side_effect=subprocess.CalledProcessError(1, ["wget"]),
        ):
            with pytest.raises(subprocess.CalledProcessError):
                download("https://example.com/file.bin", str(dest), wget=True)


class TestDatabaseHardening:
    def test_species_exits_nonzero_when_db_unset(self, monkeypatch):
        monkeypatch.setitem(config.env, "FUNANNOTATE2_DB", False)
        monkeypatch.delenv("FUNANNOTATE2_DB", raising=False)
        args = SimpleNamespace(load=None, delete=None, format="table")
        with pytest.raises(SystemExit) as exc:
            database.species(args)
        assert exc.value.code == 1

    def test_species_delete_rejects_path_traversal(self, tmp_path, monkeypatch):
        monkeypatch.setitem(config.env, "FUNANNOTATE2_DB", str(tmp_path))
        args = SimpleNamespace(load=None, delete="../escape", format="table")
        with pytest.raises(SystemExit) as exc:
            database.species(args)
        assert exc.value.code == 1

    def test_load_params_uses_canonical_name_and_cleans_staging(self, tmp_path, monkeypatch):
        monkeypatch.setitem(config.env, "FUNANNOTATE2_DB", str(tmp_path))
        snap_src = tmp_path / "src_snap.hmm"
        snap_src.write_text("SNAP")

        paramfile = tmp_path / "arbitrary_filename.json"
        paramfile.write_text(
            json.dumps(
                {
                    "name": "test_species",
                    "species": "Test species",
                    "taxonomy": {},
                    "busco-lineage": "fungi_odb12",
                    "date": "2026-12-26 12:00:00",
                    "user": "tester",
                    "abinitio": {"snap": {"location": str(snap_src)}},
                }
            )
        )

        saved = database.load_params(str(paramfile))
        expected = tmp_path / "pretrained" / "test_species.params.json"
        assert saved == str(expected)
        assert expected.is_file()
        assert (tmp_path / "pretrained" / "test_species" / "snap" / "snap-trained.hmm").is_file()

        # Failure path: missing source file cleans up staging dir
        bad_param = tmp_path / "bad.json"
        bad_param.write_text(
            json.dumps(
                {
                    "name": "bad_species",
                    "species": "Bad species",
                    "taxonomy": {},
                    "busco-lineage": "fungi_odb12",
                    "date": "2026-12-26",
                    "user": "tester",
                    "abinitio": {"snap": {"location": str(tmp_path / "missing.hmm")}},
                }
            )
        )
        with pytest.raises(FileNotFoundError):
            database.load_params(str(bad_param))
        leftover = [
            p.name
            for p in (tmp_path / "pretrained").iterdir()
            if p.name.startswith(".bad_species.")
        ]
        assert leftover == []

    def test_load_params_rejects_traversal_name(self, tmp_path, monkeypatch):
        monkeypatch.setitem(config.env, "FUNANNOTATE2_DB", str(tmp_path))
        paramfile = tmp_path / "evil.json"
        paramfile.write_text(
            json.dumps(
                {
                    "name": "../evil",
                    "species": "Evil",
                    "taxonomy": {},
                    "busco-lineage": None,
                    "date": "",
                    "user": "x",
                    "abinitio": {},
                }
            )
        )
        with pytest.raises(ValueError):
            database.load_params(str(paramfile))

    def test_show_species_handles_none_and_empty_fields(self, tmp_path, monkeypatch):
        monkeypatch.setitem(config.env, "FUNANNOTATE2_DB", str(tmp_path))
        pretrained = tmp_path / "pretrained"
        pretrained.mkdir()
        (pretrained / "sp.params.json").write_text(
            json.dumps(
                {
                    "name": "sp",
                    "species": "Genus species",
                    "busco-lineage": None,
                    "date": "",
                    "user": None,
                    "abinitio": {},
                }
            )
        )
        out = database.show_species(layout="table")
        assert "sp" in out
        assert "Genus species" in out


class TestConfigAndHelpFormatter:
    def test_resolve_env_trailing_slash_and_empty_strings(self, tmp_path):
        aug_dir = tmp_path / "augustus"
        cfg_dir = aug_dir / "config"
        scripts_dir = aug_dir / "scripts"
        cfg_dir.mkdir(parents=True)
        scripts_dir.mkdir(parents=True)

        resolved = config.resolve_env(
            {
                "AUGUSTUS_CONFIG_PATH": f"{cfg_dir}/",
                "FUNANNOTATE2_DB": "",
                "BUSCO_DOWNLOAD_PATH": "",
            }
        )
        assert resolved["AUGUSTUS_BASE"] == str(scripts_dir)
        assert resolved["FUNANNOTATE2_DB"] is False
        assert resolved["BUSCO_DOWNLOAD_PATH"] is False

    def test_polyphaga_taxonomy_is_coleoptera(self):
        entry = config.busco_taxonomy["polyphaga"]
        assert entry["order"] == "Coleoptera"
        assert "family" not in entry
        assert "genus" not in entry

    def test_myparser_invalid_subcommand_reports_invalid_choice(self, capsys, monkeypatch):
        monkeypatch.setattr("sys.argv", ["funannotate2", "bogus"])
        parser = MyParser(prog="funannotate2", formatter_class=MyHelpFormatter)
        sub = parser.add_subparsers(dest="cmd")
        sub.add_parser("clean")
        with pytest.raises(SystemExit) as exc:
            parser.parse_args(["bogus"])
        assert exc.value.code == 2
        captured = capsys.readouterr()
        assert "invalid choice" in captured.err

    def test_help_formatter_does_not_mutate_columns_or_show_bool_default(self, monkeypatch):
        monkeypatch.delenv("COLUMNS", raising=False)
        parser = MyParser(prog="tool", formatter_class=MyHelpFormatter)
        parser.add_argument("--flag", action="store_true", help="Enable flag")
        parser.add_argument("--num", type=int, default=4, help="Count")
        help_text = parser.format_help()
        assert "COLUMNS" not in os.environ
        assert "Enable flag" in help_text
        assert "(default: False)" not in help_text
        assert "(default: 4)" in help_text
