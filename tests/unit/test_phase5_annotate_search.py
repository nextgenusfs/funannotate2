"""
Phase 5 unit tests covering correctness and accuracy fixes in
name_cleaner.py, search.py, and annotate.py.
"""

import argparse
import os
from unittest.mock import MagicMock, patch

import pytest

from funannotate2 import annotate, name_cleaner, search


class TestNameCleanerFixes:
    def _make_cleaner(self, tmp_path, curated_text="ACT1\tActin\n"):
        curated = tmp_path / "ncbi_cleaned_gene_products.txt"
        curated.write_text("# header\n" + curated_text)
        return name_cleaner.NameCleaner(db_path=str(tmp_path))

    def test_clean_product_preserves_biological_terms_and_word_boundaries(self, tmp_path):
        cleaner = self._make_cleaner(tmp_path)
        assert (
            cleaner.clean_product("homologous recombination protein")
            == "homologous recombination protein"
        )
        assert cleaner.clean_product("DNA fragmentation factor") == "DNA fragmentation factor"
        assert (
            cleaner.clean_product("mitogen-activated protein kinase")
            == "mitogen-activated protein kinase"
        )
        assert (
            cleaner.clean_product("cAMP-dependent protein kinase")
            == "cAMP-dependent protein kinase"
        )
        assert (
            cleaner.clean_product("microtubule-associated protein")
            == "microtubule-associated protein"
        )
        assert cleaner.clean_product("GPI-anchored protein") == "GPI-anchored protein"
        assert cleaner.clean_product("SEC protein") == "SEC protein"
        assert cleaner.clean_product("actin homologue") == "actin"
        assert cleaner.clean_product("precursor") == "hypothetical protein"
        assert cleaner.clean_product("Potential actin") == "putative actin"

    def test_clean_name_and_swissprot_valid_gene_reject_orf_and_bad_chars(self, tmp_path):
        cleaner = self._make_cleaner(tmp_path)
        for bad in ("ORF19", "orf19", "ORF19.1", "foo bar", "12ABC", "AB"):
            assert cleaner.clean_name(bad) is None
            assert search.swissprot_valid_gene(bad) is False
        assert cleaner.clean_name("trpC") == "trpC"
        assert search.swissprot_valid_gene("trpC") is True

    def test_process_annotation_no_mutation_partial_custom_and_secondary_name(self, tmp_path):
        (tmp_path / "ncbi_cleaned_gene_products.txt").write_text("# header\nACT1\tActin\n")
        custom = tmp_path / "custom.txt"
        custom.write_text("g_partial\tname\tMYG1\n")
        cleaner = name_cleaner.NameCleaner(db_path=str(tmp_path), custom_file=str(custom))

        orig = {"name": ["orf19.123", "YPT7"], "product": ["Potential GTPase"], "note": ["n1"]}
        res = cleaner.process_annotation(orig)
        assert orig["name"] == ["orf19.123", "YPT7"]  # caller dict untouched
        assert res["name"] == ["YPT7"]
        assert res["product"] == ["putative GTPase"]

        # Partial custom override (name only) must still clean product
        partial_res = cleaner.process_annotation(
            {"name": ["OLD"], "product": ["Potential kinase"]}, gene_id="g_partial"
        )
        assert partial_res["name"] == ["MYG1"]
        assert partial_res["product"] == ["putative kinase"]

        # Curated name assigns curated product even if 'product' key was absent
        curated_res = cleaner.process_annotation({"name": ["ACT1"]})
        assert curated_res["name"] == ["ACT1"]
        assert curated_res["product"] == ["Actin"]

    def test_reports_do_not_flag_cell_division_or_leak_fallback_products(self, tmp_path):
        cleaner = self._make_cleaner(tmp_path)
        annots = {
            "g1": {"name": ["FTSZ"], "product": ["Cell division protein FtsZ"]},
            "g2": {"name": ["ABC1"], "product": ["Required for transport"]},
        }
        prob_file = tmp_path / "prob.txt"
        valid_file = tmp_path / "valid.txt"
        n_prob = name_cleaner.write_problematic_annotations(annots, str(prob_file), cleaner=cleaner)
        n_valid = name_cleaner.write_new_valid_annotations(annots, str(valid_file), cleaner=cleaner)
        assert n_prob == 1
        assert "g2" in prob_file.read_text()
        assert "g1" not in prob_file.read_text()
        assert n_valid == 1
        assert "FTSZ" in valid_file.read_text()
        assert "Abc1p" not in valid_file.read_text()


class TestSearchFixes:
    def test_dbcan_search_keeps_multiple_families_handles_lowercase_and_tiebreaks(self):
        fake_hits = [
            {
                "id": "g1",
                "name": "GH5_1.hmm",
                "hmm_coverage": 0.8,
                "evalue": 1e-20,
                "bitscore": 100.0,
            },
            {
                "id": "g1",
                "name": "GH13_1.hmm",
                "hmm_coverage": 0.7,
                "evalue": 0.0,
                "bitscore": 150.0,
            },
            {
                "id": "g1",
                "name": "GH13_2.hmm",
                "hmm_coverage": 0.75,
                "evalue": 0.0,
                "bitscore": 250.0,
            },
            {
                "id": "g1",
                "name": "cohesin.hmm",
                "hmm_coverage": 0.9,
                "evalue": 1e-18,
                "bitscore": 90.0,
            },
        ]
        with (
            patch("funannotate2.search._get_db_dir", return_value="/db"),
            patch("funannotate2.search.checkfile", return_value=True),
            patch("funannotate2.search.hmmer_search", return_value=fake_hits),
        ):
            res = search.dbcan_search([])
        names = {r["name"] for r in res}
        assert names == {"GH5_1.hmm", "GH13_2.hmm", "cohesin.hmm"}

    def test_diamond_blast_error_cleanup_and_empty_output(self, tmp_path):
        # Empty output -> []
        def fake_empty_run(cmd, capture_output=True, text=True):
            out = cmd[cmd.index("--out") + 1]
            open(out, "w").close()
            return MagicMock(returncode=0, stdout="", stderr="")

        with patch("funannotate2.search.subprocess.run", side_effect=fake_empty_run):
            assert search.diamond_blast("db.dmnd", "q.fa", tmpdir=str(tmp_path)) == []

        # Non-zero exit -> RuntimeError + cleanup
        created = []

        def fake_fail_run(cmd, capture_output=True, text=True):
            out = cmd[cmd.index("--out") + 1]
            created.append(out)
            with open(out, "w") as fh:
                fh.write("junk")
            return MagicMock(returncode=1, stdout="", stderr="corrupt db")

        with patch("funannotate2.search.subprocess.run", side_effect=fake_fail_run):
            with pytest.raises(RuntimeError, match="corrupt db"):
                search.diamond_blast("db.dmnd", "q.fa", tmpdir=str(tmp_path))
        assert len(created) == 1
        assert not os.path.exists(created[0])

    def test_parse_swissprot_headers_strict_tags_and_case(self):
        hdr = (
            "sp|P12345|TRPC_ASPNI DNA=binding indole-3-glycerol phosphate synthase "
            "OS=Bacillus sp. (strain AB=1) OX=1234 GN=trpC PE=3 SV=1"
        )
        parsed = search.parse_swissprot_headers(hdr)
        assert parsed["accession"] == "P12345"
        assert parsed["sp_name"] == "TRPC_ASPNI"
        assert parsed["description"] == "DNA=binding indole-3-glycerol phosphate synthase"
        assert parsed["OS"] == "Bacillus sp. (strain AB=1)"
        assert parsed["GN"] == "trpC"

        # Empty description must not crash
        hdr_empty = "sp|Q99999|EMPTY_YEAST  OS=Saccharomyces cerevisiae OX=559292"
        parsed_empty = search.parse_swissprot_headers(hdr_empty)
        assert parsed_empty["description"] == ""
        assert parsed_empty["OS"] == "Saccharomyces cerevisiae"

    def test_hmmer_search_skips_empty_included_domains_and_inclusive_length(self):
        fake_domain = MagicMock()
        fake_domain.alignment.hmm_from = 1
        fake_domain.alignment.hmm_to = 100
        fake_domain.alignment.hmm_length = 100
        fake_domain.env_from = 5
        fake_domain.env_to = 104
        fake_domain.score = 80.0

        hit_empty = MagicMock()
        hit_empty.included = True
        hit_empty.domains.included = []

        hit_ok = MagicMock()
        hit_ok.included = True
        hit_ok.name = "g1"
        hit_ok.description = "desc"
        hit_ok.length = 200
        hit_ok.score = 85.0
        hit_ok.evalue = 1e-20
        hit_ok.domains.included = [fake_domain]

        top_hits = MagicMock()
        top_hits.__iter__.return_value = iter([hit_empty, hit_ok])
        top_hits.query.name = "PF00001"
        top_hits.query.accession = "PF00001.1"
        top_hits.query.description = "Test"

        mock_hmm_file = MagicMock()
        mock_hmm_file.__enter__.return_value = mock_hmm_file

        with (
            patch("funannotate2.search.pyhmmer.plan7.HMMFile", return_value=mock_hmm_file),
            patch("funannotate2.search.pyhmmer.hmmsearch", return_value=[top_hits]),
        ):
            res = search.hmmer_search("fake.hmm", [])

        assert len(res) == 1
        assert res[0]["hmm_aln_length"] == 100
        assert res[0]["hmm_coverage"] == pytest.approx(1.0)
        assert res[0]["domains"][0]["env_length"] == 100


class TestAnnotateFixes:
    def test_annotate_requires_species_up_front(self, tmp_path):
        fa = tmp_path / "g.fa"
        fa.write_text(">c1\nATGAAATAG\n")
        gff = tmp_path / "g.gff3"
        gff.write_text("##gff-version 3\n")
        args = argparse.Namespace(
            input_dir=None,
            fasta=str(fa),
            tbl=None,
            gff3=str(gff),
            out=str(tmp_path / "out"),
            species=None,
            strain=None,
            cpus=1,
            tmpdir=str(tmp_path),
            annotations=None,
            curated_names=None,
            busco_lineage=None,
        )
        with pytest.raises(SystemExit) as exc:
            annotate.annotate(args)
        assert exc.value.code == 1
