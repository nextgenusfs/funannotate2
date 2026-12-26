"""
Phase 3 unit tests covering scientific correctness, race safety, and
performance fixes in train.py and abinitio.py.
"""

import os
from unittest.mock import patch

import pytest

from funannotate2 import abinitio, train


class TestSelectTrainingModels:
    def _make_model(self, contig, start, end, cds, strand="+", prot="MAAAA*"):
        return {
            "contig": contig,
            "location": (start, end),
            "strand": strand,
            "type": ["mRNA"],
            "ids": ["orig-T1"],
            "CDS": [cds],
            "mRNA": [cds],
            "protein": [prot],
            "pseudo": False,
        }

    def test_preserves_exon_ranking_resolves_overlaps_and_handles_triple_underscore(
        self, tmp_path
    ):
        """
        selectTrainingModels must:
        - keep higher-exon model when two models overlap
        - preserve descending exon-count ranking (not re-sort alphabetically)
        - handle gene IDs containing '___'
        - support flank_length > 1000 without hardcoded 2000 assertion
        """
        genome = tmp_path / "genome.fa"
        genome.write_text(">c1\n" + "ACGT" * 2000 + "\n")  # 8000 bp

        train_dict = {
            # Overlapping cluster: 5-exon model must beat 2-exon model
            "z___high_overlap": self._make_model(
                "c1",
                2000,
                3000,
                [(2000, 2100), (2200, 2300), (2400, 2500), (2600, 2700), (2800, 3000)],
                prot="MAAAAA*",
            ),
            "a___low_overlap": self._make_model(
                "c1",
                2100,
                2900,
                [(2100, 2200), (2800, 2900)],
                prot="MBBBBB*",
            ),
            # Separate 3-exon model (second highest)
            "b___mid": self._make_model(
                "c1",
                4000,
                4600,
                [(4000, 4100), (4200, 4300), (4400, 4600)],
                prot="MCCCCC*",
            ),
            # Separate 4-exon model (should rank ahead of 3-exon model)
            "m___four": self._make_model(
                "c1",
                5000,
                5800,
                [(5000, 5100), (5200, 5300), (5400, 5500), (5600, 5800)],
                prot="MDDDDD*",
            ),
            # Separate 1-exon model (filtered out when multiCDScheck triggers: 4/5 = 0.80 >= 0.65)
            "c___single": self._make_model(
                "c1", 6000, 6200, [(6000, 6200)], prot="MEEEEE*"
            ),
        }

        def fake_subprocess(cmd, log, **kwargs):
            # Write an empty blast output or one with '___' IDs
            if "-o" in cmd:
                out_path = cmd[cmd.index("-o") + 1]
                with open(out_path, "w") as fh:
                    # Identical self-check style line with '___' inside IDs
                    fh.write("z___high_overlap\ta___low_overlap\t99.0\n")
            return None

        with patch("funannotate2.train.runSubprocess", side_effect=fake_subprocess):
            result = train.selectTrainingModels(
                str(genome),
                train_dict,
                tmpdir=str(tmp_path),
                flank_length=1500,
            )

        exon_counts = [len(v["CDS"][0]) for v in result.values()]
        # z___high_overlap (5), m___four (4), b___mid (3) — strictly descending
        assert exon_counts == [5, 4, 3]
        assert list(result.keys()) == ["g_1", "g_2", "g_3"]


class TestAbinitioTrnaAndSnap:
    def test_trna_minus_strand_intron_and_length_filter(self, tmp_path):
        """Minus-strand tRNA exons must exclude the intron and filter length inclusively."""
        genome = tmp_path / "g.fa"
        genome.write_text(">c1\n" + "ACGT" * 500 + "\n")
        out_gff = tmp_path / "trna.gff3"
        created_dirs = []

        def fake_trnascan(cmd, log, **kwargs):
            out_path = cmd[cmd.index("-o") + 1]
            created_dirs.append(os.path.dirname(out_path))
            with open(out_path, "w") as fh:
                fh.write("Sequence\t\ttRNA\tBounds\ttRNA\tAnti\tIntron Bounds\tInf\n")
                fh.write("Name\t\t#\tBegin\tEnd\tType\tCodon\tBegin\tEnd\tScore\n")
                fh.write("--------\t---\t-----\t---\t----\t-----\t-----\t---\t-----\n")
                # Minus-strand tRNA with intron: len = 1093 - 1001 + 1 = 93 bp
                fh.write("c1\t1\t1093\t1001\tSer\tCGA\t1056\t1045\t73.4\n")
                # Exact 50 bp (kept): 200..249
                fh.write("c1\t2\t200\t249\tAla\tAGC\t0\t0\t60.0\n")
                # 49 bp (dropped): 300..348
                fh.write("c1\t3\t300\t348\tGly\tCCC\t0\t0\t50.0\n")
                # Exact 150 bp (kept): 400..549
                fh.write("c1\t4\t400\t549\tLeu\tTAG\t0\t0\t55.0\n")
                # 151 bp (dropped): 600..750
                fh.write("c1\t5\t600\t750\tMet\tCAT\t0\t0\t55.0\n")

        with patch("funannotate2.abinitio.runSubprocess", side_effect=fake_trnascan):
            abinitio.run_trnascan(str(genome), str(out_gff), folder=str(tmp_path))

        text = out_gff.read_text()
        # Minus-strand exons must be [1001, 1044] and [1057, 1093]
        assert "\texon\t1001\t1044\t.\t-\t." in text
        assert "\texon\t1057\t1093\t.\t-\t." in text
        # Length filter checks
        assert "tRNA-Ala" in text  # 50 bp
        assert "tRNA-Leu" in text  # 150 bp
        assert "tRNA-Gly" not in text  # 49 bp
        assert "tRNA-Met" not in text  # 151 bp
        # Temp dir cleaned up
        assert len(created_dirs) == 1
        assert not os.path.exists(created_dirs[0])

    def test_train_snap_emits_esngl_for_single_exon_genes(self, tmp_path):
        """train_snap must label single-exon genes as Esngl, not Einit."""
        genome = tmp_path / "g.fa"
        genome.write_text(">c1\n" + "ACGT" * 200 + "\n")
        train_models = {
            "single": {
                "contig": "c1",
                "location": (10, 100),
                "strand": "+",
                "ids": ["single-T1"],
                "CDS": [[(10, 100)]],
                "train_dna": "A" * 100,
                "train_coords": [(10, 100)],
            },
            "multi": {
                "contig": "c1",
                "location": (200, 500),
                "strand": "+",
                "ids": ["multi-T1"],
                "CDS": [[(200, 260), (300, 360), (400, 500)]],
                "train_dna": "A" * 300,
                "train_coords": [(1, 61), (101, 161), (201, 301)],
            },
        }
        captured_forge_cmds = []

        def fake_subproc(cmd, log, **kwargs):
            if cmd and cmd[0] == "forge":
                captured_forge_cmds.append(cmd)
            return None

        with (
            patch("funannotate2.abinitio.runSubprocess", side_effect=fake_subproc),
            patch("funannotate2.abinitio.which_path", return_value="/usr/bin/hmm-assembler.pl"),
            patch(
                "funannotate2.abinitio.test_training",
                return_value={
                    "average_aed": 0.0,
                    "nucleotide_sensitivity": 1.0,
                    "nucleotide_precision": 1.0,
                    "exon_sensitivity": 1.0,
                    "exon_precision": 1.0,
                    "gene_sensitivity": 1.0,
                    "gene_precision": 1.0,
                },
            ),
        ):
            abinitio.train_snap(
                str(genome), train_models, {}, minintron=15, folder=str(tmp_path)
            )

        zff_text = (tmp_path / "snap" / "snap.training.zff").read_text()
        assert "Esngl\t10\t100\tsingle-T1" in zff_text
        assert "Einit\t200\t260\tmulti-T1" in zff_text
        assert "Exon\t300\t360\tmulti-T1" in zff_text
        assert "Eterm\t400\t500\tmulti-T1" in zff_text
        assert captured_forge_cmds and captured_forge_cmds[0][captured_forge_cmds[0].index("-min-intron") + 1] == "15"


class TestHintsAndParsers:
    def test_prot_alignments_to_hints_inward_trim_and_guards(self, tmp_path):
        gff = tmp_path / "prot.gff3"
        gff.write_text(
            "##gff-version 3\n"
            # + strand: 100..200 (trimmed -> 115..185), short 210..230 (skipped), adjacent 231..300 (no inverted intron)
            "c1\tminiprot\tCDS\t100\t200\t.\t+\t0\tID=p1;Target=P1 1 30\n"
            "c1\tminiprot\tCDS\t210\t230\t.\t+\t0\tID=p1;Target=P1 31 37\n"
            "c1\tminiprot\tCDS\t231\t300\t.\t+\t0\tID=p1;Target=P1 38 60\n"
            # - strand: 400..500 (trimmed -> 415..485)
            "c1\tminiprot\tCDS\t400\t500\t.\t-\t0\tID=p2;Target=P2 1 30\n"
        )
        hints = abinitio.prot_alignments_to_hints(str(gff))
        cdsparts = [h for h in hints["c1"] if h[2] == "CDSpart"]
        assert [(h[3], h[4], h[6]) for h in cdsparts] == [
            (115, 185, "+"),
            (246, 285, "+"),
            (415, 485, "-"),
        ]
        # No inverted coordinates anywhere
        for h in hints["c1"]:
            assert int(h[3]) <= int(h[4])

    def test_alignments2dict_target_without_space(self, tmp_path):
        gff = tmp_path / "al.gff3"
        gff.write_text("c1\tgapmm2\tcDNA_match\t10\t100\t99\t+\t.\tID=t1;Target=TR1\n")
        parsed = abinitio.alignments2dict(str(gff), {})
        assert "t1" in parsed
        assert parsed["t1"]["mRNA"] == [(10, 100)]

    def test_parse_augustus_gff3_empty_and_missing_support(self, tmp_path):
        empty = tmp_path / "empty.gff3"
        empty.write_text("")
        abinitio.parse_augustus_gff3(str(empty))
        assert empty.exists()

        no_sup = tmp_path / "nosup.gff3"
        no_sup.write_text(
            "##gff-version 3\n"
            "# start gene g1\n"
            "c1\tAUGUSTUS\tgene\t1\t100\t0.5\t+\t.\tg1\n"
            "c1\tAUGUSTUS\ttranscript\t1\t100\t0.5\t+\t.\tg1.t1\n"
            "c1\tAUGUSTUS\tCDS\t1\t100\t0.5\t+\t0\tID=g1.t1.cds;Parent=g1.t1\n"
            "# end gene g1\n"
        )
        abinitio.parse_augustus_gff3(str(no_sup))
        text = no_sup.read_text()
        assert "\taugustus\tgene\t" in text
        assert "\taugustus\tmRNA\t" in text
        assert "\taugustus\texon\t" in text

    def test_generate_genemark_hints_from_alignments_with_contig_filter(self, tmp_path):
        tran_gff = tmp_path / "tran.gff3"
        tran_gff.write_text(
            "##gff-version 3\n"
            "c1\tgapmm2\tcDNA_match\t10\t50\t99\t+\t.\tID=t1;Target=TR1 1 41\n"
            "c1\tgapmm2\tcDNA_match\t101\t150\t99\t+\t.\tID=t1;Target=TR1 42 91\n"
            "c2\tgapmm2\tcDNA_match\t20\t60\t99\t+\t.\tID=t2;Target=TR2 1 41\n"
            "c2\tgapmm2\tcDNA_match\t120\t160\t99\t+\t.\tID=t2;Target=TR2 42 82\n"
        )
        prot_gff = tmp_path / "prot.gff3"
        prot_gff.write_text(
            "##gff-version 3\n"
            "c1\tminiprot\tCDS\t200\t250\t.\t-\t0\tID=p1;Target=PR1 1 17\n"
            "c1\tminiprot\tCDS\t301\t350\t.\t-\t0\tID=p1;Target=PR1 18 34\n"
        )
        out_c1 = tmp_path / "c1.hints.gff"
        ok = abinitio._generate_genemark_hints_from_alignments(
            transcript_alignments=str(tran_gff),
            protein_alignments=str(prot_gff),
            output_hints=str(out_c1),
            contig_filter="c1",
        )
        assert ok is True
        text = out_c1.read_text()
        assert "c1\tProtHint\tintron\t51\t100\t1\t+\t.\tsrc=E" in text
        assert "c1\tProtHint\tintron\t251\t300\t1\t-\t.\tsrc=P" in text
        assert "c2\t" not in text


class TestSimilarityAndTestTraining:
    def test_calculate_similarity_exact_exon_sensitivity_and_merged_overlap(self):
        # 1 of 3 reference exons matches exactly -> exon_sense MUST be 1/3 (NOT 0.5!)
        ref = [(1, 100), (201, 300), (401, 500)]
        qry = [(1, 100), (210, 310), (410, 490)]
        aed, ns, np_, es, ep = abinitio.calculate_similarity(qry, ref)
        assert es == pytest.approx(1 / 3)
        assert ep == pytest.approx(1 / 3)
        assert 0.0 <= ns <= 1.0
        assert 0.0 <= np_ <= 1.0
        assert 0.0 <= aed <= 1.0

        # Merged query exon spanning 2 ref exons must keep prec and AED in [0, 1]
        merged_q = [(1, 300)]
        merged_r = [(1, 100), (201, 300)]
        aed_m, ns_m, np_m, es_m, ep_m = abinitio.calculate_similarity(merged_q, merged_r)
        assert ns_m == pytest.approx(1.0)
        assert np_m == pytest.approx(200 / 300)
        assert 0.0 <= aed_m <= 1.0
        assert es_m == 0.0
        assert ep_m == 0.0

        # Empty inputs do not raise ZeroDivisionError
        assert abinitio.calculate_similarity([], ref) == (1.0, 0.0, 0.0, 0.0, 0.0)

    def test_test_training_snap_minus_strand_and_zero_preds(self, tmp_path):
        test_models = {
            "g1": {
                "strand": "-",
                "train_dna": "A" * 500,
                "train_coords": [(100, 200), (300, 400)],
            }
        }
        # SNAP outputs minus-strand ZFF coordinates with start > end
        snap_output = [
            ">g1\n",
            "Einit\t400\t300\t-\t10\t0\t0\t0\tg1-snap.1\n",
            "Eterm\t200\t100\t-\t10\t0\t0\t0\tg1-snap.1\n",
        ]
        with patch("funannotate2.abinitio.execute", return_value=iter(snap_output)):
            res = abinitio.test_training("snap.hmm", test_models, str(tmp_path), tool="snap")
        assert res["average_aed"] == pytest.approx(0.0)
        assert res["gene_sensitivity"] == pytest.approx(1.0)
        assert res["gene_precision"] == pytest.approx(1.0)

        # Zero predictions does not crash with ZeroDivisionError
        with patch("funannotate2.abinitio.execute", return_value=iter([])):
            res0 = abinitio.test_training("snap.hmm", test_models, str(tmp_path), tool="snap")
        assert res0["average_aed"] == 1.0
        assert res0["gene_sensitivity"] == 0.0
        assert res0["gene_precision"] == 0.0

        # Non-exact prediction is counted as FN and FP (must NOT report 1.0 gene metrics)
        bad_snap = [
            ">g1\n",
            "Esngl\t350\t150\t-\t10\t0\t0\t0\tg1-snap.1\n",
        ]
        with patch("funannotate2.abinitio.execute", return_value=iter(bad_snap)):
            res_bad = abinitio.test_training("snap.hmm", test_models, str(tmp_path), tool="snap")
        assert res_bad["gene_sensitivity"] == 0.0
        assert res_bad["gene_precision"] == 0.0
