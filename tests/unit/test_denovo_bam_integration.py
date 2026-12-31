"""Unit tests for explicit short-read and ONT long-read BAM integration via annorefine.denovo."""

import argparse
import logging
import os
import sys
import types
from unittest.mock import MagicMock, patch

import pytest

from funannotate2 import abinitio, predict, train
from funannotate2.__main__ import parse_args
from funannotate2.utilities import (
    denovo_predictions_needs_rebuild,
    filter_and_write_gff3,
    write_denovo_predictions_record,
)


def _sample_denovo_gff(contig="contig_1", source="annorefine"):
    """Return a valid GFF3 with one + multi-exon gene and one - multi-exon gene (>=40 aa)."""
    return (
        "##gff-version 3\n"
        f"{contig}\t{source}\tgene\t10\t420\t.\t+\t.\tID=g1\n"
        f"{contig}\t{source}\tmRNA\t10\t420\t.\t+\t.\tID=g1-T1;Parent=g1\n"
        f"{contig}\t{source}\texon\t10\t120\t.\t+\t.\tID=g1-T1.e1;Parent=g1-T1\n"
        f"{contig}\t{source}\texon\t171\t250\t.\t+\t.\tID=g1-T1.e2;Parent=g1-T1\n"
        f"{contig}\t{source}\texon\t311\t420\t.\t+\t.\tID=g1-T1.e3;Parent=g1-T1\n"
        f"{contig}\t{source}\tCDS\t30\t120\t.\t+\t0\tID=g1-T1.c1;Parent=g1-T1\n"
        f"{contig}\t{source}\tCDS\t171\t250\t.\t+\t2\tID=g1-T1.c2;Parent=g1-T1\n"
        f"{contig}\t{source}\tCDS\t311\t400\t.\t+\t0\tID=g1-T1.c3;Parent=g1-T1\n"
        f"{contig}\t{source}\tgene\t500\t800\t.\t-\t.\tID=g2\n"
        f"{contig}\t{source}\tmRNA\t500\t800\t.\t-\t.\tID=g2-T1;Parent=g2\n"
        f"{contig}\t{source}\texon\t500\t620\t.\t-\t.\tID=g2-T1.e1;Parent=g2-T1\n"
        f"{contig}\t{source}\texon\t681\t800\t.\t-\t.\tID=g2-T1.e2;Parent=g2-T1\n"
        f"{contig}\t{source}\tCDS\t510\t620\t.\t-\t0\tID=g2-T1.c1;Parent=g2-T1\n"
        f"{contig}\t{source}\tCDS\t681\t780\t.\t-\t0\tID=g2-T1.c2;Parent=g2-T1\n"
    )


class TestCLIFlags:
    def test_predict_explicit_short_and_long_bam_flags(self):
        args = parse_args(
            [
                "predict",
                "-f",
                "g.fa",
                "-o",
                "out",
                "-p",
                "p.json",
                "-s",
                "Test sp",
                "-b",
                "short.bam",
                "--bam-library",
                "R",
                "-lb",
                "ont.bam",
                "--long-reads-library",
                "F",
            ]
        )
        assert args.bam == "short.bam"
        assert args.bam_library == "R"
        assert args.long_reads_bam == "ont.bam"
        assert args.long_reads_library == "F"

    def test_predict_long_reads_default_library_is_auto(self):
        args = parse_args(
            [
                "predict",
                "-f",
                "g.fa",
                "-o",
                "out",
                "-p",
                "p.json",
                "-s",
                "Test sp",
                "--long-reads-bam",
                "ont.bam",
            ]
        )
        assert args.long_reads_bam == "ont.bam"
        assert args.long_reads_library == "auto"
        assert args.bam is None

    def test_train_explicit_short_and_long_bam_flags(self):
        args = parse_args(
            [
                "train",
                "-f",
                "g.fa",
                "-s",
                "Test sp",
                "-o",
                "out",
                "--bam",
                "short.bam",
                "--bam-library",
                "F",
                "--long-reads-bam",
                "ont.bam",
            ]
        )
        assert args.bam == "short.bam"
        assert args.bam_library == "F"
        assert args.long_reads_bam == "ont.bam"
        assert args.long_reads_library == "auto"

    def test_invalid_library_choices_rejected(self):
        with pytest.raises(SystemExit):
            parse_args(
                [
                    "predict",
                    "-f",
                    "g.fa",
                    "-o",
                    "out",
                    "-p",
                    "p.json",
                    "-s",
                    "Test sp",
                    "--long-reads-bam",
                    "ont.bam",
                    "--long-reads-library",
                    "RF",
                ]
            )
        with pytest.raises(SystemExit):
            parse_args(
                [
                    "train",
                    "-f",
                    "g.fa",
                    "-s",
                    "Test sp",
                    "-o",
                    "out",
                    "--bam",
                    "short.bam",
                    "--bam-library",
                    "auto",
                ]
            )


class TestFilterAndCacheHelpers:
    def test_filter_and_write_gff3_rewrites_source(self, tmp_path):
        raw = tmp_path / "raw.gff3"
        out = tmp_path / "out.gff3"
        raw.write_text(_sample_denovo_gff())

        stats = filter_and_write_gff3(
            str(raw),
            str(out),
            min_protein_length=30,
            max_protein_length=30000,
            source="annorefine-ont",
        )
        assert stats == {"kept": 2, "filtered": 0}
        feature_lines = [l for l in out.read_text().splitlines() if not l.startswith("#")]
        assert len(feature_lines) > 0
        assert all(l.split("\t")[1] == "annorefine-ont" for l in feature_lines)

        out_orig = tmp_path / "orig.gff3"
        filter_and_write_gff3(str(raw), str(out_orig), min_protein_length=30)
        orig_lines = [l for l in out_orig.read_text().splitlines() if not l.startswith("#")]
        assert all(l.split("\t")[1] == "annorefine" for l in orig_lines)

    def test_denovo_cache_record_invalidation(self, tmp_path):
        fa = tmp_path / "g.fa"
        bam = tmp_path / "r.bam"
        pred = tmp_path / "pred.gff3"
        rec = tmp_path / "pred.json"
        fa.write_text(">contig_1\nACGT\n")
        bam.write_bytes(b"BAM\x01data")
        pred.write_text(_sample_denovo_gff())

        needs, _ = denovo_predictions_needs_rebuild(
            str(pred), str(rec), str(fa), str(bam), "RF", False, 30, 30000
        )
        assert needs is True

        write_denovo_predictions_record(
            str(rec), str(fa), str(bam), "RF", False, 30, 30000
        )
        needs, _ = denovo_predictions_needs_rebuild(
            str(pred), str(rec), str(fa), str(bam), "RF", False, 30, 30000
        )
        assert needs is False

        assert denovo_predictions_needs_rebuild(
            str(pred), str(rec), str(fa), str(bam), "FR", False, 30, 30000
        )[0]
        assert denovo_predictions_needs_rebuild(
            str(pred), str(rec), str(fa), str(bam), "RF", True, 30, 30000
        )[0]
        assert denovo_predictions_needs_rebuild(
            str(pred), str(rec), str(fa), str(bam), "RF", False, 50, 30000
        )[0]


class TestGff3ModelsToHints:
    def test_converts_exons_introns_dss_ass_and_joins_with_annorefine(self, tmp_path):
        gff = tmp_path / "ont.gff3"
        gff.write_text(
            _sample_denovo_gff(contig="contig_1")
            + "other_contig\tannorefine\texon\t1\t100\t.\t+\t.\tID=x;Parent=x-T1\n"
            + "contig_1\tannorefine\texon\t900\t905\t.\t+\t.\tID=s1;Parent=s-T1\n"
            + "contig_1\tannorefine\texon\t910\t950\t.\t+\t.\tID=s2;Parent=s-T1\n"  # intron len = 4 (< 11)
        )
        c1 = tmp_path / "contig_1.fasta"
        c2 = tmp_path / "contig_2.fasta"
        c1.write_text(">contig_1\nACGT\n")
        c2.write_text(">contig_2\nACGT\n")

        written = abinitio.gff3_models_to_hints(
            str(gff), str(tmp_path), [str(c1), str(c2)], min_intron=11, max_intron=3000
        )
        assert list(written.keys()) == ["contig_1.fasta"]
        rows = [
            l.split("\t")
            for l in open(written["contig_1.fasta"])
            if not l.startswith("#")
        ]
        # Verify + strand terminal exonpart, internal exon, introns, and dss/ass
        features = {(r[2], int(r[3]), int(r[4]), r[6]) for r in rows}
        assert ("exonpart", 10, 120, "+") in features
        assert ("exon", 171, 250, "+") in features
        assert ("exonpart", 311, 420, "+") in features
        assert ("intron", 121, 170, "+") in features
        assert ("dss", 121, 121, "+") in features
        assert ("ass", 170, 170, "+") in features
        assert ("intron", 251, 310, "+") in features
        # Verify - strand dss/ass flipped relative to +
        assert ("intron", 621, 680, "-") in features
        assert ("dss", 680, 680, "-") in features
        assert ("ass", 621, 621, "-") in features
        # Short 4 bp intron dropped
        assert ("intron", 906, 909, "+") not in features

        # Verify seamless merging with annorefine.join_hints (if installed)
        annorefine = pytest.importorskip("annorefine")
        extra = tmp_path / "short.hints.gff"
        extra.write_text(
            "contig_1\tb2h\tintron\t121\t170\t0\t+\t.\tmult=3;pri=4;src=E\n"
            "contig_1\tb2h\texonpart\t10\t120\t0\t+\t.\tpri=4;src=E\n"
        )
        aug_out = tmp_path / "aug.hints.gff"
        gm_out = tmp_path / "gm.hints.gff"
        annorefine.join_hints([extra.as_posix(), written["contig_1.fasta"]], aug_out.as_posix())
        annorefine.join_hints(
            [extra.as_posix(), written["contig_1.fasta"]],
            gm_out.as_posix(),
            introns_only=True,
        )
        aug_text = aug_out.read_text()
        assert "contig_1\tb2h\tintron\t121\t170" in aug_text
        assert "mult=4;" in aug_text
        gm_lines = [l for l in gm_out.read_text().splitlines() if not l.startswith("#")]
        assert gm_lines
        assert all(l.split("\t")[2] == "intron" for l in gm_lines)


class TestPredictDenovoIntegration:
    def test_calculate_weights_handles_rnaseq_denovo_sources(self):
        scores = {
            "augustus": {
                "busco": 0.96,
                "train": {"average_aed": 0.15, "exon_sensitivity": 0.85},
            },
            "annorefine-rnaseq": {"busco": 0.62},
            "annorefine-ont": {"busco": 0.55},
            "miniprot-gene": {"busco": 0.70},
        }
        w = {
            k: int(v)
            for k, v in (x.split(":") for x in predict.calculate_weights(scores, None))
        }
        assert w["annorefine-rnaseq"] == 2
        assert w["annorefine-ont"] == 2
        assert w["miniprot-gene"] == 1

        scores["annorefine-ont"] = {"busco": 0.0}
        w_zero = {
            k: int(v)
            for k, v in (
                x.split(":")
                for x in predict.calculate_weights(scores, ["annorefine-rnaseq:3"])
            )
        }
        assert w_zero["annorefine-rnaseq"] == 3
        assert w_zero["annorefine-ont"] == 1

    def test_run_annorefine_denovo_runs_filters_and_caches(self, tmp_path):
        fa = tmp_path / "g.fa"
        bam = tmp_path / "ont.bam"
        out = tmp_path / "predictions.annorefine-ont.gff3"
        rec = tmp_path / "predictions.annorefine-ont.json"
        fa.write_text(">contig_1\nACGT\n")
        bam.write_bytes(b"BAM\x01ont")
        calls = []

        fake_mod = types.ModuleType("annorefine")

        def fake_denovo(**kwargs):
            calls.append(kwargs)
            with open(kwargs["output_file"], "w") as fh:
                fh.write(_sample_denovo_gff())
            return {"novel_genes_detected": 2, "multi_exon_genes": 2, "single_exon_genes": 0}

        fake_mod.denovo = fake_denovo
        logger = logging.getLogger("test_run_denovo")

        with patch.dict(sys.modules, {"annorefine": fake_mod}):
            gff_path, count = predict.run_annorefine_denovo(
                str(fa),
                str(bam),
                str(out),
                str(rec),
                {"contig_1": "chr1"},
                "auto",
                True,
                "annorefine-ont",
                30,
                30000,
                4,
                logger,
            )
            assert gff_path == str(out)
            assert count == 2
            assert len(calls) == 1
            assert calls[0]["long_reads"] is True
            assert calls[0]["contig_map"] == {"contig_1": "chr1"}
            feat = [l for l in out.read_text().splitlines() if not l.startswith("#")]
            assert all(l.split("\t")[1] == "annorefine-ont" for l in feat)

            # Second call reuses cache
            gff_path2, count2 = predict.run_annorefine_denovo(
                str(fa),
                str(bam),
                str(out),
                str(rec),
                {"contig_1": "chr1"},
                "auto",
                True,
                "annorefine-ont",
                30,
                30000,
                4,
                logger,
            )
            assert gff_path2 == str(out)
            assert count2 == 2
            assert len(calls) == 1

    def test_run_annorefine_denovo_handles_missing_denovo_attr(self, tmp_path):
        fa = tmp_path / "g.fa"
        bam = tmp_path / "ont.bam"
        fa.write_text(">contig_1\nACGT\n")
        bam.write_bytes(b"BAM\x01ont")
        old_mod = types.ModuleType("annorefine")
        with patch.dict(sys.modules, {"annorefine": old_mod}):
            gff_path, count = predict.run_annorefine_denovo(
                str(fa),
                str(bam),
                str(tmp_path / "out.gff3"),
                str(tmp_path / "out.json"),
                {},
                "auto",
                True,
                "annorefine-ont",
                30,
                30000,
                1,
                logging.getLogger("test_old_ar"),
            )
        assert gff_path is None
        assert count == 0

    def test_predict_validation_rejects_missing_bam_library(self, tmp_path):
        fa = tmp_path / "g.fa"
        bam = tmp_path / "r.bam"
        params = tmp_path / "p.json"
        fa.write_text(">c1\nACGT\n")
        bam.write_bytes(b"BAM\x01")
        params.write_text('{"name":"test","species":"Test sp","abinitio":{"snap":{}}}')
        args = argparse.Namespace(
            input_dir=None,
            fasta=str(fa),
            out=str(tmp_path / "out"),
            params=str(params),
            species="Test sp",
            bam=str(bam),
            bam_library=None,
            long_reads_bam=None,
            long_reads_library="auto",
        )
        with pytest.raises(SystemExit):
            predict.predict(args)

    @pytest.mark.parametrize(
        "use_short,use_long,long_lib,expect_utr_bam,expect_utr_lib",
        [
            (True, False, "auto", "short", "RF"),
            (False, True, "auto", None, None),
            (False, True, "F", "long", "F"),
            (True, True, "auto", "short", "RF"),
        ],
    )
    def test_predict_body_wires_denovo_hints_and_utr_selection(
        self,
        tmp_path,
        use_short,
        use_long,
        long_lib,
        expect_utr_bam,
        expect_utr_lib,
    ):
        misc_dir = tmp_path / "misc"
        res_dir = tmp_path / "res"
        log_dir = tmp_path / "log"
        tmp_dir = tmp_path / "work"
        for d in (misc_dir, res_dir, log_dir, tmp_dir):
            d.mkdir()

        fa = tmp_path / "genome.fa"
        fa.write_text(">chr1\n" + "ACGT" * 200 + "\n")
        short_bam = tmp_path / "short.bam"
        long_bam = tmp_path / "long.bam"
        short_bam.write_bytes(b"BAM\x01s")
        long_bam.write_bytes(b"BAM\x01l")

        args = argparse.Namespace(
            fasta=str(fa),
            out=str(tmp_path),
            species="Test sp",
            strain=None,
            params="p.json",
            cpus=1,
            header_length=100,
            transcripts=None,
            proteins=None,
            external=None,
            weights=None,
            min_intron=11,
            max_intron=3000,
            min_protein_length=30,
            max_protein_length=30000,
            disable_memory_monitoring=True,
            memory_limit=None,
            name="TEST_",
            numbering=1,
            bam=str(short_bam) if use_short else None,
            bam_library="RF" if use_short else None,
            long_reads_bam=str(long_bam) if use_long else None,
            long_reads_library=long_lib,
        )
        params = {
            "name": "test",
            "species": "Test sp",
            "taxonomy": {"kingdom": "Fungi"},
            "abinitio": {"augustus": {"location": "/tmp/aug", "species": "test", "train_results": {"average_aed": 0.1, "exon_sensitivity": 0.9}}},
        }
        fake_ar = types.ModuleType("annorefine")
        refine_calls = []
        join_calls = []

        def fake_denovo(**kwargs):
            with open(kwargs["output_file"], "w") as fh:
                fh.write(_sample_denovo_gff("contig_1"))
            return {"novel_genes_detected": 2, "multi_exon_genes": 2, "single_exon_genes": 0}

        def fake_bam2hints(**kwargs):
            with open(kwargs["output_file"], "w") as fh:
                fh.write("contig_1\tb2h\tintron\t121\t170\t0\t+\t.\tmult=2;pri=4;src=E\n")
            return {"total_hints_generated": 1}

        def fake_join(input_files, output_file, introns_only=False):
            join_calls.append((list(input_files), output_file, introns_only))
            with open(output_file, "w") as fh:
                fh.write("contig_1\tb2h\tintron\t121\t170\t0\t+\t.\tmult=3;pri=4;src=E\n")
            return {"output_hints": 1}

        def fake_refine(**kwargs):
            refine_calls.append(kwargs)
            with open(kwargs["output_file"], "w") as fh:
                fh.write("##gff-version 3\n")
            return {}

        fake_ar.denovo = fake_denovo
        fake_ar.bam2hints = fake_bam2hints
        fake_ar.join_hints = fake_join
        fake_ar.refine = fake_refine

        def fake_simplify(src, dst, mito, drop=None):
            with open(dst, "w") as fh:
                fh.write(">contig_1\n" + "ACGT" * 200 + "\n")
            return {"contig_1": "chr1"}

        def fake_abinitio_wrap(contig, *_a, **_kw):
            (tmp_dir / f"{os.path.basename(contig)}.augustus.gff3").write_text(
                _sample_denovo_gff("contig_1", source="augustus")
            )

        def fake_consensus(_fa, ab_preds, _p, _t, _w, out_gff, **_kw):
            fake_consensus.last_preds = list(ab_preds)
            with open(out_gff, "w") as fh:
                fh.write(_sample_denovo_gff("contig_1", source="consensus"))

        with (
            patch.dict(sys.modules, {"annorefine": fake_ar}),
            patch("funannotate2.predict.align_mito", return_value=({}, {})),
            patch("funannotate2.predict.simplify_headers_drop", side_effect=fake_simplify),
            patch(
                "funannotate2.predict.analyzeAssembly",
                return_value=({"n_contigs": 1, "size": 800, "softmasked": "10.0%"}, [], [], []),
            ),
            patch("funannotate2.predict.mergefasta", return_value=(0, 0)),
            patch("funannotate2.predict.evidence2hints"),
            patch("funannotate2.predict.runProcessJob", side_effect=lambda fn, cmds, cpus=1: [fn(*c) for c in cmds]),
            patch("funannotate2.predict.abinitio_wrapper", side_effect=fake_abinitio_wrap),
            patch("funannotate2.predict.lookup_taxonomy", return_value={"kingdom": "Fungi"}),
            patch("funannotate2.predict.ensure_busco_lineage", return_value=str(tmp_path / "fungi_odb12")),
            patch("funannotate2.predict.gff2dict", return_value={}),
            patch("funannotate2.predict._dict2proteins"),
            patch("funannotate2.predict._dict2transcripts"),
            patch("funannotate2.predict.runbusco", return_value=({}, [], {"single-copy": 1, "duplicated": 0, "fragmented": 0, "missing": 0, "total": 1}, {})),
            patch("funannotate2.predict.generate_consensus", side_effect=fake_consensus),
            patch("funannotate2.predict.run_trnascan"),
            patch("funannotate2.predict.merge_rename_models", return_value={}),
            patch("funannotate2.predict.gff2tbl"),
            patch("funannotate2.predict.tbl2gbff"),
            patch("funannotate2.predict.annotation_stats", return_value={}),
        ):
            predict._run_predict_body(
                args,
                params,
                logging.getLogger("test_body"),
                logging.getLogger("test_body").info,
                str(misc_dir),
                str(res_dir),
                str(log_dir),
                str(tmp_dir),
            )

        pred_names = {os.path.basename(p) for p in fake_consensus.last_preds}
        assert ("predictions.annorefine-rnaseq.gff3" in pred_names) == use_short
        assert ("predictions.annorefine-ont.gff3" in pred_names) == use_long

        if use_short and use_long:
            assert len(join_calls) == 1
            assert len(join_calls[0][0]) == 2  # both bam_hints and ont_hints merged

        if expect_utr_bam is None:
            assert refine_calls == []
        else:
            assert len(refine_calls) == 1
            expected_path = str(short_bam) if expect_utr_bam == "short" else str(long_bam)
            assert refine_calls[0]["bam_file"] == expected_path
            assert refine_calls[0]["library_type"] == expect_utr_lib


class TestTrainRnaseqIntegration:
    def test_generate_rnaseq_training_set_short_long_and_combined(self, tmp_path):
        fa = tmp_path / "train.fa"
        fa.write_text(">contig_1\n" + "ACGT" * 200 + "\n")
        calls = []
        fake_ar = types.ModuleType("annorefine")

        def fake_denovo(**kwargs):
            calls.append(kwargs)
            with open(kwargs["output_file"], "w") as fh:
                fh.write("##gff-version 3\n")
            return {}

        fake_ar.denovo = fake_denovo

        def fake_gff2dict(path, _fa):
            if "ont_training_set" in path:
                return {
                    "g1": {
                        "type": ["mRNA"],
                        "CDS": [[(1, 30), (50, 90)]],
                        "protein": ["MAAAA*"],
                    },
                    "partial": {
                        "type": ["mRNA"],
                        "CDS": [[(1, 30)]],
                        "protein": ["AAAA"],
                    },
                }
            return {
                "g1": {
                    "type": ["mRNA"],
                    "CDS": [[(1, 30), (50, 90)]],
                    "protein": ["MBBBB*"],
                }
            }

        with (
            patch.dict(sys.modules, {"annorefine": fake_ar}),
            patch("funannotate2.train.gff2dict", side_effect=fake_gff2dict),
        ):
            merged, multi_n = train.generate_rnaseq_training_set(
                str(fa),
                {"contig_1": "chr1"},
                str(tmp_path),
                bam="short.bam",
                bam_library="RF",
                long_reads_bam="ont.bam",
                long_reads_library="auto",
                cpus=2,
            )

        assert set(merged.keys()) == {"rnaseq_g1", "ont_g1"}
        assert multi_n == 2
        assert len(calls) == 2
        assert calls[0]["long_reads"] is False
        assert calls[0]["min_novel_gene_coverage"] == 15
        assert calls[1]["long_reads"] is True
        assert calls[1]["min_novel_gene_coverage"] == 5

    @pytest.mark.parametrize("rnaseq_multi,expect_busco", [(100, True), (500, False)])
    def test_train_busco_supplement_threshold(self, tmp_path, rnaseq_multi, expect_busco):
        fa = tmp_path / "g.fa"
        fa.write_text(">chr1\n" + "ACGT" * 3000 + "\n")
        bam = tmp_path / "ont.bam"
        bam.write_bytes(b"BAM\x01ont")
        out_dir = tmp_path / "train_out"

        args = argparse.Namespace(
            fasta=str(fa),
            species="Test sp",
            strain=None,
            out=str(out_dir),
            training_set=None,
            bam=None,
            bam_library=None,
            long_reads_bam=str(bam),
            long_reads_library="auto",
            cpus=1,
            header_length=100,
            min_contig_length=1000,
            max_train_models=1000,
            genemark_mode="fast",
            busco_lineage="fungi_odb12",
            augustus_species="aspergillus_fumigatus",
            optimize_augustus=False,
        )

        fake_models = {
            f"ont_g{i}": {
                "contig": "contig_1",
                "location": (i * 10, i * 10 + 9),
                "strand": "+",
                "type": ["mRNA"],
                "CDS": [[(1, 5), (7, 12)]],
                "protein": ["MAA*"],
            }
            for i in range(4)
        }

        def fake_busco(_g, _l, out_gff, **_kw):
            with open(out_gff, "w") as fh:
                fh.write("##gff-version 3\n")

        captured_train_set = {}

        def fake_select(_g, ts, **_kw):
            captured_train_set.update(ts)
            return dict(list(ts.items())[:3])

        with (
            patch("funannotate2.train.startLogging", return_value=logging.getLogger("test_tr")),
            patch("funannotate2.train.finishLogging"),
            patch("funannotate2.train.system_info"),
            patch("funannotate2.train.analyzeAssemblySimple", return_value=({"size": 12000}, [], [])),
            patch(
                "funannotate2.train.filter_contigs_by_length",
                return_value=({"contig_1": "chr1"}, 1, 0, 12000, 0),
            ),
            patch("funannotate2.train.lookup_taxonomy", return_value={"kingdom": "Fungi"}),
            patch("funannotate2.train.validate_augustus_species", return_value=True),
            patch("funannotate2.train.validate_busco_lineage", return_value=True),
            patch("funannotate2.train.ensure_busco_lineage", return_value=str(tmp_path / "fungi_odb12")),
            patch("funannotate2.train.generate_rnaseq_training_set", return_value=(dict(fake_models), rnaseq_multi)),
            patch("funannotate2.train.run_buscolite", side_effect=fake_busco) as mock_busco,
            patch(
                "funannotate2.train.gff2dict",
                return_value={"b1": {"type": ["mRNA"], "CDS": [[(1, 5)]]}},
            ),
            patch("funannotate2.train.selectTrainingModels", side_effect=fake_select),
            patch("funannotate2.train.dict2gff3"),
            patch("funannotate2.train.train_augustus", return_value={}),
            patch("funannotate2.train.train_snap", return_value={}),
            patch("funannotate2.train.train_glimmerhmm", return_value={}),
            patch("funannotate2.train.which_path", return_value=None),
        ):
            train.train(args)

        assert mock_busco.called is expect_busco
        assert ("busco_b1" in captured_train_set) is expect_busco
        assert "ont_g0" in captured_train_set
