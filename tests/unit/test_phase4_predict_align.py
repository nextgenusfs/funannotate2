"""
Phase 4 unit tests covering reliability, accuracy, and efficiency fixes
in predict.py and align.py.
"""

import logging
from unittest.mock import patch

import pytest

from funannotate2 import align, predict


class TestAlignFixes:
    def test_align_mito_unset_db_returns_none_safely(self, monkeypatch, tmp_path):
        """align_mito returns (None, {}) when FUNANNOTATE2_DB is unset (False)."""
        monkeypatch.delenv("FUNANNOTATE2_DB", raising=False)
        monkeypatch.setitem(align.env, "FUNANNOTATE2_DB", False)
        f, d = align.align_mito(str(tmp_path / "genome.fa"))
        assert f is None
        assert d == {}

    def test_split_evidence_and_genes_per_isoform_partial_and_dedup(self, tmp_path):
        """
        - Rejects a gene where no single isoform is both 5'- and 3'-complete.
        - Keeps distinct splice isoforms sharing outer bounds & exon count.
        - Handles empty CDS lists without IndexError.
        """
        fake_aligns = {
            "both_partial": {
                "type": ["mRNA", "mRNA"],
                "contig": "c1",
                "strand": "+",
                "location": (1, 500),
                "pseudo": False,
                "partialStart": [False, True],
                "partialStop": [True, False],
                "CDS": [[(1, 200), (300, 500)], [(10, 200), (300, 490)]],
            },
            "empty_cds": {
                "type": ["mRNA"],
                "contig": "c1",
                "strand": "+",
                "location": (600, 800),
                "pseudo": False,
                "partialStart": [False],
                "partialStop": [False],
                "CDS": [[]],
            },
            "iso_a": {
                "type": ["mRNA"],
                "contig": "c1",
                "strand": "+",
                "location": (1000, 1500),
                "pseudo": False,
                "partialStart": [False],
                "partialStop": [False],
                "CDS": [[(1000, 1200), (1300, 1500)]],
            },
            "iso_b_diff_splice": {
                "type": ["mRNA"],
                "contig": "c1",
                "strand": "+",
                "location": (1000, 1500),
                "pseudo": False,
                "partialStart": [False],
                "partialStop": [False],
                "CDS": [[(1000, 1210), (1310, 1500)]],
            },
        }
        written = {}

        def fake_dict2gff3(d, output=None, source=None):
            written.update(d)

        with (
            patch("funannotate2.align.gff2dict", return_value=fake_aligns),
            patch("funannotate2.align.dict2gff3", side_effect=fake_dict2gff3),
        ):
            n_aligns, n_genes = align.split_evidence_and_genes(
                "in.gff3", "g.fa", "ev.gff3", "genes.gff3", gff_format="alignment"
            )

        assert n_aligns == 4
        assert n_genes == 2
        assert set(written.keys()) == {"iso_a", "iso_b_diff_splice"}


class TestPredictFixes:
    def test_calculate_weights_without_augustus_uses_best_trained_reference(self):
        """When augustus is skipped, weak predictors do not get weight 4 and 0-BUSCO models get 1."""
        scores = {
            "glimmerhmm": {
                "busco": 0.90,
                "train": {"average_aed": 0.20, "exon_sensitivity": 0.80},
            },
            "snap": {
                "busco": 0.50,
                "train": {"average_aed": 0.45, "exon_sensitivity": 0.40},
            },
            "empty_ext": {"busco": 0.0},
        }
        weights = {
            k: int(v)
            for k, v in (item.split(":") for item in predict.calculate_weights(scores, None))
        }
        assert weights["glimmerhmm"] == 2  # reference
        assert weights["snap"] == 1  # much worse than glimmerhmm
        assert weights["empty_ext"] == 1  # 0.0 BUSCO much worse than reference

    def test_merge_rename_models_honors_numbering_and_safe_default(self):
        def fake_gff2dict(gff, genome, annotation=None):
            out = dict(annotation or {})
            out[f"g_{gff}"] = {
                "contig": "c1",
                "location": (10, 100) if gff == "a" else (200, 300),
                "strand": "+",
                "type": ["mRNA"],
                "ids": [f"g_{gff}-T1"],
            }
            return out

        with (
            patch("funannotate2.predict.gff2dict", side_effect=fake_gff2dict),
            patch("funannotate2.predict.dict2gff3"),
        ):
            res = predict.merge_rename_models(
                ["a", "b"], "g.fa", "out.gff3", locus_tag="FUN", numbering=100
            )

        assert list(res.keys()) == ["FUN_000100", "FUN_000101"]
        assert res["FUN_000100"]["ids"] == ["FUN_000100-T1"]
        assert res["FUN_000101"]["ids"] == ["FUN_000101-T1"]

    def test_abinitio_wrapper_handles_system_exit_and_no_memory_monitor(self, tmp_path):
        """
        abinitio_wrapper with monitor_memory=False must catch SystemExit/OOM-like
        errors cleanly without raising UnboundLocalError on contig_length.
        """
        contig = tmp_path / "c1.fasta"
        contig.write_text(">c1\n" + "ACGT" * 50 + "\n")
        params = {"abinitio": {"snap": {"location": str(tmp_path / "snap.hmm")}}}
        test_logger = logging.getLogger("test_abinitio_wrapper")

        with patch("funannotate2.predict.run_snap", side_effect=SystemExit(1)):
            # Must not raise SystemExit or UnboundLocalError
            res = predict.abinitio_wrapper(
                str(contig), params, test_logger, monitor_memory=False
            )
        assert res is None

        with patch(
            "funannotate2.predict.run_snap",
            side_effect=RuntimeError("out of memory: killed by signal 9"),
        ):
            res2 = predict.abinitio_wrapper(
                str(contig), params, test_logger, monitor_memory=False
            )
        assert res2 is None

    def test_write_sorted_hints_sorts_and_handles_non_int_start(self, tmp_path):
        c1 = tmp_path / "c1.fasta"
        c2 = tmp_path / "c2.fasta"
        (tmp_path / "c1.fasta.hints").write_text(
            "##header\nc1\tsrc\tintron\t200\t250\t.\t+\t.\tgrp=a\nc1\tsrc\tintron\t50\t100\t.\t+\t.\tgrp=b\n"
        )
        (tmp_path / "c2.fasta.hints").write_text(
            "c2\tsrc\tintron\tnotanint\t90\t.\t+\t.\tgrp=c\n"
        )
        out = tmp_path / "all.hints.gff"
        predict._write_sorted_hints(
            [str(c1), str(c2)], str(tmp_path), ".hints", str(out), logging.getLogger("t")
        )
        lines = out.read_text().strip().splitlines()
        assert lines == [
            "c1\tsrc\tintron\t50\t100\t.\t+\t.\tgrp=b",
            "c1\tsrc\tintron\t200\t250\t.\t+\t.\tgrp=a",
            "c2\tsrc\tintron\tnotanint\t90\t.\t+\t.\tgrp=c",
        ]
