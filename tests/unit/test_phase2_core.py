"""
Phase 2 unit tests covering core safety, correctness, and performance fixes
in clean, fastx, memory, utilities, and log.
"""

import argparse
import json
import logging
import os
import stat

import pytest

from funannotate2 import clean, fastx, log, memory, utilities


def _square(x):
    return x * x


def _fail_on_two(x):
    if x == 2:
        raise ValueError("boom on 2")
    return x


class TestCleanFixes:
    def test_is_duplicated_small_inside_large_real_mappy(self, tmp_path):
        """Real mappy detects a small contig embedded inside a much larger scaffold."""
        dup_seq = (
            "ATGCGTACGTTAGCTAGCTGACTGATCGTACG"
            "CCAATTGGCCAATTGGTTAACCGGAATTCCGG"
            "GCTAGCATGCATGCTACGTTCGATCGATCGAT"
        ) * 8  # 768 bp
        flank_a = "AACCGGTT" * 400
        flank_b = "TTGGCCAA" * 400
        big_seq = flank_a + dup_seq + flank_b
        other_seq = "CGTATAGCGCTTAAGCGCTAGCGATTACCGAT" * 24

        data = [
            {"header": "small_dup", "length": len(dup_seq), "sequence": dup_seq, "status": None},
            {"header": "small_uniq", "length": len(other_seq), "sequence": other_seq, "status": None},
            {"header": "big_scaf", "length": len(big_seq), "sequence": big_seq, "status": None},
        ]

        _, is_dup, pident, cov, qlen = clean.is_duplicated(data, 0, str(tmp_path), 95, 95)
        assert is_dup is True
        assert pident >= 95.0
        assert cov >= 95.0
        assert qlen == len(dup_seq)

        _, is_dup_u, _, _, _ = clean.is_duplicated(data, 1, str(tmp_path), 95, 95)
        assert is_dup_u is False

        # Largest contig (no larger contigs to compare against) returns False without error
        _, is_dup_last, _, _, _ = clean.is_duplicated(data, 2, str(tmp_path), 95, 95)
        assert is_dup_last is False

    def test_load_genome_n50(self, tmp_path):
        fa = tmp_path / "g.fa"
        fa.write_text(
            ">c1\n" + "A" * 100 + "\n"
            ">c2\n" + "C" * 50 + "\n"
            ">c3\n" + "G" * 25 + "\n"
            ">c4\n" + "T" * 25 + "\n"
        )
        data, n50 = clean.load_genome(str(fa))
        assert len(data) == 4
        assert n50 == 100

        empty = tmp_path / "empty.fa"
        empty.write_text("")
        data_e, n50_e = clean.load_genome(str(empty))
        assert data_e == []
        assert n50_e == 0

    def test_clean_preserves_user_tmpdir(self, tmp_path):
        user_tmp = tmp_path / "my_scratch"
        user_tmp.mkdir()
        sentinel = user_tmp / "keep_me.txt"
        sentinel.write_text("important")

        fa = tmp_path / "in.fa"
        seq = "ATGCGTACGTTAGCTAGCTGACTGATCGTACG" * 20
        fa.write_text(f">c1\n{seq}\n")
        out_fa = tmp_path / "out.fa"
        logfile = tmp_path / "clean.log"

        args = argparse.Namespace(
            fasta=str(fa),
            out=str(out_fa),
            minlen=10,
            pident=95,
            cov=95,
            cpus=1,
            rename=None,
            tmpdir=str(user_tmp),
            logfile=str(logfile),
            exhaustive=True,
            debug=False,
        )
        clean.clean(args)

        assert user_tmp.is_dir()
        assert sentinel.read_text() == "important"
        assert out_fa.exists()
        assert ">c1" in out_fa.read_text()


class TestFastxFixes:
    def test_analyze_assembly_bed_half_open_and_no_fxi(self, tmp_path):
        """BED coordinates are half-open [start, end), 1-bp features count as 1 bp, no .fxi written."""
        ro_dir = tmp_path / "ro"
        ro_dir.mkdir()
        fa = ro_dir / "asm.fa"
        # positions: 0..4=ATGCA, 5=a (1 bp masked), 6..7=CG, 8=N (1 bp gap), 9..11=TTT -> len 12
        fa.write_text(">c1\nATGCAaCGNTTT\n")
        os.chmod(fa, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)

        masked_bed = tmp_path / "masked.bed"
        gaps_bed = tmp_path / "gaps.bed"
        stats, bad_names, errors, _ = fastx.analyzeAssembly(
            str(fa), str(masked_bed), str(gaps_bed), header_max=16
        )
        assert not (ro_dir / "asm.fa.fxi").exists()
        assert stats["size"] == 12
        assert stats["softmasked"] == f"{1/12:.2%}"
        assert stats["gaps"] == f"{1/12:.2%}"
        assert bad_names == []
        assert errors == []

        masked_lines = masked_bed.read_text().strip().splitlines()
        assert masked_lines == ["c1\t5\t6\tRepeat_1"]
        gap_lines = gaps_bed.read_text().strip().splitlines()
        assert gap_lines == ["c1\t8\t9\tassembly-gap_1"]

        # Simple analysis also avoids creating .fxi
        s2, _, _ = fastx.analyzeAssemblySimple(str(fa))
        assert s2["n_contigs"] == 1
        assert not (ro_dir / "asm.fa.fxi").exists()

    def test_analyze_assembly_empty_fasta(self, tmp_path):
        empty = tmp_path / "empty.fa"
        empty.write_text("")
        stats, bad_names, errors, _ = fastx.analyzeAssembly(
            str(empty), str(tmp_path / "m.bed"), str(tmp_path / "g.bed")
        )
        assert stats["n_contigs"] == 0
        assert stats["size"] == 0
        assert stats["softmasked"] == "0.00%"
        assert stats["gaps"] == "0.00%"
        assert bad_names == []
        assert errors == []

    def test_fasta2chunks_guards_and_no_fxi(self, tmp_path):
        empty = tmp_path / "empty.fa"
        empty.write_text("")
        assert fastx.fasta2chunks(str(empty), 2, str(tmp_path / "c1")) == []
        assert not (tmp_path / "empty.fa.fxi").exists()

        with pytest.raises(ValueError, match="chunks must be >= 1"):
            fastx.fasta2chunks(str(empty), 0, str(tmp_path / "c2"))


class TestUtilitiesAndMemoryFixes:
    def test_run_thread_job_progress_true(self):
        futures = utilities.runThreadJob(_square, [(1,), (2,), (3,)], cpus=2, progress=True)
        assert [f.result() for f in futures] == [1, 4, 9]

    def test_run_process_job_order_and_error_propagation(self):
        res = utilities.runProcessJob(_square, [(3,), (1,), (2,)], cpus=2)
        assert res == [9, 1, 4]

        with pytest.raises(ValueError, match="boom on 2"):
            utilities.runProcessJob(_fail_on_two, [(1,), (2,), (3,)], cpus=2)

    def test_checkfile_rejects_broken_and_dir_symlinks(self, tmp_path):
        broken = tmp_path / "broken_link"
        os.symlink(str(tmp_path / "does_not_exist"), str(broken))
        assert utilities.checkfile(str(broken)) is False

        d = tmp_path / "subdir"
        d.mkdir()
        dir_link = tmp_path / "dir_link"
        os.symlink(str(d), str(dir_link))
        assert utilities.checkfile(str(dir_link)) is False

    def test_which_path_unset_env(self, monkeypatch):
        monkeypatch.delenv("PATH", raising=False)
        assert utilities.which_path("definitely_not_a_binary") is None

    def test_get_odb_version_natural_sort(self, tmp_path):
        dj = tmp_path / "downloads.json"
        dj.write_text(
            json.dumps(
                {
                    "busco": {
                        "a": ["url", "fungi_odb9"],
                        "b": ["url", "fungi_odb12.2"],
                        "c": ["url", "fungi_odb12.10"],
                    }
                }
            )
        )
        assert utilities.get_odb_version(str(dj)) == "odb12.10"

    def test_rename_gff_contigs_preserves_fasta_section(self, tmp_path):
        gff = tmp_path / "in.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "##sequence-region old1 1 100\n"
            "old1\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1\n"
            "##FASTA\n"
            ">old1 some desc\n"
            "ATGCATGC\n"
        )
        out = tmp_path / "out.gff3"
        utilities.rename_gff_contigs(str(gff), str(out), {"old1": "new1"})
        text = out.read_text()
        assert "##sequence-region new1 1 100" in text
        assert "new1\tsrc\tgene\t1\t100" in text
        assert "##FASTA\n>new1 some desc\nATGCATGC\n" in text

    def test_filter_and_write_gff3_inclusive_isoforms_and_ncrna(self, tmp_path):
        gff = tmp_path / "in.gff3"
        gff.write_text(
            "##gff-version 3\n"
            # Exact boundary: 1..90 = 90 bp = 30 aa (kept with min=30)
            "c1\ts\tgene\t1\t90\t.\t+\t.\tID=g_exact30\n"
            "c1\ts\tmRNA\t1\t90\t.\t+\t.\tID=g_exact30-T1;Parent=g_exact30\n"
            "c1\ts\tCDS\t1\t90\t.\t+\t0\tID=c1;Parent=g_exact30-T1\n"
            # Exact boundary: 1..89 = 89 bp = 29 aa (filtered with min=30)
            "c1\ts\tgene\t200\t288\t.\t+\t.\tID=g_29\n"
            "c1\ts\tmRNA\t200\t288\t.\t+\t.\tID=g_29-T1;Parent=g_29\n"
            "c1\ts\tCDS\t200\t288\t.\t+\t0\tID=c2;Parent=g_29-T1\n"
            # Two 20-aa isoforms MUST NOT sum to 40 aa
            "c1\ts\tgene\t400\t520\t.\t+\t.\tID=g_two_short\n"
            "c1\ts\tmRNA\t400\t459\t.\t+\t.\tID=g_two_short-T1;Parent=g_two_short\n"
            "c1\ts\tCDS\t400\t459\t.\t+\t0\tID=c3;Parent=g_two_short-T1\n"
            "c1\ts\tmRNA\t461\t520\t.\t+\t.\tID=g_two_short-T2;Parent=g_two_short\n"
            "c1\ts\tCDS\t461\t520\t.\t+\t0\tID=c4;Parent=g_two_short-T2\n"
            # Non-coding tRNA gene must be preserved
            "c1\ts\tgene\t600\t672\t.\t+\t.\tID=g_trna\n"
            "c1\ts\ttRNA\t600\t672\t.\t+\t.\tID=g_trna-T1;Parent=g_trna\n"
            "c1\ts\texon\t600\t672\t.\t+\t.\tID=e_trna;Parent=g_trna-T1\n"
        )
        out = tmp_path / "out.gff3"
        stats = utilities.filter_and_write_gff3(
            str(gff), str(out), min_protein_length=30, max_protein_length=30000, sort_features=True
        )
        text = out.read_text()
        assert stats["kept"] == 2
        assert stats["filtered"] == 2
        assert "g_exact30" in text
        assert "g_trna" in text
        assert "g_29" not in text
        assert "g_two_short" not in text

    def test_memory_helpers_edge_cases(self, tmp_path):
        fa = tmp_path / "c.fa"
        fa.write_text(">c1\n" + "ACGT" * 25 + "\n")
        assert memory.get_contig_length(str(fa)) == 100

        pred = memory.predict_memory_usage("snap", 1_000_000)
        assert pred["contig_size_mb"] == pytest.approx(1.0)
        assert pred["predicted_peak_mb"] == pytest.approx(93.3)

        empty_est = memory.estimate_total_memory_usage([str(fa)], [])
        assert empty_est["total_predicted_peak_mb"] == 0

        sugg = memory.suggest_cpu_allocation(100.0, 0.0, 4)
        assert sugg["suggested_cpus"] == 1
        assert sugg["memory_utilization_percent"] == 0.0

    def test_log_start_finish_no_duplicate_handlers(self, tmp_path):
        lf1 = tmp_path / "a.log"
        lf2 = tmp_path / "b.log"
        l1 = log.startLogging(logfile=str(lf1))
        assert len(l1.handlers) == 2
        l2 = log.startLogging(logfile=str(lf2))
        assert len(l2.handlers) == 2
        log.finishLogging(l2.info, "test_mod")
        assert len(logging.getLogger(log.__name__).handlers) == 0
