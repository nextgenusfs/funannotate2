"""
Dependency compatibility tests verifying funannotate2 integration with
gfftk, buscolite, gapmm2, and annorefine.
"""

import json
import os
from unittest.mock import patch

import pytest
from gfftk.gff import dict2gff3, validate_models

from funannotate2 import align, genbank, log, search, train


def test_run_buscolite_writes_summary_with_default_logger(tmp_path):
    """train.run_buscolite writes summary via buscolite.utilities.summary_writer."""
    output_gff = tmp_path / "busco.gff3"
    summary_file = tmp_path / "summary.txt"

    fake_results = {}
    fake_missing = ["100at123"]
    fake_stats = {
        "single-copy": 0,
        "fragmented": 0,
        "duplicated": 0,
        "missing": 1,
        "total": 1,
    }
    fake_cfg = {
        "name": "test_odb12",
        "number_of_species": "10",
        "number_of_BUSCOs": "1",
        "creation_date": "2026-01-01",
    }

    with patch("funannotate2.train.runbusco", return_value=(fake_results, fake_missing, fake_stats, fake_cfg)) as mock_rb:
        train.run_buscolite(
            genome=str(tmp_path / "genome.fa"),
            lineage=str(tmp_path / "lineage"),
            output=str(output_gff),
            summary=str(summary_file),
        )

    assert mock_rb.call_count == 1
    assert output_gff.exists()
    assert summary_file.exists()
    content = summary_file.read_text()
    assert "test_odb12" in content


def test_snap_dict_schema_with_gfftk_validate_and_dict2gff3(tmp_path):
    """SNAP dict emits product=hypothetical protein; and never product=[];."""
    # Simple ATG ... TAA single-exon coding sequence on contig1 (1-based coords 1..15)
    seq = "ATG" + "GCT" * 3 + "TAA"
    genes = {
        "snap1": {
            "name": None,
            "type": ["mRNA"],
            "transcript": [],
            "cds_transcript": [],
            "protein": [],
            "5UTR": [[]],
            "3UTR": [[]],
            "codon_start": [],
            "ids": ["snap1-T1"],
            "CDS": [[(1, len(seq))]],
            "mRNA": [[(1, len(seq))]],
            "strand": "+",
            "location": (1, len(seq)),
            "contig": "contig1",
            "product": ["hypothetical protein"],
            "source": "snap",
            "phase": [["?"]],
            "db_xref": [[]],
            "EC_number": [[]],
            "gene_synonym": [],
            "go_terms": [[]],
            "note": [[]],
            "partialStart": [],
            "partialStop": [],
            "pseudo": False,
        }
    }
    validated = validate_models(genes, {"contig1": seq}, logger=lambda msg: None, table=1, gap_filter=False)
    out_gff = tmp_path / "snap.gff3"
    dict2gff3(validated, output=str(out_gff))
    text = out_gff.read_text()
    assert "product=[];" not in text
    assert "product=hypothetical protein;" in text


def test_gff3_to_gbio_fasta_description_and_strip_stop(tmp_path):
    """gff3_to_gbio matches short contig IDs and strips trailing '*' from /translation."""
    # 30 bp flanking + 15 bp ORF + 30 bp flanking
    flank = "A" * 30
    cds = "ATG" + "GCT" * 3 + "TAA"
    full_seq = flank + cds + flank
    fasta = tmp_path / "genome.fa"
    fasta.write_text(f">contig1 some description length={len(full_seq)}\n{full_seq}\n")

    start = 31
    end = 30 + len(cds)
    gff3 = tmp_path / "models.gff3"
    gff3.write_text(
        "##gff-version 3\n"
        f"contig1\ttest\tgene\t{start}\t{end}\t.\t+\t.\tID=gene1\n"
        f"contig1\ttest\tmRNA\t{start}\t{end}\t.\t+\t.\tID=gene1-T1;Parent=gene1\n"
        f"contig1\ttest\texon\t{start}\t{end}\t.\t+\t.\tID=gene1-T1.exon1;Parent=gene1-T1\n"
        f"contig1\ttest\tCDS\t{start}\t{end}\t.\t+\t0\tID=gene1-T1.cds1;Parent=gene1-T1\n"
    )

    gb_out = tmp_path / "out.gbk"
    total, test_n = genbank.gff3_to_gbio(str(fasta), gff3, str(gb_out))
    assert total == 1
    assert test_n == 1
    gb_text = gb_out.read_text()
    assert '/translation="MAAA"' in gb_text
    assert "*" not in gb_text


def test_busco2tsv_odb12_lookup_and_duplicate_suffix(tmp_path):
    """busco2tsv strips _1 duplicate suffix, matches base_id or name, and skips blank lines."""
    buscodb = tmp_path / "fungi_odb12"
    buscodb.mkdir()
    (buscodb / "links_to_ODB12.txt").write_text(
        "\n"
        "1000at4751\tExample kinase\thttps://example.org/1000at4751\n"
        "\n"
        "2000at4751\tExample protease\n"
    )
    results = {
        "1000at4751_1": {
            "name": "OG_DIFF_NAME",
            "hit": "FUN2_000001-T1",
            "bitscore": 120.0,
            "evalue": 1e-30,
            "domains": [],
            "length": 200,
            "status": "duplicated",
        },
        "OTHER_KEY": {
            "name": "2000at4751",
            "hit": "FUN2_000002-T1",
            "bitscore": 95.0,
            "evalue": 1e-20,
            "domains": [],
            "length": 150,
            "status": "complete",
        },
    }
    raw_json = tmp_path / "busco.json"
    annot_tsv = tmp_path / "busco.tsv"
    annots = search.busco2tsv(results, str(buscodb), str(raw_json), str(annot_tsv))

    assert json.loads(raw_json.read_text()) == results
    tsv_text = annot_tsv.read_text()
    assert "BUSCO:1000at4751 [fungi_odb12] Example kinase" in tsv_text
    assert "1000at4751_1" not in tsv_text
    assert "BUSCO:OTHER_KEY [fungi_odb12] Example protease" in tsv_text
    assert "FUN2_000001-T1" in annots
    assert "FUN2_000002-T1" in annots


def test_system_info_includes_gapmm2():
    """log.system_info logs gapmm2 alongside gfftk, buscolite, and annorefine."""
    captured = []
    log.system_info(captured.append)
    assert len(captured) == 1
    msg = captured[0]
    for pkg in ("funannotate2 v", "gfftk v", "buscolite v", "gapmm2 v", "annorefine v"):
        assert pkg in msg


def test_align_proteins_cleans_tmp_and_reraises(tmp_path):
    """align_proteins removes mini_tmp, re-raises on failure, and skips parsing."""
    created_paths = []

    def failing_run(cmd, logger, stdout=None):
        created_paths.append(stdout)
        with open(stdout, "w") as fh:
            fh.write("partial")
        raise RuntimeError("miniprot failed")

    with (
        patch("funannotate2.align.runSubprocess", side_effect=failing_run),
        patch("funannotate2.align.split_evidence_and_genes") as mock_split,
    ):
        with pytest.raises(RuntimeError, match="miniprot failed"):
            align.align_proteins(
                str(tmp_path / "genome.fa"),
                str(tmp_path / "proteins.fa"),
                str(tmp_path / "ev.gff3"),
                str(tmp_path / "genes.gff3"),
                tmpdir=str(tmp_path),
            )

    assert len(created_paths) == 1
    assert not os.path.exists(created_paths[0])
    mock_split.assert_not_called()


def test_align_transcripts_default_logger(tmp_path):
    """align_transcripts succeeds when called with default log=None."""
    fake_stats = {"n": 1, "refine-left": 0, "refine-right": 0, "low-mapq": 0}
    with (
        patch("funannotate2.align.transcript_aligner", return_value=fake_stats),
        patch("funannotate2.align.split_evidence_and_genes", return_value=(1, 1)),
    ):
        align.align_transcripts(
            str(tmp_path / "genome.fa"),
            str(tmp_path / "transcripts.fa"),
            str(tmp_path / "ev.gff3"),
            str(tmp_path / "genes.gff3"),
        )
