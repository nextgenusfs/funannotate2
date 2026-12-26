import json
import os
import re
import subprocess
import sys
import tempfile
import uuid

import json_repair
import pyhmmer
from buscolite.busco import runbusco
from natsort import natsorted

from .config import env
from .name_cleaner import capfirst, morethanXnumbers, number_present
from .utilities import checkfile

_UNIPROT_TAG_RE = re.compile(r"\s+(OS|OX|GN|PE|SV)=")
_VALID_GENE_NAME_RE = re.compile(r"[A-Za-z][A-Za-z0-9_-]{2,}")
_DB_KEY_MAP = {
    "ec_number": "EC_number",
    "go_term": "go_terms",
    "go_terms": "go_terms",
    "dbxref": "db_xref",
    "db_xref": "db_xref",
}


def _get_db_dir():
    """Return FUNANNOTATE2_DB path if configured, else None."""
    db_dir = env.get("FUNANNOTATE2_DB") or os.environ.get("FUNANNOTATE2_DB")
    if isinstance(db_dir, str) and db_dir:
        return db_dir
    return None


def pyhmmer_version():
    return pyhmmer.__version__


def hmmer_search(hmmfile, sequences, cpus=0, bit_cutoffs=None, evalue=10.0):
    """
    Perform an HMMER search using the provided HMM file and sequences.

    This function utilizes the `pyhmmer` library to search for sequence alignments against a given HMM file. It processes the results to extract relevant information about each hit, including domain details and scoring metrics.

    Args:
        hmmfile (str): Path to the HMM file.
        sequences (list): List of sequences to search against.
        cpus (int, optional): Number of CPUs to use for the search. Defaults to 0.
        bit_cutoffs (list, optional): List of bit score cutoffs for reporting hits. Defaults to None.
        evalue (float, optional): E-value threshold for reporting hits. Defaults to 10.0.

    Returns:
        list: A list of dictionaries containing information about the hits found, including:
            - id (str): Identifier of the hit.
            - gene (str): Gene description of the hit.
            - name (str): Name of the query sequence.
            - accession (str or None): Accession of the query sequence.
            - description (str or None): Description of the query sequence.
            - seq_length (int): Length of the sequence.
            - hmm_length (int): Length of the HMM.
            - hmm_aln_length (int): Alignment length of the HMM.
            - hmm_coverage (float): Coverage of the HMM alignment.
            - bitscore (float): Bit score of the hit.
            - evalue (float): E-value of the hit.
            - domains (list): List of domain information dictionaries.
    """
    results = []
    with pyhmmer.plan7.HMMFile(hmmfile) as hfile:
        for top_hits in pyhmmer.hmmsearch(
            hfile, sequences, cpus=cpus, bit_cutoffs=bit_cutoffs, E=evalue
        ):
            for hit in top_hits:
                if hit.included:
                    domains = []
                    for h in hit.domains.included:
                        hmm_aln = h.alignment.hmm_to - h.alignment.hmm_from + 1
                        env_len = h.env_to - h.env_from + 1
                        domains.append(
                            {
                                "hmm_from": h.alignment.hmm_from,
                                "hmm_to": h.alignment.hmm_to,
                                "hmm_length": h.alignment.hmm_length,
                                "hmm_aln": hmm_aln,
                                "env_from": h.env_from,
                                "env_to": h.env_to,
                                "env_length": env_len,
                                "score": h.score,
                            }
                        )
                    if not domains:
                        continue
                    s_domains = sorted(domains, key=lambda x: x["score"], reverse=True)
                    hmm_len = s_domains[0]["hmm_length"]
                    results.append(
                        {
                            "id": hit.name,
                            "gene": hit.description,
                            "name": top_hits.query.name,
                            "accession": top_hits.query.accession,
                            "description": top_hits.query.description,
                            "seq_length": hit.length,
                            "hmm_length": hmm_len,
                            "hmm_aln_length": s_domains[0]["hmm_aln"],
                            "hmm_coverage": (
                                s_domains[0]["hmm_aln"] / hmm_len if hmm_len > 0 else 0.0
                            ),
                            "bitscore": hit.score,
                            "evalue": hit.evalue,
                            "domains": s_domains,
                        }
                    )
    return results


def hmmer_scan(hmmfile, sequences, cpus=0, bit_cutoffs=None, evalue=10.0):
    """
    Perform HMMER scan on sequences using the provided HMM file.

    This function utilizes the `pyhmmer` library to scan sequences against a specified HMM file. It processes the results to extract relevant information about each hit, including domain details and scoring metrics.

    Args:
        hmmfile (str): Path to the HMM file.
        sequences (list): List of sequences to scan.
        cpus (int, optional): Number of CPUs to use. Defaults to 0.
        bit_cutoffs (float, optional): Bit score cutoff for reporting hits. Defaults to None.
        evalue (float, optional): E-value threshold for reporting hits. Defaults to 10.0.

    Returns:
        list: A list of dictionaries containing information about the hits, including:
            - id (str): Identifier of the query sequence.
            - gene (str or None): Gene description of the query sequence.
            - name (str): Name of the hit.
            - accession (str or None): Accession of the hit.
            - description (str or None): Description of the hit.
            - seq_length (int): Length of the query sequence.
            - hmm_length (int): Length of the HMM.
            - hmm_aln_length (int): Alignment length of the HMM.
            - hmm_coverage (float): Coverage of the HMM alignment.
            - bitscore (float): Bit score of the hit.
            - evalue (float): E-value of the hit.
            - domains (list): List of domain information dictionaries.
    """
    results = []
    with pyhmmer.plan7.HMMFile(hmmfile) as hfile:
        for top_hits in pyhmmer.hmmscan(
            sequences, hfile, cpus=cpus, bit_cutoffs=bit_cutoffs, E=evalue
        ):
            for hit in top_hits:
                if hit.included:
                    domains = []
                    for h in hit.domains.included:
                        hmm_aln = h.alignment.hmm_to - h.alignment.hmm_from + 1
                        env_len = h.env_to - h.env_from + 1
                        domains.append(
                            {
                                "hmm_from": h.alignment.hmm_from,
                                "hmm_to": h.alignment.hmm_to,
                                "hmm_length": h.alignment.hmm_length,
                                "hmm_aln": hmm_aln,
                                "env_from": h.env_from,
                                "env_to": h.env_to,
                                "env_length": env_len,
                                "score": h.score,
                            }
                        )
                    if not domains:
                        continue
                    s_domains = sorted(domains, key=lambda x: x["score"], reverse=True)
                    hmm_len = s_domains[0]["hmm_length"]
                    results.append(
                        {
                            "id": top_hits.query.name,
                            "gene": top_hits.query.description,
                            "name": hit.name,
                            "accession": hit.accession,
                            "description": hit.description,
                            "seq_length": len(top_hits.query.sequence),
                            "hmm_length": hmm_len,
                            "hmm_aln_length": s_domains[0]["hmm_aln"],
                            "hmm_coverage": (
                                s_domains[0]["hmm_aln"] / hmm_len if hmm_len > 0 else 0.0
                            ),
                            "bitscore": hit.score,
                            "evalue": hit.evalue,
                            "domains": s_domains,
                        }
                    )
    return results


def digitize_sequences(seqs):
    """
    Digitize a list of sequences using the pyhmmer library.

    This function reads a sequence file and converts the sequences into a digital format using the `pyhmmer.easel` module. It utilizes an amino acid alphabet for the conversion.

    Args:
        seqs (str): Path to the sequence file to be digitized.

    Returns:
        list: A list of digitized sequences.
    """
    alphabet = pyhmmer.easel.Alphabet.amino()
    sequences = []
    with pyhmmer.easel.SequenceFile(seqs, digital=True, alphabet=alphabet) as seq_file:
        sequences = list(seq_file)
    return sequences


def pfam_search(sequences, cpus=0):
    """
    Perform a Pfam search using the Pfam-A HMM database and the provided sequences.

    This function checks for the existence of the Pfam-A HMM database file and uses the `hmmer_search` function to search for sequence alignments. It utilizes the `checkfile` utility to verify the file's presence and size.

    Args:
        sequences (list): List of sequences to search against.
        cpus (int, optional): Number of CPUs to use for the search. Defaults to 0.

    Returns:
        list: A list of dictionaries containing information about the hits found using the Pfam search, or None if the database file is not found.
    """
    db_dir = _get_db_dir()
    if not db_dir:
        return None
    pfam_hmms = os.path.join(db_dir, "Pfam-A.hmm.h3m")
    results = None
    if checkfile(pfam_hmms):
        results = hmmer_search(pfam_hmms, sequences, cpus=cpus, bit_cutoffs="gathering")
    return results


def pfam2tsv(results, output, annots):
    """
    Write PFAM results to a TSV file and generate annotations.

    This function processes PFAM search results, writes them to a TSV file, and generates annotations in a separate file. It uses the `add2dict` utility to organize annotations in a dictionary format.

    Args:
        results (list): List of PFAM results.
        output (str): Path to the output TSV file.
        annots (str): Path to the annotations file.

    Returns:
        dict: A dictionary containing annotations, where keys are gene IDs and values are lists of annotation details.
    """
    a = {}
    with open(output, "w") as outfile:
        json.dump(results, outfile, indent=2)
    for result in natsorted(results, key=lambda x: x["id"]):
        acc = result.get("accession") or result.get("name")
        if acc:
            a = add2dict(a, result["id"], "db_xref", f"PFAM:{acc}")
    with open(annots, "w") as annot:
        for gene_id, entry in natsorted(a.items()):
            for val in entry.get("db_xref", []):
                annot.write(f"{gene_id}\tdb_xref\t{val}\n")
    return a


def dbcan_search(sequences, cpus=0, evalue=1e-15):
    """
    Perform a search using dbCAN HMM profiles on the provided sequences.

    Uses `pyhmmer.hmmsearch` (faster than `hmmscan`), filters by HMM coverage >= 0.35,
    groups by CAZy family (handling lowercase HMM names like cohesin/dockerin), and
    keeps the best hit per family sorted by (evalue, -bitscore).

    Args:
        sequences (list): List of sequences to search.
        cpus (int, optional): Number of CPUs to use. Defaults to 0.
        evalue (float, optional): E-value threshold for reporting hits. Defaults to 1e-15.

    Returns:
        list: A list of dictionaries containing information about the best hits for each sequence, filtered by HMM coverage.
    """
    db_dir = _get_db_dir()
    if not db_dir:
        return None
    dbcan_hmms = os.path.join(db_dir, "dbCAN.hmm.h3m")
    results = None
    if checkfile(dbcan_hmms):
        raw_results = hmmer_search(dbcan_hmms, sequences, cpus=cpus, evalue=evalue)
        results = []
        filt = {}
        for res in raw_results:
            if res["hmm_coverage"] < 0.35:
                continue
            family = res["name"].replace(".hmm", "").split("_")[0]
            filt.setdefault(res["id"], {}).setdefault(family, []).append(res)
        for v in filt.values():
            for resL in v.values():
                sl = sorted(resL, key=lambda x: (x["evalue"], -x.get("bitscore", 0.0)))
                results.append(sl[0])
    return results


def dbcan2tsv(results, output, annots):
    """
    Write dbCAN results to a TSV file and generate annotations.

    This function processes dbCAN search results, writes them to a TSV file, and generates annotations in a separate file. It uses the `add2dict` utility to organize annotations in a dictionary format.

    Args:
        results (list): List of dbCAN results.
        output (str): Path to the output TSV file.
        annots (str): Path to the annotations file.

    Returns:
        dict: A dictionary containing annotations, where keys are gene IDs and values are lists of annotation details.
    """
    a = {}
    with open(output, "w") as outfile:
        json.dump(results, outfile, indent=2)
    for result in natsorted(results, key=lambda x: x["id"]):
        hit = result["name"].replace(".hmm", "").split("_")[0]
        a = add2dict(a, result["id"], "note", f"CAZy:{hit}")
    with open(annots, "w") as annot:
        for gene_id, entry in natsorted(a.items()):
            for val in entry.get("note", []):
                annot.write(f"{gene_id}\tnote\t{val}\n")
    return a


def diamond_blast(db, query, cpus=1, evalue=10.0, max_target_seqs=1, tmpdir=None):
    """
    Run a protein BLAST using Diamond.

    This function executes a Diamond BLAST search with the specified parameters, processes the output in JSON format, and returns the results. It uses a temporary file to store intermediate results and ensures cleanup after processing.

    Args:
        db (str): Path to the Diamond database.
        query (str): Path to the query file.
        cpus (int, optional): Number of CPUs to use. Defaults to 1.
        evalue (float, optional): E-value threshold. Defaults to 10.0.
        max_target_seqs (int, optional): Maximum number of target sequences to report. Defaults to 1.
        tmpdir (str, optional): Temporary directory to store intermediate files. Defaults to the system temporary directory (``tempfile.gettempdir()``), which honors ``$TMPDIR``.

    Returns:
        list: JSON formatted results of the BLAST search.
    """
    # use diamond as protein blast
    if tmpdir is None:
        tmpdir = tempfile.gettempdir()
    tmpfile = os.path.join(tmpdir, f"diamond_{uuid.uuid4()}")
    cmd = [
        "diamond",
        "blastp",
        "--sensitive",
        "--query",
        query,
        "--threads",
        str(cpus),
        "--db",
        db,
        "--evalue",
        str(evalue),
        "--max-target-seqs",
        str(max_target_seqs),
        "--outfmt",
        "104",
        "qseqid",
        "qtitle",
        "qlen",
        "sseqid",
        "stitle",
        "slen",
        "pident",
        "length",
        "qstart",
        "qend",
        "sstart",
        "send",
        "evalue",
        "bitscore",
        "--tmpdir",
        tmpdir,
        "--out",
        tmpfile,
    ]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(
                f"diamond blastp failed (exit {proc.returncode}): {(proc.stderr or '').strip()}"
            )
        if not os.path.isfile(tmpfile) or os.path.getsize(tmpfile) == 0:
            return []
        with open(tmpfile) as infile:
            results = json_repair.load(infile)
        return results if isinstance(results, list) else []
    finally:
        if os.path.isfile(tmpfile):
            os.remove(tmpfile)


def merops_blast(query, evalue=1e-5, cpus=1, max_target_seqs=1, tmpdir=None):
    """
    Run a BLAST search against the MEROPS database using Diamond.

    This function performs a BLAST search against the MEROPS database with the specified parameters. It calculates coverage for each result and extracts family information from the search output.

    Args:
        query (str): Path to the query file.
        evalue (float, optional): E-value threshold for reporting hits. Defaults to 1e-5.
        cpus (int, optional): Number of CPUs to use. Defaults to 1.
        max_target_seqs (int, optional): Maximum number of target sequences to report. Defaults to 1.
        tmpdir (str, optional): Temporary directory forwarded to ``diamond_blast`` for intermediate files. Defaults to the system temporary directory.

    Returns:
        list: A list of dictionaries containing information about the hits found, including coverage and family details.
    """
    db_dir = _get_db_dir()
    if not db_dir:
        return None
    merops_db = os.path.join(db_dir, "merops.dmnd")
    results = None
    if checkfile(merops_db):
        results = []
        raw_results = diamond_blast(
            merops_db,
            query,
            cpus=cpus,
            evalue=evalue,
            max_target_seqs=max_target_seqs,
            tmpdir=tmpdir,
        )
        for res in raw_results:
            qlen = res.get("qlen", 0)
            if qlen:
                if "qstart" in res and "qend" in res:
                    coverage = ((abs(res["qend"] - res["qstart"]) + 1) / qlen) * 100.0
                else:
                    coverage = (res["length"] / qlen) * 100.0
            else:
                coverage = 0.0
            res["cov"] = coverage
            parts = res.get("stitle", "").split(None, 2)
            res["family"] = parts[1] if len(parts) >= 2 else ""
            results.append(res)
    return results


def merops2tsv(results, output, annots):
    """
    Write MEROPS results to TSV files and generate annotations.

    This function processes MEROPS search results, writes them to a TSV file, and generates annotations in a separate file. It uses the `add2dict` utility to organize annotations in a dictionary format.

    Args:
        results (list): List of MEROPS search results.
        output (str): Path to the output file for JSON results.
        annots (str): Path to the output file for annotations.

    Returns:
        dict: A dictionary containing annotations, where keys are query sequence IDs and values are lists of annotation details.
    """
    a = {}
    with open(output, "w") as outfile:
        json.dump(results, outfile, indent=2)
    for result in results:
        a = add2dict(
            a,
            result["qseqid"],
            "note",
            f"MEROPS:{result['sseqid']} {result['family']}",
        )
    with open(annots, "w") as annot:
        for gene_id, entry in natsorted(a.items()):
            for val in entry.get("note", []):
                annot.write(f"{gene_id}\tnote\t{val}\n")
    return a


def swissprot_blast(
    query,
    evalue=1e-5,
    cpus=1,
    min_pident=60,
    min_cov=60,
    max_target_seqs=1,
    tmpdir=None,
):
    """
    Perform a BLAST search against the SwissProt database using Diamond.

    This function uses the Diamond tool to search a query file against the SwissProt database. It filters results based on minimum percentage identity and coverage, and parses the SwissProt headers for additional information.

    Args:
        query (str): Path to the query file.
        evalue (float, optional): E-value threshold for reporting hits. Defaults to 1e-5.
        cpus (int, optional): Number of CPUs to use. Defaults to 1.
        min_pident (int, optional): Minimum percentage identity required for a hit. Defaults to 60.
        min_cov (int, optional): Minimum coverage percentage required for a hit. Defaults to 60.
        max_target_seqs (int, optional): Maximum number of target sequences to report. Defaults to 1.
        tmpdir (str, optional): Temporary directory forwarded to ``diamond_blast`` for intermediate files. Defaults to the system temporary directory.

    Returns:
        list: A list of dictionaries containing information about the filtered hits, including coverage, percentage identity, and alignment details.
    """
    db_dir = _get_db_dir()
    if not db_dir:
        return None
    uniprot_db = os.path.join(db_dir, "uniprot.dmnd")
    results = None
    if checkfile(uniprot_db):
        results = []
        raw_results = diamond_blast(
            uniprot_db,
            query,
            cpus=cpus,
            evalue=evalue,
            max_target_seqs=max_target_seqs,
            tmpdir=tmpdir,
        )
        for res in raw_results:
            if res["pident"] >= min_pident:
                qlen = res.get("qlen", 0)
                if qlen:
                    if "qstart" in res and "qend" in res:
                        coverage = (
                            (abs(res["qend"] - res["qstart"]) + 1) / qlen
                        ) * 100.0
                    else:
                        coverage = (res["length"] / qlen) * 100.0
                else:
                    coverage = 0.0
                if coverage >= min_cov:
                    r = parse_swissprot_headers(res["stitle"])
                    r["cov"] = round(coverage, 2)
                    r["pident"] = res["pident"]
                    r["evalue"] = res["evalue"]
                    r["aln_length"] = res["length"]
                    r["query"] = res["qseqid"]
                    qtitle_parts = res.get("qtitle", "").split()
                    r["gene"] = qtitle_parts[0] if qtitle_parts else res["qseqid"]
                    r["qstart"] = res["qstart"]
                    r["qend"] = res["qend"]
                    r["sstart"] = res["sstart"]
                    r["send"] = res["send"]
                    r["slen"] = res["slen"]
                    r["qlen"] = res["qlen"]
                    results.append(r)
    return results


def parse_swissprot_headers(header):
    """
    Parse the header of a SwissProt entry to extract relevant information.

    Strictly splits on known UniProt tags (OS/OX/GN/PE/SV=) so arbitrary `XX=`
    substrings inside descriptions or organism names do not truncate fields.

    Args:
        header (str): The header string of the SwissProt entry.

    Returns:
        dict: Parsed dictionary with description, accession, sp_name, and optional tags.
    """
    if " " in header:
        sseqid, rest = header.split(" ", 1)
    else:
        sseqid, rest = header, ""
    id_parts = sseqid.split("|")
    if len(id_parts) >= 3:
        accession, sp_name = id_parts[1], id_parts[2]
    elif len(id_parts) == 2:
        accession, sp_name = id_parts[0], id_parts[1]
    else:
        accession, sp_name = sseqid, sseqid

    matches = list(_UNIPROT_TAG_RE.finditer(rest))
    raw_desc = rest[: matches[0].start()] if matches else rest
    bad_desc_words = {"(Fragment)", "homolog", "homolog,", "AltName:"}
    description = " ".join(w for w in raw_desc.split() if w not in bad_desc_words)

    d = {"description": description, "accession": accession, "sp_name": sp_name}
    for idx, match in enumerate(matches):
        key = match.group(1)
        val_start = match.end()
        val_end = matches[idx + 1].start() if idx + 1 < len(matches) else len(rest)
        val = rest[val_start:val_end].strip()
        if key == "GN":
            d[key] = val.split(" ")[0].replace("-", "")
        else:
            d[key] = val
    return d


def swissprot2tsv(results, output, annots):
    """
    Converts Swiss-Prot results to TSV format and generates annotations.

    This function processes a list of Swiss-Prot results, writes the results to a JSON file,
    and generates annotations in a TSV format. It returns a dictionary containing the processed
    results with additional annotations.

    Parameters:
    - results (list): A list of dictionaries containing Swiss-Prot result data.
    - output (str): The file path where the JSON output will be written.
    - annots (str): The file path where the TSV annotations will be written.

    Returns:
    - dict: A dictionary containing the processed results with annotations.
    """
    a = {}
    with open(output, "w") as outfile:
        json.dump(results, outfile, indent=2)
    for result in results:
        a = add2dict(
            a,
            result["query"],
            "db_xref",
            f"UniProtKB/Swiss-Prot:{result['accession']}",
        )
        product = swissprot_clean_product(result["description"])
        if "GN" in result and swissprot_valid_gene(result["GN"]):
            a = add2dict(a, result["query"], "name", result["GN"])
            a = add2dict(a, result["query"], "product", product)
        else:
            a = add2dict(
                a,
                result["query"],
                "note",
                f"{result['pident']}% identical to {result['sp_name']} {product}",
            )
    with open(annots, "w") as annot:
        for gene_id, entry in natsorted(a.items()):
            for key, vals in entry.items():
                for val in vals:
                    annot.write(f"{gene_id}\t{key}\t{val}\n")
    return a


def parse_annotations(tsv):
    """
    Parse a three-column annotation file into a dictionary with robust error handling.

    This function reads a TSV file containing annotations, where each line consists of a gene,
    a database identifier, and a value. It processes the file and returns a dictionary where
    each gene is a key, and its associated database and value are stored as entries.

    Lines that are not properly formatted (not exactly 3 tab-separated columns) are skipped
    and reported as parsing errors.

    Parameters:
    - tsv (str): The file path to the annotation file in TSV format.

    Returns:
    - tuple: (dict, dict) A tuple containing:
        - dict: A dictionary with genes as keys and their corresponding database and value entries.
        - dict: A dictionary with parsing error information including file path, line numbers, and problematic lines.
    """
    import logging

    logger = logging.getLogger(__name__)

    # parse a three column annotation file into a dictionary
    a = {}
    parse_errors = {
        "file": tsv,
        "malformed_lines": [],
        "empty_lines": 0,
        "comment_lines": 0,
        "total_lines": 0,
        "parsed_lines": 0,
    }

    try:
        with open(tsv, "r") as infile:
            for line_num, line in enumerate(infile, 1):
                parse_errors["total_lines"] += 1
                original_line = line
                line = line.rstrip("\r\n")

                # Skip empty lines
                if not line:
                    parse_errors["empty_lines"] += 1
                    continue

                # Skip comment lines (starting with #)
                if line.startswith("#"):
                    parse_errors["comment_lines"] += 1
                    continue

                # Split by tab and check column count
                columns = line.split("\t")

                if len(columns) != 3:
                    parse_errors["malformed_lines"].append(
                        {
                            "line_number": line_num,
                            "line_content": original_line.rstrip(),
                            "column_count": len(columns),
                            "error": f"Expected 3 columns, found {len(columns)}",
                        }
                    )
                    continue

                gene, db, value = columns

                # Check for empty values in any column
                if not gene.strip() or not db.strip() or not value.strip():
                    parse_errors["malformed_lines"].append(
                        {
                            "line_number": line_num,
                            "line_content": original_line.rstrip(),
                            "column_count": len(columns),
                            "error": "One or more columns are empty",
                        }
                    )
                    continue

                # Normalize common annotation key variants (#96)
                db_clean = db.strip()
                db_clean = _DB_KEY_MAP.get(db_clean.lower(), db_clean)

                # Successfully parsed line
                a = add2dict(a, gene.strip(), db_clean, value.strip())
                parse_errors["parsed_lines"] += 1

    except FileNotFoundError:
        logger.error(f"Annotation file not found: {tsv}")
        parse_errors["file_error"] = f"File not found: {tsv}"
    except PermissionError:
        logger.error(f"Permission denied reading annotation file: {tsv}")
        parse_errors["file_error"] = f"Permission denied: {tsv}"
    except Exception as e:
        logger.error(f"Unexpected error reading annotation file {tsv}: {str(e)}")
        parse_errors["file_error"] = f"Unexpected error: {str(e)}"

    return a, parse_errors


def add2dict(adict, gene, key, value):
    """
    Add a key-value pair to a nested dictionary structure.

    This function updates a dictionary by adding a value to a list associated with a specific key
    within a nested dictionary. If the gene is not present in the dictionary, a new entry is created.
    If the key already exists for the gene, the value is appended to the list; otherwise, a new list
    is created for the key.

    Parameters:
    - adict (dict): The dictionary to be updated.
    - gene (str): The key for the outer dictionary.
    - key (str): The key for the inner dictionary.
    - value (any): The value to be added to the list associated with the inner key.

    Returns:
    - dict: The updated dictionary with the new key-value pair.
    """
    if gene not in adict:
        adict[gene] = {key: [value]}
    else:
        if key in adict[gene]:
            if value not in adict[gene][key]:
                adict[gene][key].append(value)
        else:
            adict[gene][key] = [value]
    return adict


def swissprot_valid_gene(name):
    if not name or not isinstance(name, str):
        return False
    return bool(
        _VALID_GENE_NAME_RE.fullmatch(name)
        and not name.lower().startswith("orf")
        and not morethanXnumbers(name, 3)
    )


def swissprot_clean_product(description):
    """
    Clean a product description by removing specified unwanted words.

    This function processes a product description string by removing certain predefined words
    such as "(Fragment)", "homolog", "homolog,", and "AltName:". The cleaned description is
    returned as a string without these unwanted words.

    Parameters:
    - description (str): The input product description to be cleaned.

    Returns:
    - str: The cleaned product description with specified words removed.
    """
    bad_words = {"(Fragment)", "homolog", "homolog,", "AltName:"}
    descript = description.split(" ")
    final_desc = [x for x in descript if x not in bad_words]
    return " ".join(final_desc)


def busco_search(query, buscodb, cpus=1, logger=False):
    """
    Run BUSCO search on a query using a specified BUSCO database.

    This function executes a BUSCO search on the provided query file using the specified BUSCO database.
    It utilizes the `runbusco` function to perform the search in protein mode and returns the results.

    Args:
        query (str): Path to the query file to be analyzed.
        buscodb (str): Path to the BUSCO database to be used for the search.
        cpus (int, optional): Number of CPUs to allocate for the search process. Defaults to 1.
        logger (bool or logging.Logger, optional): Logger object for logging messages. Defaults to False.

    Returns:
        dict: The results of the BUSCO search, containing information about the identified BUSCOs.
    """
    busco_results, busco_missing, stats, cfg = runbusco(
        query,
        buscodb,
        mode="proteins",
        cpus=cpus,
        logger=logger,
        verbosity=0,
    )
    return busco_results


def busco2tsv(results, buscodb, busco_results, annots):
    """
    Parse BUSCO proteome analysis results and construct functional annotations.

    This function processes the results of a BUSCO analysis by writing the raw results to a file,
    extracting database information, and constructing functional annotations. The annotations are
    written to a specified file in a tab-separated format.

    Parameters:
    - results (dict): The BUSCO analysis results, where each key is a BUSCO ID and the value is a dictionary
      containing details such as 'name', 'hit', 'bitscore', 'evalue', 'domains', 'length', and 'status'.
    - buscodb (str): The path to the BUSCO database directory, which contains links to additional information.
    - busco_results (str): The file path where the raw BUSCO results will be written in JSON format.
    - annots (str): The file path where the constructed functional annotations will be written.

    Returns:
    - dict: A dictionary containing the constructed functional annotations, where each key is a gene hit
      and the value is a dictionary with annotation details.
    """
    # function to parse busco proteome analysis
    # first write the raw data
    with open(busco_results, "w") as outfile:
        json.dump(results, outfile, indent=2)
    # get the DB info and load for constructing the functional annotation
    odb_version = os.path.basename(buscodb)
    links_file = None
    for f in os.listdir(buscodb):
        if f.startswith("links_to_ODB"):
            links_file = os.path.join(buscodb, f)
    busco_data = {}
    if links_file:
        with open(links_file, "r") as infile:
            for line in infile:
                line = line.rstrip("\r\n")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) >= 2:
                    busco_data[parts[0]] = {
                        "description": parts[1],
                        "url": parts[2] if len(parts) > 2 else "",
                    }
    # the results object is a dictionary like this:
    # 16968at33183 {'name': '16968at33183', 'hit': 'FUN2_002340-T1', 'bitscore': 148.97767639160156, 'evalue': 1.1007091320326609e-44, 'domains': [{'hmm_from': 2, 'hmm_to': 51, 'env_from': 2, 'env_to': 60, 'score': 70.0794906616211}, {'hmm_from': 46, 'hmm_to': 97, 'env_from': 54, 'env_to': 132, 'score': 82.8307876586914}], 'length': 133, 'status': 'complete'}
    # so now we want to construct the 3 column
    a = {}
    with open(annots, "w") as annot:
        for k, v in natsorted(
            results.items(), key=lambda x: (x[1]["hit"], -x[1]["bitscore"])
        ):
            base_id = re.sub(r"_\d+$", "", k)
            info = busco_data.get(base_id) or busco_data.get(v.get("name"))
            if info:
                defline = f"BUSCO:{base_id} [{odb_version}] {info['description']}"
            else:
                defline = f"BUSCO:{base_id} [{odb_version}]"
            if v["hit"] not in a:
                a = add2dict(a, v["hit"], "note", defline)
                annot.write(f"{v['hit']}\tnote\t{defline}\n")
    return a
