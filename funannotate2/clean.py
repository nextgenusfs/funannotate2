import logging
import os
import shutil
import sys
from tempfile import NamedTemporaryFile as NTF

import mappy as mp

from .fastx import softwrap
from .log import finishLogging, startLogging, system_info
from .utilities import create_tmpdir, merge_coordinates, runThreadJob


def is_duplicated(data, index, tmpdir, min_pident, min_cov, aligner=None, rank=None):
    """
    Check if the sequence at the given index is duplicated in larger contigs.

    Args:
        data (list): List of dictionaries containing sequence information.
        index (int): Index of the sequence to check for duplication.
        tmpdir (str): Temporary directory path for storing intermediate files.
        min_pident (float): Minimum percentage identity for a match to be considered duplicated.
        min_cov (float): Minimum query coverage percentage for a match to be considered duplicated.
        aligner (mp.Aligner, optional): Shared minimap2 aligner index over all contigs.
        rank (dict, optional): Mapping of contig header -> index in `data` (used with shared aligner).

    Returns:
        tuple: A tuple containing the header of the sequence, duplication status, percentage identity,
               coverage percentage, and length of the sequence.
    """
    result = False
    best_pident = 0.0
    best_cov = 0.0
    qlen = data[index]["length"]
    if qlen <= 0:
        return (data[index]["header"], False, 0.0, 0.0, qlen)

    def _eval_hits(hit_iter):
        nonlocal result, best_pident, best_cov
        intervals_by_ctg = {}
        for hit in hit_iter:
            if aligner is not None and rank is not None:
                if rank.get(hit.ctg, -1) <= index:
                    continue
            if not hit.blen:
                continue
            hit_pident = (float(hit.mlen) / float(hit.blen)) * 100.0
            hit_cov = (float(hit.q_en - hit.q_st) / float(qlen)) * 100.0
            if hit_cov > best_cov or (hit_cov == best_cov and hit_pident > best_pident):
                best_cov = hit_cov
                best_pident = hit_pident
            if hit_pident >= min_pident and hit_cov >= min_cov:
                result = True
                best_pident = hit_pident
                best_cov = hit_cov
                return
            if hit_pident >= min_pident:
                intervals_by_ctg.setdefault(hit.ctg, []).append((hit.q_st, hit.q_en))

        for intervals in intervals_by_ctg.values():
            merged = merge_coordinates(intervals)
            merged_len = sum(end - start for start, end in merged)
            merged_cov = (float(merged_len) / float(qlen)) * 100.0
            if merged_cov >= min_cov:
                result = True
                best_cov = max(best_cov, merged_cov)
                return

    if aligner is not None:
        buf = mp.ThreadBuffer() if hasattr(mp, "ThreadBuffer") else None
        hits = (
            aligner.map(data[index]["sequence"], buf=buf)
            if buf is not None
            else aligner.map(data[index]["sequence"])
        )
        _eval_hits(hits)
    else:
        if index + 1 >= len(data):
            return (data[index]["header"], False, 0.0, 0.0, qlen)
        reftmp = None
        try:
            with NTF(mode="w", suffix=".fa", prefix="ref_", dir=tmpdir, delete=False) as ref_fa:
                reftmp = ref_fa.name
                for r in data[index + 1 :]:
                    ref_fa.write(">{}\n{}\n".format(r["header"], r["sequence"]))
            a = mp.Aligner(reftmp, preset="asm5")
            _eval_hits(a.map(data[index]["sequence"]))
        finally:
            if reftmp and os.path.exists(reftmp):
                os.remove(reftmp)

    return (data[index]["header"], result, best_pident, best_cov, qlen)


def load_genome(fafile):
    """
    Parse the genome from the specified FASTA file and calculate the N50 value.

    Args:
        fafile (str): Path to the input FASTA file.

    Returns:
        tuple: A tuple containing a list of dictionaries with headers, lengths, sequences, and statuses sorted by length,
               and the N50 value calculated based on the genome lengths.
    """
    # parse genome, sort by shortest to longest length
    data = []
    for r in mp.fastx_read(fafile, read_comment=False):
        data.append({"header": r[0], "length": len(r[1]), "sequence": r[1], "status": None})
    sortdata = sorted(data, key=lambda x: x["length"])
    lengths = [x["length"] for x in sortdata]

    # Handle empty or zero-length genomes
    if not lengths:
        return sortdata, 0

    total_len = sum(lengths)
    if total_len == 0:
        return sortdata, 0

    half = total_len / 2.0
    cumsum = 0
    N50 = 0
    for x in reversed(lengths):
        cumsum += x
        if cumsum >= half:
            N50 = x
            break

    return sortdata, N50


def clean(args):
    """
    Process the input arguments, load the genome from a FASTA file, filter contigs based on length,
    check for duplication, rename contigs if specified, and write the filtered contigs to an output file.

    Args:
        args (argparse.Namespace): The parsed command-line arguments.

    Returns:
        None
    """
    logger = startLogging(logfile=args.logfile)
    if getattr(args, "debug", False):
        for handler in getattr(logger, "handlers", []):
            if isinstance(handler, logging.StreamHandler) and not isinstance(
                handler, logging.FileHandler
            ):
                handler.setLevel(logging.DEBUG)
    log = logger.info
    system_info(log)

    # create a unique tmpdir inside user-supplied parent (never delete user's directory)
    tmpdir = create_tmpdir(args.tmpdir, base="clean")
    try:
        # load genome and sort by length
        genome, n50 = load_genome(args.fasta)

        # filter to minimum length
        genome_ms = [x for x in genome if x["length"] >= args.minlen]
        log(
            "Loaded {} contigs; {} are larger than {}; N50 is {} bp".format(
                len(genome), len(genome_ms), args.minlen, n50
            )
        )

        # Check if we have any contigs that meet the minimum length requirement
        if not genome_ms:
            log(
                "No contigs found that meet the minimum length requirement of {} bp".format(
                    args.minlen
                )
            )
            with open(args.out, "w"):
                pass
            log("Wrote 0 contigs to {}".format(args.out))
            return

        if len(genome_ms) <= 1:
            max_idx = 0
        elif args.exhaustive:
            max_idx = len(genome_ms) - 1
        else:
            max_idx = len(genome_ms) - 1
            for i, x in enumerate(genome_ms):
                if x["length"] > n50:
                    max_idx = min(i, len(genome_ms) - 1)
                    break

        duplicated = set()
        if max_idx > 0:
            log(
                "Checking {} contigs for duplication [minlen={} maxlen={}]".format(
                    max_idx, genome_ms[0]["length"], genome_ms[max_idx - 1]["length"]
                )
            )
            ref_all = os.path.join(tmpdir, "ref_all.fa")
            with open(ref_all, "w") as ref_fa:
                for r in genome_ms:
                    ref_fa.write(">{}\n{}\n".format(r["header"], r["sequence"]))
            aligner = mp.Aligner(ref_all, preset="asm5")
            rank = {r["header"]: idx for idx, r in enumerate(genome_ms)}

            job_arguments = [
                [genome_ms, x, tmpdir, args.pident, args.cov, aligner, rank]
                for x in range(0, max_idx)
            ]
            results = runThreadJob(
                is_duplicated, job_arguments, cpus=args.cpus, progress=False
            )

            for r in results:
                contig, duplic, pident, cov, clen = r.result()
                if duplic:
                    log(
                        "{} is duplicated; pident={} coverage={} length={}".format(
                            contig, pident, cov, clen
                        )
                    )
                    duplicated.add(contig)

        if not duplicated:
            log("0 Duplicated contigs found")

        if args.rename:
            log(
                'Renaming contigs using "{}" basename and auto-increment from largest to smallest'.format(
                    args.rename
                )
            )

        good_count = 0
        with open(args.out, "w") as outfile:
            for r in reversed(genome_ms):
                if r["header"] not in duplicated:
                    good_count += 1
                    if args.rename:
                        title = "{}{}".format(args.rename, good_count)
                    else:
                        title = r["header"]
                    outfile.write(">{}\n{}\n".format(title, softwrap(r["sequence"])))
        log("Wrote {} contigs to {}".format(good_count, args.out))
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
        finishLogging(log, vars(sys.modules[__name__])["__name__"])
