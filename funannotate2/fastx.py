import hashlib
import math
import os
import re
import tempfile
from collections import Counter

import pyfastx
from natsort import natsorted

_MASKED_RE = re.compile(r"[a-z]+")
_GAP_RE = re.compile(r"[Nn]+")
_IUPAC = {"A", "C", "G", "T", "R", "Y", "S", "W", "K", "M", "B", "D", "H", "V", "N"}


def _write_wrapped(outfile, seq, every=80):
    """Stream a sequence to outfile wrapped at `every` characters per line."""
    for i in range(0, len(seq), every):
        outfile.write(seq[i : i + every] + "\n")


def _calc_nl(sorted_lengths_desc, total_size, pct):
    """Compute (N<pct>, L<pct>) from lengths sorted in descending order."""
    if not sorted_lengths_desc or total_size <= 0:
        return 0, 0
    threshold = total_size * (pct / 100.0)
    cumsum = 0
    for idx, length in enumerate(sorted_lengths_desc, start=1):
        cumsum += length
        if cumsum >= threshold:
            return length, idx
    return sorted_lengths_desc[-1], len(sorted_lengths_desc)


def softmask_fasta(
    fasta_file,
    softmasked,
    repeat_start=0.005,
    repeat_end=0.05,
    decay=0.9,
    mask=None,
    threshold=0.5,
    protein=False,
    match_score=None,
    mismatch_cost=None,
):
    """
    Softmask a FASTA file by masking repeats based on specified parameters.

    This function reads a FASTA file, identifies repeat sequences using the specified parameters, and writes the softmasked sequences to an output file. The repeats are masked using a specified character or left unchanged if no mask is provided.

    Args:
        fasta_file (str): The input FASTA file to be softmasked.
        softmasked (str): The output file to write the softmasked sequences.
        repeat_start (float, optional): The start threshold for identifying repeats. Defaults to 0.005.
        repeat_end (float, optional): The end threshold for identifying repeats. Defaults to 0.05.
        decay (float, optional): The decay factor for repeat identification. Defaults to 0.9.
        mask (str, optional): The mask character to use. Defaults to None.
        threshold (float, optional): The threshold for masking repeats. Defaults to 0.5.
        protein (bool, optional): Flag indicating if protein sequences are used. Defaults to False.
        match_score (int, optional): The score for a match in the scoring matrix. Defaults to None.
        mismatch_cost (int, optional): The cost for a mismatch in the scoring matrix. Defaults to None.

    Returns:
        None
    """
    # pytantan is imported lazily: its compiled extension uses CPU-specific
    # SIMD that can SIGILL on hosts without AVX2 (notably Rosetta 2 on Apple
    # Silicon). Deferring the import keeps unrelated funannotate2 subcommands
    # usable when pytantan is broken or absent.
    try:
        from pytantan.lib import RepeatFinder, default_scoring_matrix
    except ImportError as e:
        raise RuntimeError(
            "pytantan is required for softmasking but could not be imported "
            "(it may be missing or built with incompatible SIMD flags). "
            "Install a working pytantan build, or pre-softmask the assembly "
            "with an external repeat masker before running funannotate2. "
            f"Underlying error: {e}"
        ) from e
    # set default scoring matrix
    matrix = default_scoring_matrix(protein, match_score, mismatch_cost)
    repeat_finder = RepeatFinder(
        matrix,
        repeat_start=repeat_start,
        repeat_end=repeat_end,
        decay=decay,
        protein=protein,
    )
    out_dir = os.path.dirname(os.path.abspath(softmasked)) or "."
    tmp_path = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", dir=out_dir, prefix=".softmask_", delete=False
        ) as outfile:
            tmp_path = outfile.name
            for title, seq in pyfastx.Fasta(
                fasta_file, build_index=False, full_name=True
            ):
                masked = repeat_finder.mask_repeats(
                    seq, threshold=threshold, mask=mask
                )
                outfile.write(f">{title}\n")
                _write_wrapped(outfile, masked)
        os.replace(tmp_path, softmasked)
        tmp_path = None
    finally:
        if tmp_path and os.path.exists(tmp_path):
            os.remove(tmp_path)


def countfasta(fasta_file):
    """
    Count the number of sequences in a FASTA file.

    This function reads a FASTA file using the `pyfastx` library and counts the total number of sequences present.

    Args:
        fasta_file (str): Path to the input FASTA file.

    Returns:
        int: Total number of sequences in the FASTA file.
    """
    if not os.path.isfile(fasta_file) or os.path.getsize(fasta_file) == 0:
        return 0
    count = 0
    for seq in pyfastx.Fasta(fasta_file, build_index=False):
        count += 1
    return count


def softwrap(string, every=80):
    """
    Wrap a string to a specified length by inserting newlines at every given interval.

    This function processes the input string and inserts newlines at specified intervals to ensure that each line does not exceed the given length.

    Args:
        string (str): The input string to be wrapped.
        every (int, optional): The maximum length of each line before inserting a newline. Defaults to 80.

    Returns:
        str: The wrapped string with newlines inserted at the specified interval.
    """
    lines = []
    for i in range(0, len(string), every):
        lines.append(string[i : i + every])
    return "\n".join(lines)


def fasta2dict(fasta_file):
    """
    Extract sequences from a FASTA file and store them in a dictionary.

    This function reads a FASTA file using the `pyfastx` library and creates a dictionary where each key is a sequence title and each value is the corresponding sequence.

    Args:
        fasta_file (str): The path to the FASTA file.

    Returns:
        dict: A dictionary where the keys are sequence titles and the values are sequences.
    """
    fa = {}
    for title, seq in pyfastx.Fasta(fasta_file, build_index=False):
        fa[title] = seq
    return fa


def mergefasta(fasta_files, outfile):
    """
    Merge and dereplicate a list of FASTA files.

    This function processes multiple FASTA files, removes duplicate sequences, and writes the unique sequences to an output file. It keeps track of the total number of sequences and the number of unique sequences.

    Args:
        fasta_files (list): List of input FASTA files to merge.
        outfile (str): Output file to write the merged FASTA sequences.

    Returns:
        tuple: A tuple containing the count of unique sequences and total sequences in the merged output.
    """
    # take a list of fasta files, dereplicate (case-insensitive by hash), merge
    seen = set()
    n = 0
    o = 0
    with open(outfile, "w") as output:
        for fa in fasta_files:
            for title, seq in pyfastx.Fasta(fa, build_index=False):
                n += 1
                digest = hashlib.blake2b(
                    seq.upper().encode("ascii", errors="ignore"), digest_size=16
                ).digest()
                if digest not in seen:
                    output.write(f">{title}\n")
                    _write_wrapped(output, seq)
                    seen.add(digest)
                    o += 1
    return o, n


def annotate_fasta(
    fasta_file, outfile, ids=None, annotation="[mcode=4] [location=mitochondrion]"
):
    """
    Annotate specific sequences in a FASTA file with custom information.

    This function opens a FASTA file, annotates sequences with custom information based on provided IDs,
    and writes the annotated sequences to an output file. It uses the `pyfastx` library for reading FASTA files
    and the `softwrap` function to format the sequences.

    Args:
        fasta_file (str): Path to the input FASTA file.
        outfile (str): Path to the output file where annotated sequences will be written.
        ids (list or set, optional): Sequence IDs to be annotated. Defaults to None.
        annotation (str, optional): Custom annotation to be added to the specified sequences. Defaults to "[mcode=4] [location=mitochondrion]".

    Returns:
        None
    """
    id_set = set(ids or ())
    with open(outfile, "w") as output:
        for title, seq in pyfastx.Fasta(fasta_file, build_index=False):
            if title in id_set:
                title = f"{title} {annotation}"
            output.write(f">{title}\n")
            _write_wrapped(output, seq)


def fasta2chunks(fasta_file, chunks, outputdir, prefix="prots_", suffix=".fa"):
    """
    Split a FASTA file into chunks and save each chunk as a separate file in the specified output directory.

    This function divides the input FASTA file into a specified number of chunks, writes each chunk to a separate file,
    and saves these files in the given output directory. It ensures that the output directory exists and streams
    with `pyfastx` without creating sidecar index files.

    Args:
        fasta_file (str): Path to the input FASTA file.
        chunks (int): Number of chunks to split the FASTA file into (must be >= 1).
        outputdir (str): Path to the output directory where the chunked files will be saved.
        prefix (str, optional): Prefix to be added to the names of the output files. Defaults to "prots_".
        suffix (str, optional): Suffix to be added to the names of the output files. Defaults to ".fa".

    Returns:
        list: A list of strings, each representing the path to a saved chunked file.
    """
    if chunks < 1:
        raise ValueError("chunks must be >= 1")
    os.makedirs(outputdir, exist_ok=True)
    total = countfasta(fasta_file)
    if total == 0:
        return []
    n_per_chunk = math.ceil(total / chunks)
    files = []
    current_chunk = 0
    current_fh = None
    try:
        for idx, (title, seq) in enumerate(
            pyfastx.Fasta(fasta_file, build_index=False, full_name=True)
        ):
            if idx % n_per_chunk == 0:
                if current_fh is not None:
                    current_fh.close()
                current_chunk += 1
                outname = os.path.join(outputdir, f"{prefix}{current_chunk}{suffix}")
                files.append(outname)
                current_fh = open(outname, "w")
            current_fh.write(f">{title}\n")
            _write_wrapped(current_fh, seq)
    finally:
        if current_fh is not None:
            current_fh.close()
    return files


def simplify_headers(inputfile, outputfile, base="contig_"):
    """
    Simplify the headers of contigs in the input FASTA file and write the simplified sequences to an output file.

    This function reads the input FASTA file, simplifies the headers by assigning new names based on the specified base and order, and writes the simplified sequences to the output file. It maintains the original order of contigs.

    Args:
        inputfile (str): Path to the input FASTA file.
        outputfile (str): Path to the output file where the simplified sequences will be written.
        base (str, optional): Base name for the simplified contigs. Defaults to "contig_".

    Returns:
        dict: A dictionary mapping the new simplified contig names to the original headers.
    """
    # will keep the same order of contigs, just simplify the headers
    names = {}
    with open(outputfile, "w") as outfile:
        for i, (title, seq) in enumerate(pyfastx.Fasta(inputfile, build_index=False)):
            names[f"{base}{i + 1}"] = title
            outfile.write(f">{base}{i + 1}\n{softwrap(seq)}\n")
    return names


def simplify_headers_drop(inputfile, keepfile, dropfile, base="contig_", drop=None):
    """
    Simplify headers of contigs in the input FASTA file while maintaining order.

    This function simplifies the headers of contigs in the input FASTA file by replacing them with a base string followed by a numerical index.
    Headers specified in the 'drop' list are written to the 'dropfile' with wrapped sequences, while the simplified headers and sequences are written to the 'keepfile'.

    Args:
        inputfile (str): Path to the input FASTA file.
        keepfile (str): Path to the output file to store simplified headers and sequences of contigs to be kept.
        dropfile (str): Path to the output file to store headers and sequences of contigs to be dropped.
        base (str, optional): Base string to be used for simplifying headers. Defaults to "contig_".
        drop (list or set, optional): Headers to be dropped. Defaults to None.

    Returns:
        dict: A dictionary mapping simplified headers to original headers.
    """
    drop_set = set(drop or ())
    names = {}
    with open(keepfile, "w") as outfile, open(dropfile, "w") as dropout:
        for i, (title, seq) in enumerate(
            pyfastx.Fasta(inputfile, build_index=False)
        ):
            if title in drop_set:
                dropout.write(f">{title}\n")
                _write_wrapped(dropout, seq)
            else:
                names[f"{base}{i + 1}"] = title
                outfile.write(f">{base}{i + 1}\n")
                _write_wrapped(outfile, seq)
    return names


def filter_contigs_by_length(inputfile, outputfile, min_length=10000, base="contig_"):
    """
    Filter contigs by minimum length and simplify headers.

    This function reads a FASTA file, filters contigs based on a minimum length threshold,
    and writes the filtered contigs to an output file with simplified headers. This is
    particularly useful for training ab initio gene predictors where short contigs
    are not informative and can hurt training quality.

    Args:
        inputfile (str): Path to the input FASTA file.
        outputfile (str): Path to the output file for filtered contigs.
        min_length (int, optional): Minimum contig length to keep. Defaults to 10000.
        base (str, optional): Base string for simplified headers. Defaults to "contig_".

    Returns:
        tuple: A tuple containing:
            - dict: Mapping of simplified headers to original headers for kept contigs.
            - int: Number of contigs kept.
            - int: Number of contigs filtered out.
            - int: Total length of kept contigs.
            - int: Total length of filtered contigs.
    """
    names = {}
    kept_count = 0
    filtered_count = 0
    kept_length = 0
    filtered_length = 0

    with open(outputfile, "w") as outfile:
        for title, seq in pyfastx.Fasta(inputfile, build_index=False):
            seq_length = len(seq)

            if seq_length >= min_length:
                # Keep this contig
                kept_count += 1
                kept_length += seq_length
                simplified_name = f"{base}{kept_count}"
                names[simplified_name] = title
                outfile.write(f">{simplified_name}\n{softwrap(seq)}\n")
            else:
                # Filter out this contig
                filtered_count += 1
                filtered_length += seq_length

    return names, kept_count, filtered_count, kept_length, filtered_length


def list2groups(L):
    """
    Identify groups of continuous numbers in a list.

    This function processes a list of numbers and identifies groups of consecutive numbers. It yields a tuple representing the start and end of each group.

    Args:
        L (list): A list of numbers.

    Yields:
        tuple: A tuple representing the start and end of each group of continuous numbers.
    """
    # via https://stackoverflow.com/questions/2154249/identify-groups-of-continuous-numbers-in-a-list
    if len(L) < 1:
        return
    first = last = L[0]
    for n in L[1:]:
        if n - 1 == last:  # Part of the group, bump the end
            last = n
        else:  # Not part of the group, yield current group and start a new
            yield first, last
            first = last = n
    yield first, last  # Yield the last group


def contig_analysis(title, seq):
    """
    Perform analysis on a DNA sequence to identify masked regions and gaps.

    Returns 0-based inclusive (start, end) intervals for softmasked (lowercase)
    regions and gaps (N/n) using compiled C-backed regex scanning.

    Args:
        title (str): The title of the DNA sequence.
        seq (str): The DNA sequence to analyze.

    Returns:
        tuple: A tuple containing:
            - str: The title of the sequence.
            - list: Grouped inclusive indices of masked regions.
            - list: Grouped inclusive indices of gaps.
    """
    mask_grouped = [(m.start(), m.end() - 1) for m in _MASKED_RE.finditer(seq)]
    gaps_grouped = [(m.start(), m.end() - 1) for m in _GAP_RE.finditer(seq)]
    return (title, mask_grouped, gaps_grouped)


def analyzeAssembly(
    input,
    masked_output,
    gaps_output,
    header_max=16,
    split=False,
    cpus=1,
):
    """
    Analyze the assembly of a genome to identify masked regions and gaps.

    Streams the FASTA without creating `.fxi` sidecar index files, so it is safe
    on read-only input directories and concurrent runs.

    Args:
        input (str): Path to the input genome assembly file.
        masked_output (str): Path to save the softmasked regions BED file.
        gaps_output (str): Path to save the assembly gaps BED file.
        header_max (int, optional): Maximum length of contig headers. Defaults to 16.
        split (bool or str, optional): Directory to split contigs into separate files. Defaults to False.
        cpus (int, optional): Retained for API compatibility. Defaults to 1.

    Returns:
        tuple: A tuple containing:
            - dict: Statistics including number of contigs, assembly size, softmasked percentage, gaps percentage, N50, N90, L50, L90, and average contig length.
            - list: Contig names with headers exceeding the maximum length.
            - list: Errors encountered during analysis.
            - list: Paths to split contig files if split is enabled.
    """
    bad_names = []
    split_contigs = []
    counts = Counter()
    lengths = []
    maskLen = 0
    gapLen = 0
    softmasked = {}
    asmgaps = {}

    if split:
        os.makedirs(split, exist_ok=True)

    if os.path.isfile(input) and os.path.getsize(input) > 0:
        for title, seq in pyfastx.Fasta(input, build_index=False):
            if len(title) > header_max:
                bad_names.append(title)
            seq_len = len(seq)
            lengths.append(seq_len)
            counts.update(seq.upper())
            _, masked, gaps = contig_analysis(title, seq)
            maskLen += sum(x[1] - x[0] + 1 for x in masked)
            gapLen += sum(y[1] - y[0] + 1 for y in gaps)
            softmasked[title] = masked
            asmgaps[title] = gaps
            if split:
                safe_name = os.path.basename(title).replace("/", "_")
                outname = os.path.join(split, f"{safe_name}.fasta")
                split_contigs.append(outname)
                with open(outname, "w") as outfile:
                    outfile.write(f">{title}\n")
                    _write_wrapped(outfile, seq)

    errors = [(base, num) for base, num in counts.items() if base not in _IUPAC]
    total_size = sum(lengths)
    n_contigs = len(lengths)
    percentMask = maskLen / float(total_size) if total_size else 0.0
    percentGaps = gapLen / float(total_size) if total_size else 0.0

    if masked_output:
        counter = 1
        with open(masked_output, "w") as outfile:
            for k, v in natsorted(list(softmasked.items())):
                for item in v:
                    if len(item) == 2:
                        # BED is 0-based half-open [start, end)
                        outfile.write(f"{k}\t{item[0]}\t{item[1] + 1}\tRepeat_{counter}\n")
                        counter += 1
    if gaps_output:
        counter2 = 1
        with open(gaps_output, "w") as gapout:
            for k, v in natsorted(list(asmgaps.items())):
                for item in v:
                    if len(item) == 2:
                        # BED is 0-based half-open [start, end)
                        gapout.write(
                            f"{k}\t{item[0]}\t{item[1] + 1}\tassembly-gap_{counter2}\n"
                        )
                        counter2 += 1

    sorted_desc = sorted(lengths, reverse=True)
    n50, l50 = _calc_nl(sorted_desc, total_size, 50)
    n90, l90 = _calc_nl(sorted_desc, total_size, 90)
    stats = {
        "n_contigs": n_contigs,
        "size": total_size,
        "softmasked": "{:.2%}".format(percentMask),
        "gaps": "{:.2%}".format(percentGaps),
        "n50": n50,
        "n90": n90,
        "l50": l50,
        "l90": l90,
        "avg_length": int(round(total_size / n_contigs)) if n_contigs else 0,
    }

    return stats, bad_names, errors, split_contigs


def analyzeAssemblySimple(input, header_max=16):
    """
    Analyze the assembly for basic statistics and quality control.

    Streams the FASTA without creating `.fxi` sidecar index files, so it is safe
    on read-only input directories and concurrent runs.

    Args:
        input (str): Path to the input assembly file.
        header_max (int, optional): Maximum length of contig headers. Defaults to 16.

    Returns:
        tuple: A tuple containing:
            - dict: Statistics including the number of contigs, total size, N50, N90, L50, L90, and average length.
            - list: Contig names exceeding the header length limit.
            - list: Base errors with counts.
    """
    bad_names = []
    counts = Counter()
    lengths = []

    if os.path.isfile(input) and os.path.getsize(input) > 0:
        for title, seq in pyfastx.Fasta(input, build_index=False):
            if len(title) > header_max:
                bad_names.append(title)
            lengths.append(len(seq))
            counts.update(seq.upper())

    errors = [(base, num) for base, num in counts.items() if base not in _IUPAC]
    total_size = sum(lengths)
    n_contigs = len(lengths)
    sorted_desc = sorted(lengths, reverse=True)
    n50, l50 = _calc_nl(sorted_desc, total_size, 50)
    n90, l90 = _calc_nl(sorted_desc, total_size, 90)
    stats = {
        "n_contigs": n_contigs,
        "size": total_size,
        "n50": n50,
        "n90": n90,
        "l50": l50,
        "l90": l90,
        "avg_length": int(round(total_size / n_contigs)) if n_contigs else 0,
    }

    return stats, bad_names, errors
