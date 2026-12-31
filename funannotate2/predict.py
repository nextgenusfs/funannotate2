import gzip
import json
import os
import shutil
import sys
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor

import pyfastx
from buscolite.busco import runbusco
from gfftk.consensus import generate_consensus
from gfftk.convert import _dict2proteins, _dict2transcripts, gff2tbl, tbl2gbff
from gfftk.gff import dict2gff3, gff2dict
from gfftk.stats import annotation_stats
from gfftk.utils import check_file_type
from natsort import natsorted

from .abinitio import (
    collect_genemark_intron_hints_from_alignments,
    evidence2hints,
    gff3_models_to_hints,
    run_augustus,
    run_genemark,
    run_glimmerhmm,
    run_snap,
    run_trnascan,
)
from .align import align_mito, align_proteins, align_transcripts
from .config import env
from .database import fetch_pretrained_species
from .fastx import (
    analyzeAssembly,
    annotate_fasta,
    mergefasta,
    simplify_headers_drop,
    softmask_fasta,
)
from .log import finishLogging, startLogging, system_info
from .utilities import (
    busco_lineage_from_taxonomy,
    checkfile,
    consensus_needs_rebuild,
    create_directories,
    create_tmpdir,
    denovo_predictions_needs_rebuild,
    ensure_busco_lineage,
    file_sha256,
    filter_and_write_gff3,
    find_files,
    lookup_taxonomy,
    naming_slug,
    remove_files,
    runProcessJob,
    utr_refinement_needs_rebuild,
    which_path,
    write_consensus_weights,
    write_denovo_predictions_record,
    write_utr_refinement_record,
)


def _split_fasta_to_dir(fasta_path, out_dir):
    """Split a FASTA file into per-contig files inside out_dir (no .fxi created)."""
    os.makedirs(out_dir, exist_ok=True)
    split_contigs = []
    for title, seq in pyfastx.Fasta(fasta_path, build_index=False):
        safe_name = os.path.basename(title).replace("/", "_")
        outname = os.path.join(out_dir, f"{safe_name}.fasta")
        with open(outname, "w") as outfile:
            outfile.write(f">{title}\n")
            for i in range(0, len(seq), 80):
                outfile.write(seq[i : i + 80] + "\n")
        split_contigs.append(outname)
    return split_contigs


def _write_sorted_hints(contigs, tmp_dir, suffix, output_path, logger, label="Hints"):
    """Concatenate per-contig hint files sorted by (contig, start) into output_path."""
    all_hints = []
    for contig in contigs:
        contig_name = os.path.basename(contig)
        hint_path = os.path.join(tmp_dir, f"{contig_name}{suffix}")
        if os.path.isfile(hint_path):
            with open(hint_path, "r") as infile:
                for line in infile:
                    if not line.startswith("#"):
                        all_hints.append(line.rstrip("\r\n"))

    def _sort_key(line):
        parts = line.split("\t")
        if len(parts) >= 4:
            try:
                start = int(parts[3])
            except ValueError:
                start = 0
            return (parts[0], start)
        return (line, 0)

    all_hints.sort(key=_sort_key)
    with open(output_path, "w") as outfile:
        for hint in all_hints:
            outfile.write(hint + "\n")
    logger.info(f"{label} saved to: {output_path}")


VALID_SHORT_READ_LIBRARIES = {"RF", "FR", "UU", "F", "R", "U"}
VALID_LONG_READ_LIBRARIES = {"auto", "F", "R", "U"}
RNASEQ_DENOVO_SOURCES = {"annorefine-rnaseq", "annorefine-ont"}


def _get_opt_str(args, attr, default=None):
    """Return a non-empty string attribute from argparse Namespace, ignoring MagicMock defaults."""
    val = getattr(args, attr, default)
    return val if isinstance(val, str) and val else default


def run_annorefine_denovo(
    fasta_file,
    bam_file,
    output_gff,
    record_file,
    contig_map,
    library_type,
    long_reads,
    source_name,
    min_protein_length,
    max_protein_length,
    cpus,
    logger,
):
    """Run annorefine.denovo() with caching and protein-length/source filtering.

    Returns:
        tuple[str | None, int]: (output_gff path or None if unavailable/empty, kept gene count).
    """
    rebuild, reason = denovo_predictions_needs_rebuild(
        output_gff,
        record_file,
        fasta_file,
        bam_file,
        library_type,
        long_reads=long_reads,
        min_protein_length=min_protein_length,
        max_protein_length=max_protein_length,
    )
    if not rebuild:
        logger.info(
            f"Existing {source_name} de novo predictions found with matching inputs, will re-use and continue"
        )
        kept = 0
        with open(output_gff, "r") as fh:
            for line in fh:
                if not line.startswith("#"):
                    cols = line.split("\t")
                    if len(cols) >= 3 and cols[2] == "gene":
                        kept += 1
        return output_gff, kept

    if checkfile(output_gff):
        logger.info(f"Re-running {source_name} de novo predictions: {reason}")
    remove_files([output_gff, record_file])

    try:
        import annorefine
    except ImportError:
        logger.warning(
            f"annorefine module not found, skipping {source_name} de novo gene prediction"
        )
        return None, 0

    if not hasattr(annorefine, "denovo"):
        logger.warning(
            f"Installed annorefine does not provide denovo(); upgrade annorefine to enable {source_name} gene prediction"
        )
        return None, 0

    raw_tmp = f"{output_gff}.raw.tmp"
    mode_label = "long-read (ONT)" if long_reads else "short-read"
    logger.info(
        f"Running annorefine denovo in {mode_label} mode [source={source_name}, library={library_type}]"
    )
    try:
        result = annorefine.denovo(
            fasta_file=fasta_file,
            bam_file=bam_file,
            output_file=raw_tmp,
            library_type=library_type,
            long_reads=long_reads,
            contig_map=contig_map,
            threads=cpus,
        )
        if not checkfile(raw_tmp):
            logger.warning(
                f"annorefine denovo produced no output for {source_name}; skipping"
            )
            return None, 0

        stats = filter_and_write_gff3(
            raw_tmp,
            output_gff,
            min_protein_length=min_protein_length,
            max_protein_length=max_protein_length,
            source=source_name,
        )
        kept = stats["kept"]
        if kept > 0:
            write_denovo_predictions_record(
                record_file,
                fasta_file,
                bam_file,
                library_type,
                long_reads=long_reads,
                min_protein_length=min_protein_length,
                max_protein_length=max_protein_length,
            )
            multi = result.get("multi_exon_genes", "?") if isinstance(result, dict) else "?"
            single = result.get("single_exon_genes", "?") if isinstance(result, dict) else "?"
            logger.info(
                f"{source_name} predictions filtered: {kept} kept, {stats['filtered']} filtered "
                f"(raw multi-exon={multi}, single-exon={single}; protein length {min_protein_length}-{max_protein_length} aa)"
            )
            return output_gff, kept

        remove_files([output_gff, record_file])
        logger.warning(
            f"{source_name} produced 0 gene models passing protein length filter "
            f"({min_protein_length}-{max_protein_length} aa)"
        )
        return None, 0
    except Exception as e:
        logger.error(f"Error running annorefine denovo ({source_name}): {e}")
        remove_files([output_gff, record_file])
        return None, 0
    finally:
        if os.path.exists(raw_tmp):
            os.remove(raw_tmp)


def predict(args):
    """
    Predict gene annotations based on the provided input directory and parameters.

    This function parses the inputs, including parameter files and FASTA files, to predict
    gene annotations. It extracts species information from the parameters file and sets the
    output directory accordingly. The function performs various checks and processes, such as
    loading genome data, aligning transcripts and proteins, running ab initio predictions,
    calculating weights, and generating consensus predictions.

    Parameters:
    - args (argparse.Namespace): Parsed command-line arguments.

    Returns:
    - None
    """
    # parse the inputs, need to do this here
    params = None
    if args.input_dir:  # then can parse some stuff
        train_results_dir = os.path.join(args.input_dir, "train_results")
        if os.path.isdir(train_results_dir):
            if not args.params:
                param_files = find_files(train_results_dir, ".params.json")
                if len(param_files) == 1:
                    args.params = os.path.abspath(param_files[0])
                    with open(args.params, "r") as infile:
                        params = json.load(infile)
                else:
                    sys.stderr.write(
                        f"WARNING: unable to find params file in {train_results_dir}\n{os.listdir(train_results_dir)}\n"
                    )
            if not args.fasta:
                fasta_files = find_files(
                    train_results_dir,
                    (".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz"),
                )
                if len(fasta_files) == 1:
                    args.fasta = os.path.abspath(fasta_files[0])
        else:
            sys.stderr.write(
                f"WARNING: train_results directory not found in {args.input_dir}\n"
            )
        if not args.out:
            args.out = args.input_dir

    # check if pre-trained is passed, if so then overwrite any auto globbed data
    if args.params:
        if os.path.isfile(args.params):
            with open(args.params, "r") as infile:
                params = json.load(infile)
        else:
            all_pretrained = fetch_pretrained_species()
            if args.params not in all_pretrained:
                sys.stderr.write(
                    "ERROR: --params/--pretrained species is not in the database. To see valid species: funannotate2 species\n"
                )
                raise SystemExit(1)
            else:
                params = all_pretrained.get(args.params)

    # Now that params is resolved (from --input-dir or --params), backfill --species
    if not args.species and isinstance(params, dict):
        args.species = params.get("species")

    # now check arguments
    if not args.out:
        sys.stderr.write(
            "ERROR: -o,--out parameter is missing, exiting. To see arguments: funannotate2 predict --help\n"
        )
        raise SystemExit(1)
    if not args.fasta:
        sys.stderr.write(
            "ERROR: -f,--fasta parameter is missing, exiting. To see arguments: funannotate2 predict --help\n"
        )
        raise SystemExit(1)
    if not args.species:
        sys.stderr.write(
            "ERROR: -s,--species parameter is missing, exiting. To see arguments: funannotate2 predict --help\n"
        )
        raise SystemExit(1)
    if not args.params:
        if params is None:
            sys.stderr.write(
                "ERROR: -p,--params parameter is missing, exiting. To see arguments: funannotate2 predict --help\n"
            )
        raise SystemExit(1)

    # Validate short-read and long-read BAM arguments
    bam = _get_opt_str(args, "bam")
    bam_library = _get_opt_str(args, "bam_library")
    if bam:
        if not bam_library or bam_library not in VALID_SHORT_READ_LIBRARIES:
            sys.stderr.write(
                "ERROR: --bam-library is required when --bam is provided. "
                "Valid options: RF, FR, UU, F, R, U\n"
            )
            raise SystemExit(1)
        if not os.path.isfile(bam):
            sys.stderr.write(f"ERROR: BAM file not found: {bam}\n")
            raise SystemExit(1)

    long_reads_bam = _get_opt_str(args, "long_reads_bam")
    long_reads_library = _get_opt_str(args, "long_reads_library", default="auto")
    if long_reads_bam:
        if long_reads_library not in VALID_LONG_READ_LIBRARIES:
            sys.stderr.write(
                "ERROR: Invalid --long-reads-library value. Valid options: auto, F, R, U\n"
            )
            raise SystemExit(1)
        if not os.path.isfile(long_reads_bam):
            sys.stderr.write(
                f"ERROR: Long-read BAM file not found: {long_reads_bam}\n"
            )
            raise SystemExit(1)

    # create output directories
    misc_dir, res_dir, log_dir = create_directories(args.out, base="predict")

    # start logger
    logger = startLogging(logfile=os.path.join(log_dir, "funannotate-predict.log"))
    log = logger.info
    system_info(log)

    # output parsed options
    if args.input_dir:  # alert user to parsed input data
        logger.info(
            f'Parsed data from --input-dir {args.input_dir}\n  --fasta {args.fasta}\n  --species "{args.species}"\n  --params {args.params}\n  --out {args.out}'
        )

    # Handle skipped predictors
    if hasattr(args, "skip_predictors") and args.skip_predictors:
        skipped_predictors = []
        for predictor in args.skip_predictors:
            if predictor in params["abinitio"]:
                del params["abinitio"][predictor]
                skipped_predictors.append(predictor)

        if skipped_predictors:
            logger.info(
                f"Skipping ab initio predictors: {', '.join(skipped_predictors)}"
            )
    else:
        logger.info(
            f"Loaded training params for {params['name']}: {list(params['abinitio'].keys())}"
        )

    # Warn and drop genemark if gmhmme3 binary is unavailable
    if "genemark" in params["abinitio"] and not which_path("gmhmme3"):
        logger.warning(
            "GeneMark model is present in params, but gmhmme3 was not found in PATH; skipping genemark."
        )
        del params["abinitio"]["genemark"]

    remaining_predictors = list(params["abinitio"].keys())
    if not remaining_predictors:
        logger.critical(
            "All ab initio predictors have been skipped or are unavailable. At least one predictor is required."
        )
        raise SystemExit(1)
    if hasattr(args, "skip_predictors") and args.skip_predictors:
        logger.info(f"Using ab initio predictors: {', '.join(remaining_predictors)}")

    # create a tmpdir for intermediate files (cleaned up in finally below)
    tmp_dir = create_tmpdir(args.tmpdir, base="predict")
    logger.info(f"temporary files located in: {tmp_dir}")
    try:
        return _run_predict_body(args, params, logger, log, misc_dir, res_dir, log_dir, tmp_dir)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)
        finishLogging(log, vars(sys.modules[__name__])["__name__"])


def _run_predict_body(args, params, logger, log, misc_dir, res_dir, log_dir, tmp_dir):

    # load genome and do some QC checks
    logger.info(
        "Loading genome assembly, running QC checks, searching for mitochondrial contigs, calculating softmasked regions and assembly gaps"
    )
    mito_contigs, _ = align_mito(args.fasta, cpus=args.cpus)
    if mito_contigs is None:
        logger.warning(
            "Mitochondrial refseq database is not installed, unable to filter contigs"
        )
        mito_contigs = {}
    if mito_contigs:
        logger.info(
            f"Separating {len(mito_contigs)} mitochondrial contig(s) from the nuclear genome, will recombine at the end of predict\n{mito_contigs}"
        )
    GenomeFasta = os.path.join(misc_dir, "genome.fasta")
    GenomeMito = os.path.join(misc_dir, "genome.mito.fasta")
    contig_name_map = simplify_headers_drop(
        args.fasta, GenomeFasta, GenomeMito, drop=list(mito_contigs.keys())
    )
    # Build the BAM->simplified contig map for annorefine.bam2hints. The BAM
    # file references the user's original contig names, but everything
    # downstream (per-contig FASTAs, hints files) uses the simplified names
    # produced by simplify_headers_drop, so we need {original: simplified}.
    # contig_name_map is {simplified: original}, so invert it here.
    inv_contig_map = {value: key for key, value in contig_name_map.items()}
    maskedRegions = os.path.join(misc_dir, "softmasked-regions.bed")
    asmGaps = os.path.join(misc_dir, "assembly-gaps.bed")
    stats, bad_names, nuc_errors, contigs = analyzeAssembly(
        GenomeFasta,
        maskedRegions,
        asmGaps,
        header_max=args.header_length,
        split=False,
        cpus=args.cpus,
    )
    # Validate original headers (not only simplified contig_N names)
    bad_orig_names = [
        orig for orig in contig_name_map.values() if len(orig) > args.header_length
    ] + [m for m in mito_contigs.keys() if len(m) > args.header_length]
    all_bad_names = bad_orig_names if bad_orig_names else bad_names
    if len(all_bad_names) > 0:
        bad_string = ", ".join(all_bad_names)
        logger.critical(
            f"{len(all_bad_names)} contigs have headers that are longer than maximum of {args.header_length} characters\n{bad_string}"
        )
        raise SystemExit(1)
    if len(nuc_errors) > 0:
        bad_string = ", ".join(f"{x[0]}: {x[1]}" for x in nuc_errors)
        logger.critical(
            f"{len(nuc_errors)} contigs contain non-IUPAC characters\n{bad_string}"
        )
        raise SystemExit(1)
    if stats["n_contigs"] == 0:
        logger.critical("No nuclear contigs remaining in assembly after filtering")
        raise SystemExit(1)

    # if no softmasking done, interject and do it with pytantan
    if float(stats["softmasked"].strip("%")) == 0:
        logger.warning(
            "Genome assembly is not softmasked, running pytantan to quickly softmask repeats"
        )
        orig_backup = GenomeFasta + ".original"
        os.rename(GenomeFasta, orig_backup)
        try:
            softmask_fasta(orig_backup, GenomeFasta)
        except (RuntimeError, ImportError) as e:
            os.rename(orig_backup, GenomeFasta)
            logger.critical(
                f"Softmasking with pytantan failed: {e}\n"
                "Pre-softmask the assembly with an external repeat masker "
                "(e.g. tantan, RepeatMasker, or red) and rerun."
            )
            raise SystemExit(1)
        if os.path.exists(orig_backup):
            os.remove(orig_backup)
        stats, bad_names, nuc_errors, contigs = analyzeAssembly(
            GenomeFasta,
            maskedRegions,
            asmGaps,
            header_max=args.header_length,
            split=False,
            cpus=args.cpus,
        )

    logger.info(f"Genome stats:\n{json.dumps(stats, indent=2)}")

    # align transcripts if passed
    TranAlign = os.path.join(misc_dir, "transcript-alignments.gff3")
    TranGenes = os.path.join(misc_dir, "predictions.gapmm2-gene.gff3")
    Transcripts = os.path.join(misc_dir, "transcripts.to.align.fasta")
    if args.transcripts:
        prev_tran_sha = file_sha256(Transcripts) if checkfile(Transcripts) else None
        n_transcripts, tot_transcripts = mergefasta(args.transcripts, Transcripts)
        logger.info(
            f"Parsed {n_transcripts} [out of {tot_transcripts}] transcripts to align for evidence, derived from:\n"
            + "\n".join(args.transcripts)
        )
        if prev_tran_sha is not None and prev_tran_sha != file_sha256(Transcripts):
            logger.info(
                "Transcript evidence changed, removing stale transcript alignments"
            )
            remove_files([TranAlign, TranGenes])
    if checkfile(Transcripts) and not checkfile(TranAlign):
        align_transcripts(
            GenomeFasta,
            Transcripts,
            TranAlign,
            TranGenes,
            cpus=args.cpus,
            max_intron=args.max_intron,
            log=logger,
            tmpdir=tmp_dir,
        )
    elif checkfile(TranAlign) and checkfile(TranGenes):
        log("Existing transcript alignments found, will re-use and continue")

    # align proteins if passed
    ProtAlign = os.path.join(misc_dir, "protein-alignments.gff3")
    ProtGenes = os.path.join(misc_dir, "predictions.miniprot-gene.gff3")
    Proteins = os.path.join(misc_dir, "proteins.to.align.fasta")
    # use funannotate db as default else add to
    db_dir = os.environ.get("FUNANNOTATE2_DB") or env.get("FUNANNOTATE2_DB")
    uniprot_db = (
        os.path.abspath(os.path.join(db_dir, "uniprot_sprot.fasta"))
        if isinstance(db_dir, str) and db_dir
        else None
    )
    # get full paths to inputs
    if args.proteins:
        args.proteins = [os.path.abspath(x) for x in args.proteins]
    else:
        args.proteins = []
    if uniprot_db and checkfile(uniprot_db) and uniprot_db not in args.proteins:
        args.proteins.append(uniprot_db)
    # merge and dereplicate
    prev_prot_sha = file_sha256(Proteins) if checkfile(Proteins) else None
    n_prots, tot_prots = mergefasta(args.proteins, Proteins)
    logger.info(
        f"Parsed {n_prots} [out of {tot_prots}] proteins to align for evidence, derived from:\n"
        + "\n".join(args.proteins)
    )
    if prev_prot_sha is not None and prev_prot_sha != file_sha256(Proteins):
        logger.info("Protein evidence changed, removing stale protein alignments")
        remove_files([ProtAlign, ProtGenes])
    if checkfile(Proteins) and not checkfile(ProtAlign):
        align_proteins(
            GenomeFasta,
            Proteins,
            ProtAlign,
            ProtGenes,
            cpus=args.cpus,
            max_intron=args.max_intron,
            log=logger,
            tmpdir=tmp_dir,
        )
    elif checkfile(ProtAlign) and checkfile(ProtGenes):
        log("Existing protein alignments found, will re-use and continue")

    # if external predictions passed, process them here
    external_abinitio = []
    external_counts = {}
    if args.external:
        for ext in args.external:
            if checkfile(ext):
                models, sources = sanitize_external(ext, args.fasta, contig_name_map)
                if not models or not sources:
                    logger.warning(
                        f"No valid gene models mapped from external file {ext}, skipping."
                    )
                    continue
                source = sorted(sources)[0].lower()
                if source in params["abinitio"].keys():
                    source = f"{source}-ext"
                extPred = os.path.join(misc_dir, f"predictions.{source}.gff3")
                dict2gff3(models, output=extPred, source=source, debug=False)
                logger.info(
                    f"Parsed {len(models)} external gene models [source={source}] from {ext}"
                )
                external_abinitio.append(extPred)
                external_counts[source] = len(models)
            else:
                logger.error(f"ERROR: -e {ext} is not a valid file, skipping.")

    # Run annorefine de novo gene prediction for explicit short-read and/or long-read BAMs
    bam = _get_opt_str(args, "bam")
    bam_library = _get_opt_str(args, "bam_library")
    long_reads_bam = _get_opt_str(args, "long_reads_bam")
    long_reads_library = _get_opt_str(args, "long_reads_library", default="auto")

    denovo_preds = []
    denovo_counts = {}
    ont_denovo_gff = None
    if bam and bam_library:
        rnaseq_gff, rnaseq_count = run_annorefine_denovo(
            fasta_file=GenomeFasta,
            bam_file=bam,
            output_gff=os.path.join(misc_dir, "predictions.annorefine-rnaseq.gff3"),
            record_file=os.path.join(misc_dir, "predictions.annorefine-rnaseq.json"),
            contig_map=contig_name_map,
            library_type=bam_library,
            long_reads=False,
            source_name="annorefine-rnaseq",
            min_protein_length=args.min_protein_length,
            max_protein_length=args.max_protein_length,
            cpus=args.cpus,
            logger=logger,
        )
        if rnaseq_gff:
            denovo_preds.append(rnaseq_gff)
            denovo_counts["annorefine-rnaseq"] = rnaseq_count

    if long_reads_bam:
        ont_gff, ont_count = run_annorefine_denovo(
            fasta_file=GenomeFasta,
            bam_file=long_reads_bam,
            output_gff=os.path.join(misc_dir, "predictions.annorefine-ont.gff3"),
            record_file=os.path.join(misc_dir, "predictions.annorefine-ont.json"),
            contig_map=contig_name_map,
            library_type=long_reads_library,
            long_reads=True,
            source_name="annorefine-ont",
            min_protein_length=args.min_protein_length,
            max_protein_length=args.max_protein_length,
            cpus=args.cpus,
            logger=logger,
        )
        if ont_gff:
            ont_denovo_gff = ont_gff
            denovo_preds.append(ont_gff)
            denovo_counts["annorefine-ont"] = ont_count

    # lets see if already run, get list of expected output files
    Consensus = os.path.join(misc_dir, "consensus.predictions.gff3")
    ab_files_missing = []
    for ab in list(params["abinitio"].keys()):
        if not checkfile(os.path.join(misc_dir, f"predictions.{ab}.gff3")):
            ab_files_missing.append(ab)

    if len(ab_files_missing) > 0:  # all or nothing for now
        # Split contigs only when ab initio prediction actually needs to run
        contigs = _split_fasta_to_dir(GenomeFasta, tmp_dir)

        # Collect per-contig RNA-seq hint files from short-read bam2hints and/or ONT denovo models
        rna_hints_by_contig = {}
        if bam and bam_library:
            bam_hints_files = {}
            bam_stats = {
                "total_hints": 0,
                "contigs_with_hints": 0,
                "contigs_without_hints": 0,
            }
            logger.info(
                f"Generating hints from BAM file using annorefine (library type: {bam_library})"
            )
            try:
                import annorefine

                def _run_bam_contig(contig_path):
                    c_name = os.path.basename(contig_path)
                    c_stem = c_name[:-6] if c_name.endswith(".fasta") else os.path.splitext(c_name)[0]
                    orig_name = contig_name_map.get(c_stem)
                    out_file = os.path.join(tmp_dir, f"{c_name}.bam_hints.gff")
                    annorefine.bam2hints(
                        bam_file=bam,
                        output_file=out_file,
                        library_type=bam_library,
                        contig=orig_name,
                        contig_map=inv_contig_map,
                        min_intron_len=args.min_intron,
                        max_intron_len=args.max_intron,
                        min_mapping_quality=20,
                        filter_multimappers=True,
                        threads=1,
                    )
                    if os.path.isfile(out_file) and os.path.getsize(out_file) > 0:
                        with open(out_file, "r") as f:
                            count = sum(1 for line in f if not line.startswith("#"))
                        return c_name, out_file, count
                    return c_name, None, 0

                if args.cpus > 1 and len(contigs) > 1:
                    with ThreadPoolExecutor(max_workers=max(1, args.cpus)) as ex:
                        bam_results = list(ex.map(_run_bam_contig, contigs))
                else:
                    bam_results = [_run_bam_contig(c) for c in contigs]

                for c_name, out_file, hint_count in bam_results:
                    if out_file is not None:
                        bam_hints_files[c_name] = out_file
                        rna_hints_by_contig.setdefault(c_name, []).append(out_file)
                        bam_stats["total_hints"] += hint_count
                        bam_stats["contigs_with_hints"] += 1
                    else:
                        bam_stats["contigs_without_hints"] += 1

                # Log summary statistics
                if bam_stats["total_hints"] > 0:
                    logger.info(
                        f"BAM hints generation complete: {bam_stats['total_hints']:,} hints generated "
                        f"across {bam_stats['contigs_with_hints']} contigs "
                        f"({bam_stats['contigs_without_hints']} contigs with no hints)"
                    )

                    # Save concatenated BAM hints to misc_dir for debugging
                    bam_hints_output = os.path.join(misc_dir, "bam.hints.gff")
                    try:
                        with open(bam_hints_output, "w") as outfile:
                            for _contig_name, bam_hints_file in bam_hints_files.items():
                                with open(bam_hints_file, "r") as infile:
                                    for line in infile:
                                        if not line.startswith("#"):
                                            outfile.write(line)
                        logger.info(f"BAM hints saved to: {bam_hints_output}")
                    except Exception as e:
                        logger.warning(f"Failed to save BAM hints file: {e}")
                else:
                    logger.warning("No BAM hints were generated from the BAM file")

            except ImportError:
                logger.warning(
                    "annorefine module not found, skipping BAM hints generation"
                )
            except Exception as e:
                logger.error(f"Error generating BAM hints: {e}")

        if ont_denovo_gff:
            logger.info(
                "Generating splice-corrected hints from ONT annorefine denovo models"
            )
            try:
                ont_hints_files = gff3_models_to_hints(
                    ont_denovo_gff,
                    tmp_dir,
                    contigs,
                    min_intron=args.min_intron,
                    max_intron=args.max_intron,
                )
                ont_hint_count = 0
                for c_name, out_file in ont_hints_files.items():
                    rna_hints_by_contig.setdefault(c_name, []).append(out_file)
                    with open(out_file, "r") as f:
                        ont_hint_count += sum(
                            1 for line in f if not line.startswith("#")
                        )
                if ont_hint_count > 0:
                    logger.info(
                        f"ONT splice-corrected hints complete: {ont_hint_count:,} hints "
                        f"across {len(ont_hints_files)} contigs"
                    )
                    ont_hints_output = os.path.join(misc_dir, "ont.hints.gff")
                    try:
                        _write_sorted_hints(
                            contigs,
                            tmp_dir,
                            ".ont_hints.gff",
                            ont_hints_output,
                            logger,
                            label="ONT hints",
                        )
                    except Exception as e:
                        logger.warning(f"Failed to save ONT hints file: {e}")
                else:
                    logger.warning(
                        "No ONT splice-corrected hints were generated from denovo models"
                    )
            except Exception as e:
                logger.error(f"Error generating ONT splice-corrected hints: {e}")

        if "augustus" in params["abinitio"]:  # generate hintsfiles
            logger.info("Parsing alignments and generating hintsfile for Augustus")
            # Generate hints from protein/transcript alignments
            evidence2hints(ProtAlign, TranAlign, contigs, tmp_dir)

            # Join RNA-seq (short-read and/or ONT) hints with alignment hints if available
            if rna_hints_by_contig:
                logger.info("Merging RNA-seq hints with alignment hints for Augustus")
                merge_stats = {
                    "merged": 0,
                    "rna_only": 0,
                    "alignment_only": 0,
                    "total_hints_before": 0,
                    "total_hints_after": 0,
                }
                try:
                    import annorefine

                    for contig in contigs:
                        contig_name = os.path.basename(contig)
                        augustus_hints = os.path.join(
                            tmp_dir, f"{contig_name}.hintsfile"
                        )

                        hint_sources = []
                        alignment_hints_count = 0
                        rna_hints_count = 0
                        has_alignment_hints = os.path.isfile(augustus_hints)

                        if has_alignment_hints:
                            hint_sources.append(augustus_hints)
                            with open(augustus_hints, "r") as f:
                                alignment_hints_count = sum(
                                    1 for line in f if not line.startswith("#")
                                )

                        contig_rna_files = rna_hints_by_contig.get(contig_name, [])
                        for rna_file in contig_rna_files:
                            hint_sources.append(rna_file)
                            with open(rna_file, "r") as f:
                                rna_hints_count += sum(
                                    1 for line in f if not line.startswith("#")
                                )

                        merge_stats["total_hints_before"] += (
                            alignment_hints_count + rna_hints_count
                        )

                        if len(hint_sources) > 1:
                            joined_hints = os.path.join(
                                tmp_dir, f"{contig_name}.hintsfile.joined"
                            )
                            annorefine.join_hints(
                                input_files=hint_sources, output_file=joined_hints
                            )
                            if os.path.isfile(joined_hints):
                                shutil.move(joined_hints, augustus_hints)
                                if has_alignment_hints:
                                    merge_stats["merged"] += 1
                                else:
                                    merge_stats["rna_only"] += 1
                                with open(augustus_hints, "r") as f:
                                    merge_stats["total_hints_after"] += sum(
                                        1 for line in f if not line.startswith("#")
                                    )
                        elif len(hint_sources) == 1 and contig_rna_files:
                            shutil.copy(contig_rna_files[0], augustus_hints)
                            merge_stats["rna_only"] += 1
                            merge_stats["total_hints_after"] += rna_hints_count
                        elif len(hint_sources) == 1:
                            merge_stats["alignment_only"] += 1
                            merge_stats["total_hints_after"] += alignment_hints_count

                    logger.info(
                        f"Augustus hints merging complete: {merge_stats['total_hints_after']:,} total hints "
                        f"({merge_stats['merged']} contigs merged, "
                        f"{merge_stats['rna_only']} RNA-only, "
                        f"{merge_stats['alignment_only']} alignment-only)"
                    )

                except Exception as e:
                    logger.error(f"Error joining hints: {e}")

            # Save concatenated Augustus hints to misc_dir for debugging
            augustus_hints_output = os.path.join(misc_dir, "augustus.hints.gff")
            try:
                _write_sorted_hints(
                    contigs,
                    tmp_dir,
                    ".hintsfile",
                    augustus_hints_output,
                    logger,
                    label="Augustus hints",
                )
            except Exception as e:
                logger.warning(f"Failed to save Augustus hints file: {e}")

        if "genemark" in params["abinitio"]:  # generate GeneMark hints files
            logger.info("Parsing alignments and generating hints files for GeneMark")

            genemark_stats = {
                "merged": 0,
                "rna_only": 0,
                "alignment_only": 0,
                "total_intron_hints": 0,
            }

            # Parse genome-wide alignments ONCE and group intron hints by contig
            transcript_align = TranAlign if checkfile(TranAlign) else None
            protein_align = ProtAlign if checkfile(ProtAlign) else None
            gm_hints_by_contig = (
                collect_genemark_intron_hints_from_alignments(
                    transcript_alignments=transcript_align,
                    protein_alignments=protein_align,
                )
                if (transcript_align or protein_align)
                else {}
            )

            # Write per-contig hints and join with RNA-seq (short-read and/or ONT) hints if available
            for contig in contigs:
                contig_name = os.path.basename(contig)
                contig_stem = (
                    contig_name[:-6]
                    if contig_name.endswith(".fasta")
                    else os.path.splitext(contig_name)[0]
                )
                hints_file = os.path.join(tmp_dir, f"{contig_name}.genemark_hints.gff")

                contig_gm_hints = gm_hints_by_contig.get(contig_stem, [])
                if contig_gm_hints:
                    contig_gm_hints.sort(key=lambda r: (int(r[3]), int(r[4])))
                    with open(hints_file, "w") as hf:
                        hf.write("##gff-version 3\n")
                        for row in contig_gm_hints:
                            hf.write("\t".join(row) + "\n")

                contig_rna_files = rna_hints_by_contig.get(contig_name, [])
                if contig_rna_files:
                    try:
                        import annorefine

                        has_alignment_hints = os.path.isfile(hints_file)
                        hint_sources = []
                        if has_alignment_hints:
                            hint_sources.append(hints_file)
                        hint_sources.extend(contig_rna_files)

                        if len(hint_sources) > 1:
                            joined_hints = os.path.join(
                                tmp_dir, f"{contig_name}.genemark_hints.gff.joined"
                            )
                            annorefine.join_hints(
                                input_files=hint_sources,
                                output_file=joined_hints,
                                introns_only=True,
                            )
                            if os.path.isfile(joined_hints):
                                shutil.move(joined_hints, hints_file)
                                if has_alignment_hints:
                                    genemark_stats["merged"] += 1
                                else:
                                    genemark_stats["rna_only"] += 1
                        elif not has_alignment_hints:
                            annorefine.join_hints(
                                input_files=hint_sources,
                                output_file=hints_file,
                                introns_only=True,
                            )
                            genemark_stats["rna_only"] += 1
                    except Exception as e:
                        logger.error(f"Error joining GeneMark hints: {e}")
                elif os.path.isfile(hints_file):
                    genemark_stats["alignment_only"] += 1

                # Count final intron hints
                if os.path.isfile(hints_file):
                    with open(hints_file, "r") as f:
                        genemark_stats["total_intron_hints"] += sum(
                            1 for line in f if not line.startswith("#")
                        )

            # Log summary
            if genemark_stats["total_intron_hints"] > 0:
                logger.info(
                    f"GeneMark hints generation complete: {genemark_stats['total_intron_hints']:,} intron hints "
                    f"({genemark_stats['merged']} contigs merged, "
                    f"{genemark_stats['rna_only']} RNA-only, "
                    f"{genemark_stats['alignment_only']} alignment-only)"
                )

            # Save concatenated GeneMark hints to misc_dir for debugging
            genemark_hints_output = os.path.join(misc_dir, "genemark.hints.gff")
            try:
                _write_sorted_hints(
                    contigs,
                    tmp_dir,
                    ".genemark_hints.gff",
                    genemark_hints_output,
                    logger,
                    label="GeneMark hints",
                )
            except Exception as e:
                logger.warning(f"Failed to save GeneMark hints file: {e}")

        # Check if memory monitoring is enabled (default: True, disabled with --disable-memory-monitoring)
        monitor_memory = not getattr(args, "disable_memory_monitoring", False)
        memory_limit = getattr(args, "memory_limit", None)

        if monitor_memory:
            # Auto-detect memory limit if not specified
            if not memory_limit:
                try:
                    from .memory import get_system_memory_info

                    memory_info = get_system_memory_info()
                    if "error" not in memory_info:
                        # Use 90% of total memory for maximum resource utilization
                        total_gb = memory_info["total_gb"]
                        auto_limit = max(2.0, total_gb * 0.9)
                        memory_limit = auto_limit

                        logger.info(
                            f"Memory monitoring: using {memory_limit:.1f} GB limit (90% of {total_gb:.1f} GB total)"
                        )
                    else:
                        logger.warning(
                            f"Could not auto-detect memory limit: {memory_info['error']}"
                        )
                        logger.info("Memory monitoring: basic error tracking only")
                except ImportError:
                    logger.warning("Memory module not available for auto-detection")
                    logger.info("Memory monitoring: basic error tracking only")
            else:
                logger.info(f"Memory monitoring: using {memory_limit} GB limit")

            # Set environment variable so memory monitoring knows where to write files
            os.environ["FUNANNOTATE2_OUTPUT_DIR"] = args.out

            # Estimate total memory usage and apply CPU constraint when needed
            abinitio_cpus = args.cpus
            try:
                from .memory import (
                    estimate_total_memory_usage,
                    suggest_cpu_allocation,
                )

                tools = list(params["abinitio"].keys())
                memory_estimate = estimate_total_memory_usage(contigs, tools)

                if memory_limit and contigs:
                    avg_memory_per_contig = memory_estimate[
                        "total_predicted_peak_mb"
                    ] / len(contigs)
                    suggestion = suggest_cpu_allocation(
                        avg_memory_per_contig, memory_limit, args.cpus
                    )

                    if suggestion["memory_limited"]:
                        abinitio_cpus = suggestion["suggested_cpus"]
                        logger.warning(
                            f"Memory constraint detected: reducing CPUs from {args.cpus} to {abinitio_cpus}"
                        )

            except ImportError:
                logger.warning(
                    "Memory monitoring requested but memory module dependencies not available"
                )
                monitor_memory = False
        else:
            abinitio_cpus = args.cpus
            logger.info(
                "Memory monitoring disabled by --disable-memory-monitoring flag"
            )

        # now run ab initio in parallel - build commands after memory detection
        abinit_cmds = [
            (c, params, logger, monitor_memory, memory_limit) for c in contigs
        ]

        logger.info(f"Running ab initio gene predictions using {abinitio_cpus} cpus")

        if monitor_memory and memory_limit:
            memory_aware_job_execution(abinit_cmds, abinitio_cpus, memory_limit, logger)
        else:
            runProcessJob(
                abinitio_wrapper,
                abinit_cmds,
                cpus=abinitio_cpus,
            )

        # get all predictions (copy so we don't mutate external_* collections)
        gene_counts = dict(external_counts)
        gene_counts.update(denovo_counts)
        abinitio_preds = list(external_abinitio) + list(denovo_preds)
        if checkfile(ProtGenes):
            abinitio_preds.append(ProtGenes)
        if checkfile(TranGenes):
            abinitio_preds.append(TranGenes)
        for ab in list(params["abinitio"].keys()):
            gene_counts[ab] = 0
            if ab == "augustus":  # split hiq and regular
                gene_counts["augustus-hiq"] = 0
                aug_output = os.path.join(misc_dir, f"predictions.{ab}.gff3")
                hiq_output = os.path.join(misc_dir, f"predictions.{ab}-hiq.gff3")
                abinitio_preds.append(aug_output)
                abinitio_preds.append(hiq_output)

                # First consolidate all predictions into temporary files
                aug_temp = os.path.join(misc_dir, f"predictions.{ab}.temp.gff3")
                hiq_temp = os.path.join(misc_dir, f"predictions.{ab}-hiq.temp.gff3")
                with open(aug_temp, "w") as aug:
                    with open(hiq_temp, "w") as hiq:
                        aug.write("##gff-version 3\n")
                        hiq.write("##gff-version 3\n")
                        for f in natsorted(os.listdir(tmp_dir)):
                            if f.endswith(f"{ab}.gff3"):
                                with open(os.path.join(tmp_dir, f), "r") as infile:
                                    for line in infile:
                                        if line.startswith("#"):
                                            continue
                                        if "augustus-hiq" in line:
                                            hiq.write(line)
                                        else:
                                            aug.write(line)

                # Now filter both files
                aug_stats = filter_and_write_gff3(
                    aug_temp,
                    aug_output,
                    min_protein_length=args.min_protein_length,
                    max_protein_length=args.max_protein_length,
                )
                hiq_stats = filter_and_write_gff3(
                    hiq_temp,
                    hiq_output,
                    min_protein_length=args.min_protein_length,
                    max_protein_length=args.max_protein_length,
                )
                gene_counts[ab] = aug_stats["kept"]
                gene_counts["augustus-hiq"] = hiq_stats["kept"]

                # Clean up temp files
                os.remove(aug_temp)
                os.remove(hiq_temp)

                logger.info(
                    f"Augustus predictions filtered: {aug_stats['kept']} kept, {aug_stats['filtered']} filtered (protein length {args.min_protein_length}-{args.max_protein_length} aa)"
                )
                logger.info(
                    f"Augustus-hiq predictions filtered: {hiq_stats['kept']} kept, {hiq_stats['filtered']} filtered (protein length {args.min_protein_length}-{args.max_protein_length} aa)"
                )
            else:
                output_file = os.path.join(misc_dir, f"predictions.{ab}.gff3")
                abinitio_preds.append(output_file)

                # First consolidate all predictions into temporary file
                temp_file = os.path.join(misc_dir, f"predictions.{ab}.temp.gff3")
                with open(temp_file, "w") as outfile:
                    outfile.write("##gff-version 3\n")
                    for f in natsorted(os.listdir(tmp_dir)):
                        if f.endswith(f"{ab}.gff3"):
                            with open(os.path.join(tmp_dir, f), "r") as infile:
                                for line in infile:
                                    if line.startswith("#"):
                                        continue
                                    outfile.write(line)

                # Now filter the file
                stats = filter_and_write_gff3(
                    temp_file,
                    output_file,
                    min_protein_length=args.min_protein_length,
                    max_protein_length=args.max_protein_length,
                )
                gene_counts[ab] = stats["kept"]

                # Clean up temp file
                os.remove(temp_file)

                logger.info(
                    f"{ab} predictions filtered: {stats['kept']} kept, {stats['filtered']} filtered (protein length {args.min_protein_length}-{args.max_protein_length} aa)"
                )

        logger.info(
            f"Ab initio predictions finished:\n{json.dumps(gene_counts, indent=2)}"
        )

        # Log memory monitoring file location if monitoring was enabled
        if monitor_memory:
            memory_log_file = os.path.join(
                log_dir, "predict-abinitio-memory-monitoring.jsonl"
            )
            if os.path.exists(memory_log_file):
                logger.info(f"Memory monitoring data written to: {memory_log_file}")

    else:
        abinitio_preds = list(external_abinitio) + list(denovo_preds)
        if checkfile(ProtGenes):
            abinitio_preds.append(ProtGenes)
        if checkfile(TranGenes):
            abinitio_preds.append(TranGenes)
        for ab in list(params["abinitio"].keys()):
            if ab == "augustus":
                for suffix in ("", "-hiq"):
                    cand = os.path.join(misc_dir, f"predictions.{ab}{suffix}.gff3")
                    if checkfile(cand):
                        abinitio_preds.append(cand)
            else:
                cand = os.path.join(misc_dir, f"predictions.{ab}.gff3")
                if checkfile(cand):
                    abinitio_preds.append(cand)
        logger.info(
            "Existing ab initio predictions found, re-using these files\n - {}".format(
                "\n - ".join(abinitio_preds)
            )
        )
    # ensure we get files in same order
    abinitio_preds = sorted(abinitio_preds)

    # dynamically figure out the weights to use based on training test scores
    # or we could test again here with busco?
    # busco with a higher level taxonomic group
    taxonomy = lookup_taxonomy(args.species)
    if taxonomy is False:  # then offline mode, pull from training data if possible
        logger.warning(
            "Unable to access JGI taxonomy lookup, reverting to taxonomy from training data"
        )
        taxonomy = params.get("taxonomy")
    busco_tax = busco_lineage_from_taxonomy(taxonomy, default=None, higher_level=True)
    if busco_tax is None:
        busco_tax = "fungi"
        logger.warning(
            f"Could not resolve a BUSCO lineage for species '{args.species}' "
            f"(taxonomy unavailable or unrecognized); defaulting to '{busco_tax}'. "
            "BUSCO completeness scoring will be unreliable for a non-fungal genome."
        )
    busco_model_path = ensure_busco_lineage(busco_tax, logger)

    # Group active prediction files by tool name (augustus and augustus-hiq share the 'augustus' score)
    tool_to_files = {}
    for ap in abinitio_preds:
        base = os.path.basename(ap)
        if base.startswith("predictions.") and base.endswith(".gff3"):
            ab_initio_tool = base[len("predictions.") : -len(".gff3")]
        else:
            ab_initio_tool = base.split(".")[1]
        if ab_initio_tool == "augustus-hiq":
            ab_initio_tool = "augustus"
        tool_to_files.setdefault(ab_initio_tool, []).append(ap)

    busco_lineage_name = os.path.basename(busco_model_path)
    abinitio_scores_file = os.path.join(misc_dir, "abinitio_algorithm_scoring.json")
    cached_scores = {}
    if checkfile(abinitio_scores_file):
        try:
            with open(abinitio_scores_file, "r") as infile:
                loaded = json.load(infile)
                if isinstance(loaded, dict):
                    cached_scores = loaded
        except (OSError, ValueError, TypeError):
            cached_scores = {}

    tools_to_score = []
    for tool_name, tool_files in tool_to_files.items():
        current_fp = {os.path.basename(f): file_sha256(f) for f in tool_files}
        entry = cached_scores.get(tool_name)
        if not isinstance(entry, dict) or "busco" not in entry:
            tools_to_score.append(tool_name)
        elif entry.get("busco_lineage") and entry.get("busco_lineage") != busco_lineage_name:
            tools_to_score.append(tool_name)
        elif "files" in entry and entry["files"] != current_fp:
            tools_to_score.append(tool_name)
        elif "files" not in entry:
            for f in tool_files:
                prots_fa = os.path.join(misc_dir, os.path.basename(f) + ".prots.fa")
                if not checkfile(prots_fa) or os.path.getmtime(prots_fa) < os.path.getmtime(f):
                    tools_to_score.append(tool_name)
                    break

    if not tools_to_score and cached_scores:
        logger.info("Existing abinitio scoring file present, will re-use and continue")
    else:
        logger.info(
            f"Measuring assembly completeness with buscolite [lineage={busco_lineage_name}] for ab initio predictions"
        )
        for tool_name in tools_to_score:
            tool_files = tool_to_files[tool_name]
            prot_files = []
            for ap in tool_files:
                ProtPreds = os.path.join(misc_dir, os.path.basename(ap) + ".prots.fa")
                gene_models = gff2dict(ap, GenomeFasta)
                _dict2proteins(gene_models, output=ProtPreds, strip_stop=True)
                if checkfile(ProtPreds):
                    prot_files.append(ProtPreds)
            if not prot_files:
                tool_cov = 0.0
            else:
                if len(prot_files) == 1:
                    busco_input = prot_files[0]
                else:
                    # Combine e.g. augustus + augustus-hiq so duplicated BUSCOs are NOT double-counted
                    busco_input = os.path.join(misc_dir, f"{tool_name}.combined.prots.fa")
                    with open(busco_input, "w") as out_fa:
                        for pf in prot_files:
                            with open(pf, "r") as in_fa:
                                shutil.copyfileobj(in_fa, out_fa)
                d, m, stats, cfg = runbusco(
                    busco_input,
                    busco_model_path,
                    mode="proteins",
                    cpus=args.cpus,
                    logger=logger,
                    verbosity=0,
                )
                total_buscos = float(stats.get("total", 0))
                tool_cov = (
                    (stats["single-copy"] + stats["duplicated"]) / total_buscos
                    if total_buscos > 0
                    else 0.0
                )
            cached_scores[tool_name] = {
                "busco": tool_cov,
                "busco_lineage": busco_lineage_name,
                "files": {os.path.basename(f): file_sha256(f) for f in tool_files},
            }

    abinitio_scores = {}
    for tool_name, tool_files in tool_to_files.items():
        entry = dict(cached_scores[tool_name])
        if tool_name in params["abinitio"]:
            entry["train"] = params["abinitio"][tool_name]["train_results"]
        elif "train" in entry:
            del entry["train"]
        cached_scores[tool_name] = entry
        abinitio_scores[tool_name] = {k: v for k, v in entry.items() if k != "files"}

    if tools_to_score or not checkfile(abinitio_scores_file):
        with open(abinitio_scores_file, "w") as outfile:
            json.dump(cached_scores, outfile, indent=2)

    logger.info(
        "ab initio models scoring by algorithm:\n{}".format(
            json.dumps(abinitio_scores, indent=2)
        )
    )

    # now we want to calculate weight estimations based on these results
    weightings = calculate_weights(abinitio_scores, args.weights)
    logger.info(
        f"Calculated ab initio weights from data: {sorted(weightings, key=lambda item: int(item.split(':')[1]), reverse=True)}"
    )
    # now run consensus, re-using existing predictions only if built with the same inputs
    p_aligns = []
    if checkfile(ProtAlign):
        p_aligns.append(ProtAlign)
    t_aligns = []
    if checkfile(TranAlign):
        t_aligns.append(TranAlign)
    consensus_weights = os.path.join(misc_dir, "consensus.predictions.weights.json")
    refined_consensus = os.path.join(misc_dir, "consensus.predictions.utr_refined.gff3")
    utr_record = os.path.join(misc_dir, "consensus.predictions.utr_refined.json")
    rebuild_consensus, reason = consensus_needs_rebuild(
        Consensus,
        consensus_weights,
        weightings,
        max_intron=args.max_intron,
        abinitio_preds=abinitio_preds,
        protein_alignments=p_aligns,
        transcript_alignments=t_aligns,
    )
    if rebuild_consensus:
        if checkfile(Consensus):
            logger.info(f"Re-generating consensus predictions: {reason}")
        # remove stale consensus and anything derived from it
        remove_files([Consensus, refined_consensus, utr_record, consensus_weights])
        # run gfftk consensus
        _ = generate_consensus(
            GenomeFasta,
            abinitio_preds,
            p_aligns,
            t_aligns,
            weightings,
            Consensus,
            repeats=maskedRegions,
            tiebreakers="user",
            log=logger.info,
            debug=False,
            min_intron=getattr(args, "min_intron", 11),
            max_intron=args.max_intron,
            evidence_derived_models=["miniprot-gene", "gapmm2-gene"],
            num_processes=args.cpus,
        )
        write_consensus_weights(
            consensus_weights,
            weightings,
            max_intron=args.max_intron,
            abinitio_preds=abinitio_preds,
            protein_alignments=p_aligns,
            transcript_alignments=t_aligns,
        )
    else:
        logger.info(
            "Existing consensus predictions found with matching inputs, will re-use and continue"
        )

    # Refine UTRs using RNA-seq data if short-read BAM or stranded long-read BAM is provided
    utr_bam = None
    utr_lib = None
    if bam and bam_library:
        utr_bam, utr_lib = bam, bam_library
    elif long_reads_bam and long_reads_library in ("F", "R"):
        utr_bam, utr_lib = long_reads_bam, long_reads_library
    elif long_reads_bam:
        logger.info(
            "Skipping post-consensus UTR refinement for unstranded long-read BAM "
            f"(--long-reads-library={long_reads_library}); annorefine-ont models already include UTRs in consensus"
        )

    if utr_bam and utr_lib:
        rebuild_utr, utr_reason = utr_refinement_needs_rebuild(
            refined_consensus, utr_record, Consensus, utr_bam, utr_lib
        )
        if rebuild_utr:
            if checkfile(refined_consensus):
                logger.info(f"Re-running UTR refinement: {utr_reason}")
            remove_files([refined_consensus, utr_record])
            logger.info(
                f"Refining UTRs using RNA-seq data from BAM file (library type: {utr_lib})"
            )
            try:
                import annorefine

                # Use annorefine to refine UTRs
                annorefine_output = os.path.join(
                    misc_dir, "consensus.predictions.utr_refined.tmp.gff3"
                )
                annorefine.refine(
                    fasta_file=GenomeFasta,
                    gff3_file=Consensus,
                    bam_file=utr_bam,
                    output_file=annorefine_output,
                    library_type=utr_lib,
                    threads=args.cpus,
                    contig_map=contig_name_map,
                    enable_novel_gene_detection=False,  # Conservative: only refine existing models
                )

                if (
                    os.path.isfile(annorefine_output)
                    and os.path.getsize(annorefine_output) > 0
                ):
                    # Move the output to the final location
                    shutil.move(annorefine_output, refined_consensus)

                    # Use refined version (original Consensus remains untouched on disk)
                    logger.info("UTR refinement completed successfully")
                    write_utr_refinement_record(
                        utr_record, Consensus, utr_bam, utr_lib
                    )
                    Consensus = refined_consensus
                else:
                    logger.warning(
                        "UTR refinement produced no output, using original consensus"
                    )

            except ImportError:
                logger.warning("annorefine module not found, skipping UTR refinement")
            except Exception as e:
                logger.error(f"Error during UTR refinement: {e}")
                logger.warning("Continuing with original consensus predictions")
        else:
            logger.info(
                "Existing UTR-refined consensus found with matching BAM inputs, will re-use and continue"
            )
            Consensus = refined_consensus

    # predict tRNA
    trna_predictions = os.path.join(misc_dir, "tRNA.predictions.gff3")
    if not checkfile(trna_predictions):
        logger.info("Predicting tRNA genes")
        run_trnascan(GenomeFasta, trna_predictions, cpus=args.cpus, log=logger)
    else:
        logger.info("Existing tRNA predictions found, will re-use and continue")

    # need to combine consensus predictions and RNA and rename gene models
    finalGFF3 = os.path.join(res_dir, f"{naming_slug(args.species, args.strain)}.gff3")
    finalFA = os.path.join(res_dir, f"{naming_slug(args.species, args.strain)}.fasta")
    finalTBL = os.path.join(res_dir, f"{naming_slug(args.species, args.strain)}.tbl")
    finalGBK = os.path.join(res_dir, f"{naming_slug(args.species, args.strain)}.gbk")
    finalSummary = os.path.join(
        res_dir, f"{naming_slug(args.species, args.strain)}.summary.json"
    )
    finalProteins = os.path.join(
        res_dir, f"{naming_slug(args.species, args.strain)}.proteins.fa"
    )
    finalTranscripts = os.path.join(
        res_dir, f"{naming_slug(args.species, args.strain)}.transcripts.fa"
    )
    logger.info(
        f"Merging all gene models, sorting, and renaming using locus_tag={args.name}"
    )
    model_files = [f for f in (Consensus, trna_predictions) if checkfile(f)]
    consensus_models = merge_rename_models(
        model_files,
        GenomeFasta,
        finalGFF3,
        locus_tag=args.name,
        contig_map=contig_name_map,
        numbering=getattr(args, "numbering", 1),
    )
    # generate renaming output files
    # if there are mitoContigs, add them back but annotate the contig header
    if mito_contigs:
        annotate_fasta(args.fasta, finalFA, ids=list(mito_contigs.keys()))
    else:
        if check_file_type(args.fasta) == "gzipped binary":
            with gzip.open(args.fasta, "rt") as infile, open(finalFA, "w") as outfile:
                for line in infile:
                    outfile.write(line)
        else:
            shutil.copyfile(args.fasta, finalFA)
    logger.info("Converting to GenBank format")
    gff2tbl(finalGFF3, finalFA, output=finalTBL, table=1)
    tbl2gbff(
        finalTBL,
        finalFA,
        output=finalGBK,
        organism=args.species,
        strain=args.strain,
        tmpdir=misc_dir,
        table=1,
    )
    # write remaining output files
    _dict2proteins(consensus_models, output=finalProteins, strip_stop=True)
    _dict2transcripts(consensus_models, output=finalTranscripts)

    # get some stats for user
    consensus_stats = annotation_stats(consensus_models)
    logger.info(
        "Annotation statistics:\n{}".format(json.dumps(consensus_stats, indent=2))
    )
    # we are finished here with coding sequences, lets check completeness
    if checkfile(finalProteins):
        logger.info(
            f"Measuring assembly completeness with buscolite [lineage={os.path.basename(busco_model_path)}]"
        )
        d, m, stats, cfg = runbusco(
            finalProteins,
            busco_model_path,
            mode="proteins",
            cpus=args.cpus,
            logger=logger,
            verbosity=0,
        )
    else:
        logger.warning(
            "No predicted protein sequences found; skipping final BUSCO completeness check"
        )
        stats = {
            "single-copy": 0,
            "fragmented": 0,
            "duplicated": 0,
            "missing": 0,
            "total": 0,
        }
    total_busco = float(stats.get("total", 0))
    if total_busco > 0:
        logger.info(
            "Assembly completeness:\n complete={:} [{:.2%}]\n single-copy={:} [{:.2%}]\n fragmented={:} [{:.2%}]\n duplicated={:} [{:.2%}]\n missing={:} [{:.2%}]\n total={:} [{:.2%}]".format(
                stats["single-copy"] + stats["duplicated"],
                ((stats["single-copy"] + stats["duplicated"]) / total_busco),
                stats["single-copy"],
                (stats["single-copy"] / total_busco),
                stats["fragmented"],
                (stats["fragmented"] / total_busco),
                stats["duplicated"],
                (stats["duplicated"] / total_busco),
                stats["missing"],
                (stats["missing"] / total_busco),
                stats["total"],
                1.0,
            )
        )

    # write a summary json file that can be used downstream
    summary = {
        "genome": args.fasta,
        "taxonomy": taxonomy,
        "species": args.species,
        "strain": args.strain,
        "prediction-params": args.params,
        "busco-models": busco_model_path,
        "busco-completeness": stats,
        "stats": consensus_stats,
    }
    with open(finalSummary, "w") as jsonout:
        json.dump(summary, jsonout, indent=2)


def sanitize_external(gff3, fasta, contig_map, debug=False):
    """
    Sanitize external gene annotations by swapping contig names based on a provided map.

    This function loads gene annotations from a GFF3 file into a dictionary using the `gff2dict` function. It then swaps contig names using a provided mapping and returns the updated annotations. The function also collects unique gene sources during the process.

    Parameters:
        gff3 (str): Path to the input GFF3 file.
        fasta (str): Path to the corresponding FASTA file.
        contig_map (dict): Mapping of original contig names to new contig names.
        debug (bool, optional): Enable debug mode. Defaults to False.

    Returns:
        tuple: A tuple containing the sanitized gene annotations dictionary and a set of unique sources.
    """
    # load into dicitonary
    Genes = gff2dict(gff3, fasta, debug=debug)
    # swap names of contigs based on the map
    inv_map = {v: k for k, v in contig_map.items()}
    Swap = {}
    source = set()
    for k, v in Genes.items():
        mapped_contig = inv_map.get(v["contig"])
        if mapped_contig is None:
            continue
        v["contig"] = mapped_contig
        v["source"] = v["source"].lower()
        Swap[k] = v
        source.add(v["source"])
    return Swap, source


def merge_rename_models(
    gffList, genome, output, locus_tag="FUN_", contig_map=None, numbering=1
):
    """
    Merge and rename gene models from multiple GFF files.

    This function processes a list of GFF files, merging gene models and renaming them
    with a specified locus tag. The gene models are sorted by contig and location, and
    the renamed models are saved in GFF3 format. Optionally, contig names can be mapped
    using a provided dictionary.

    Parameters:
    - gffList (list): List of GFF files to merge gene models from.
    - genome (str): Path to the genome file.
    - output (str): Path to save the merged and renamed gene models in GFF3 format.
    - locus_tag (str, optional): Prefix for the locus tag (default is "FUN_").
    - contig_map (dict, optional): Dictionary mapping contig names (default is None).
    - numbering (int, optional): Starting locus tag counter (default is 1).

    Returns:
    - dict: Dictionary containing the merged and renamed gene models.
    """
    contig_map = contig_map or {}

    def _sortDict(d):
        return (d[1]["contig"], d[1]["location"][0])

    Genes = {}
    for gff in gffList:
        Genes = gff2dict(
            os.path.abspath(gff), os.path.abspath(genome), annotation=Genes
        )

    sGenes = natsorted(iter(Genes.items()), key=_sortDict)
    sortedGenes = OrderedDict(sGenes)
    renamedGenes = {}
    counter = max(1, int(numbering))
    locus_tag = locus_tag.rstrip("_")
    for k, v in list(sortedGenes.items()):
        locusTag = locus_tag + "_" + str(counter).zfill(6)
        renamedGenes[locusTag] = v
        newIds = []
        for i in range(0, len(v["ids"])):
            newIds.append("{}-T{}".format(locusTag, i + 1))
        renamedGenes[locusTag]["ids"] = newIds
        # map back contig names if present
        renamedGenes[locusTag]["contig"] = contig_map.get(v["contig"], v["contig"])
        counter += 1
    dict2gff3(renamedGenes, output=output, source="funannotate2")
    return renamedGenes


def memory_aware_job_execution(abinit_cmds, cpus, memory_limit_gb, logger):
    """
    Execute ab initio jobs with memory-aware scheduling.

    This function implements a three-tier strategy:
    1. Try parallel execution for low-memory jobs
    2. Fall back to sequential execution for high-memory jobs
    3. Track any OOM failures for user feedback
    """
    from .memory import get_contig_length, predict_memory_usage
    from .utilities import runProcessJob

    # Categorize jobs by memory requirements
    low_memory_jobs = []
    high_memory_jobs = []
    failed_jobs = []

    memory_limit_mb = memory_limit_gb * 1024

    for cmd in abinit_cmds:
        contig, params, _, monitor_memory, _ = cmd
        contig_name = os.path.basename(contig)

        try:
            contig_length = get_contig_length(contig)

            # Find the tool with highest memory requirement for this contig
            max_memory_mb = 0
            for tool in params["abinitio"].keys():
                prediction = predict_memory_usage(tool, contig_length)
                tool_memory = prediction["predicted_peak_with_margin_mb"]
                max_memory_mb = max(max_memory_mb, tool_memory)

            # Categorize based on memory requirement
            if max_memory_mb <= memory_limit_mb * 0.5:  # Use 50% of limit as threshold
                low_memory_jobs.append(cmd)
            else:
                high_memory_jobs.append(cmd)

        except Exception as e:
            logger.warning(f"Could not estimate memory for {contig_name}: {e}")
            low_memory_jobs.append(cmd)  # Default to low memory if estimation fails

    # Only log if there are high-memory jobs that need sequential processing
    if high_memory_jobs:
        logger.info(
            f"Processing {len(low_memory_jobs)} contigs in parallel, {len(high_memory_jobs)} sequentially (memory constraints)"
        )
    else:
        logger.info(f"Processing all {len(low_memory_jobs)} contigs in parallel")

    # Execute low-memory jobs in parallel
    if low_memory_jobs:
        try:
            runProcessJob(abinitio_wrapper, low_memory_jobs, cpus=cpus)
        except Exception as e:
            logger.error(f"Error in parallel execution: {e}")
            # Move failed jobs to sequential processing
            failed_jobs.extend(low_memory_jobs)

    # Execute high-memory jobs sequentially (one at a time)
    if high_memory_jobs:
        for cmd in high_memory_jobs:
            contig, _, _, _, _ = cmd
            contig_name = os.path.basename(contig)

            try:
                runProcessJob(abinitio_wrapper, [cmd], cpus=1)
            except Exception as e:
                logger.error(f"Failed to process contig {contig_name}: {e}")
                failed_jobs.append(cmd)

    # Retry any failed jobs with minimal resources
    if failed_jobs:
        logger.warning(f"Retrying {len(failed_jobs)} failed jobs")
        for cmd in failed_jobs:
            contig, _, _, _, _ = cmd
            contig_name = os.path.basename(contig)

            try:
                # Modify command to disable memory monitoring to avoid recursive issues
                retry_cmd = (
                    cmd[0],
                    cmd[1],
                    cmd[2],
                    False,
                    cmd[4],
                )  # Set monitor_memory=False
                runProcessJob(abinitio_wrapper, [retry_cmd], cpus=1)
            except Exception as e:
                logger.error(f"FINAL FAILURE for contig {contig_name}: {e}")


def abinitio_wrapper(
    contig, params, logger, monitor_memory=False, memory_limit_gb=None
):
    """
    Run ab initio predictions for a given contig based on the specified parameters.

    This function executes various ab initio gene prediction tools (SNAP, GlimmerHMM, GeneMark, and Augustus)
    on the provided contig file. It checks for the presence of each tool in the parameters and runs the
    corresponding prediction, saving the output in GFF3 format. Augustus predictions can optionally use
    hints if a hints file is available.

    Enhanced with memory checking to prevent OOM errors.

    Parameters:
    - contig (str): Path to the contig file.
    - params (dict): Dictionary containing ab initio prediction parameters.
    - logger: Logger object for logging messages.
    - monitor_memory (bool): Whether to monitor memory usage of ab initio tools.
    - memory_limit_gb (float): Memory limit in GB to prevent OOM errors.

    Returns:
    - dict: Memory statistics if monitoring is enabled, None otherwise.
    """
    memory_stats = {}
    contig_name = os.path.basename(contig)
    contig_length = None

    # Get contig length for memory prediction if monitoring is enabled
    if monitor_memory:
        try:
            from .memory import (
                get_contig_length,
                predict_memory_usage,
                get_system_memory_info,
            )

            contig_length = get_contig_length(contig)

        except ImportError:
            warning_message = (
                "Memory monitoring requested but memory module not available"
            )
            try:
                if hasattr(logger, "warning"):
                    logger.warning(warning_message)
                elif callable(logger):
                    logger(f"WARNING: {warning_message}\n")
                else:
                    print(f"WARNING: {warning_message}")
            except Exception:
                print(f"WARNING: {warning_message}")
            monitor_memory = False

    # Create a logger function that ab initio tools can use
    def log_func(message):
        if hasattr(logger, "info"):
            logger.info(message.rstrip())
        elif callable(logger):
            logger(message)
        else:
            print(message.rstrip())

    # Enhanced memory checking and tool execution with error tracking
    def run_tool_with_error_tracking(tool_name, run_func, *args, **kwargs):
        """Run a tool with comprehensive error tracking and memory monitoring."""
        if not monitor_memory:
            # If no monitoring, still provide enhanced error tracking
            try:
                run_func(*args, **kwargs)
                return True, None
            except (Exception, SystemExit) as e:
                error_msg = f"Tool {tool_name} failed on {contig_name}: {e}"
                logger.error(error_msg)

                # Check if this looks like an OOM error even without monitoring
                error_str = str(e).lower()
                if any(
                    oom_indicator in error_str
                    for oom_indicator in ["memory", "oom", "killed", "signal 9"]
                ):
                    oom_msg = f"LIKELY OOM ERROR: {tool_name} on contig {contig_name} - consider using --memory-limit to set explicit limits"
                    logger.error(oom_msg)
                    return False, oom_msg

                return False, error_msg

        predicted_mb = 0.0
        try:
            # Get memory prediction
            prediction = predict_memory_usage(tool_name, contig_length)
            predicted_mb = prediction["predicted_peak_with_margin_mb"]

            # Get current system memory
            memory_info = get_system_memory_info()
            if "error" in memory_info:
                logger.warning(
                    f"Could not get system memory info: {memory_info['error']}"
                )
                available_mb = float("inf")  # Assume unlimited if we can't check
            else:
                available_mb = memory_info["available_gb"] * 1024

            # Check against memory limit if specified
            if memory_limit_gb:
                limit_mb = memory_limit_gb * 1024
                if predicted_mb > limit_mb:
                    warning_msg = (
                        f"WARNING: {tool_name} predicted to use {predicted_mb:.1f} MB "
                        f"but limit is {limit_mb:.1f} MB for contig {contig_name}. "
                        f"Running anyway but OOM risk is high."
                    )
                    logger.warning(warning_msg)

            # Check against available system memory (with 20% buffer)
            usable_mb = available_mb * 0.8
            if predicted_mb > usable_mb:
                warning_msg = (
                    f"WARNING: {tool_name} predicted to use {predicted_mb:.1f} MB "
                    f"but only {usable_mb:.1f} MB available for contig {contig_name}. "
                    f"Running anyway but OOM risk is high."
                )
                logger.warning(warning_msg)

            # Run the tool
            run_func(*args, **kwargs)
            return True, None

        except (Exception, SystemExit) as e:
            error_msg = f"Tool {tool_name} failed on {contig_name}: {e}"
            logger.error(error_msg)

            # Check if this looks like an OOM error
            error_str = str(e).lower()
            if any(
                oom_indicator in error_str
                for oom_indicator in ["memory", "oom", "killed", "signal 9"]
            ):
                len_str = f"{contig_length:,} bp" if contig_length is not None else "unknown"
                oom_msg = f"LIKELY OOM ERROR: {tool_name} on contig {contig_name} (length: {len_str}, predicted: {predicted_mb:.1f} MB)"
                logger.error(oom_msg)
                return False, oom_msg

            return False, error_msg

    # run ab initio predictions now with enhanced error tracking
    tools_run = []
    tools_failed = []
    oom_errors = []

    if "snap" in params["abinitio"]:
        success, error_msg = run_tool_with_error_tracking(
            "snap",
            run_snap,
            contig,
            params["abinitio"]["snap"]["location"],
            os.path.join(os.path.dirname(contig), f"{contig_name}.snap.gff3"),
            log=log_func,
        )
        if success:
            tools_run.append("snap")
        else:
            tools_failed.append(("snap", error_msg))
            if error_msg and "OOM" in error_msg:
                oom_errors.append(("snap", error_msg))

    if "glimmerhmm" in params["abinitio"]:
        success, error_msg = run_tool_with_error_tracking(
            "glimmerhmm",
            run_glimmerhmm,
            contig,
            params["abinitio"]["glimmerhmm"]["location"],
            os.path.join(os.path.dirname(contig), f"{contig_name}.glimmerhmm.gff3"),
            log=log_func,
        )
        if success:
            tools_run.append("glimmerhmm")
        else:
            tools_failed.append(("glimmerhmm", error_msg))
            if error_msg and "OOM" in error_msg:
                oom_errors.append(("glimmerhmm", error_msg))

    if "genemark" in params["abinitio"]:
        if which_path("gmhmme3"):
            # Check for GeneMark hints file (similar to Augustus)
            genemark_hints = None
            hints_file = os.path.join(
                os.path.dirname(contig),
                f"{contig_name}.genemark_hints.gff",
            )
            if os.path.isfile(hints_file):
                genemark_hints = hints_file

            success, error_msg = run_tool_with_error_tracking(
                "genemark",
                run_genemark,
                contig,
                params["abinitio"]["genemark"]["location"],
                os.path.join(os.path.dirname(contig), f"{contig_name}.genemark.gff3"),
                log=log_func,
                hints=genemark_hints,
            )

            if success:
                tools_run.append("genemark")
            else:
                tools_failed.append(("genemark", error_msg))
                if error_msg and "OOM" in error_msg:
                    oom_errors.append(("genemark", error_msg))

    if "augustus" in params["abinitio"]:
        hints = False
        hintsfile = os.path.join(
            os.path.dirname(contig),
            f"{contig_name}.hintsfile",
        )
        if os.path.isfile(hintsfile):
            hints = hintsfile

        success, error_msg = run_tool_with_error_tracking(
            "augustus",
            run_augustus,
            contig,
            params["abinitio"]["augustus"]["species"],
            os.path.join(os.path.dirname(contig), f"{contig_name}.augustus.gff3"),
            log=log_func,
            hints=hints,
            config_path=params["abinitio"]["augustus"]["location"],
        )
        if success:
            tools_run.append("augustus")
        else:
            tools_failed.append(("augustus", error_msg))
            if error_msg and "OOM" in error_msg:
                oom_errors.append(("augustus", error_msg))

    # Enhanced logging with error tracking
    if tools_failed:
        failed_tool_names = [tool for tool, _ in tools_failed]
        logger.warning(
            f"Failed tools for {contig_name}: {', '.join(failed_tool_names)}"
        )

        # Log detailed error information
        for tool, error_msg in tools_failed:
            logger.debug(f"Error details for {tool}: {error_msg}")

    if oom_errors:
        oom_tool_names = [tool for tool, _ in oom_errors]
        len_str = f"{contig_length:,} bp" if contig_length is not None else "unknown"
        logger.error(
            f"LIKELY OOM ERRORS for {contig_name}: {', '.join(oom_tool_names)} "
            f"(contig length: {len_str})"
        )

    if tools_run:
        # Per-contig success is a debug-level detail; on assemblies with many
        # contigs an info-level line per contig drowns the user-facing log.
        # The downstream "<tool> predictions filtered: ..." summary lines
        # already convey aggregate success at info level.
        logger.debug(f"Successfully ran tools for {contig_name}: {', '.join(tools_run)}")

    # Store error information in memory stats for tracking
    if monitor_memory:
        memory_stats["tools_run"] = tools_run
        memory_stats["tools_failed"] = tools_failed
        memory_stats["oom_errors"] = oom_errors
        memory_stats["contig_length"] = contig_length

    return memory_stats if monitor_memory else None


def calculate_weights(scores, cli_weights):
    """
    Calculate weights for consensus prediction based on input scores and user-defined weights.

    This function computes weights for various prediction tools by comparing their scores
    against a reference (typically Augustus). User-defined weights take precedence over
    calculated weights. The function evaluates differences in BUSCO scores, average AED,
    and exon sensitivity to determine the weight for each tool. It also adjusts weights
    for "augustus-hiq" and incorporates any additional user-defined weights.

    Parameters:
    - scores (dict): A dictionary containing scores for different prediction tools.
    - cli_weights (list): A list of user-defined weights in the format "tool:weight".

    Returns:
    - list: A list of strings representing tool-weight pairs in the format "tool:weight".
    """
    weights = {}
    # first cli_weights is a list
    usr_weights = {}
    if cli_weights:
        for x in cli_weights:
            if ":" in x:
                tool, weight = x.split(":", 1)
                usr_weights[tool] = int(weight)
    # Reference predictor: prefer 'augustus', otherwise pick the highest-BUSCO
    # trained predictor (or highest-BUSCO predictor overall) so --skip-predictors augustus
    # never compares against (0.0, 0.0, 0.0).
    if "augustus" in scores:
        ref_key = "augustus"
    elif scores:
        trained_keys = [k for k, v in scores.items() if "train" in v]
        pool = trained_keys if trained_keys else list(scores.keys())
        ref_key = max(pool, key=lambda k: scores[k].get("busco", 0.0))
    else:
        ref_key = None

    ref_entry = scores.get(ref_key, {}) if ref_key else {}
    aug_busco = ref_entry.get("busco", 0.0)
    aug_aed = ref_entry.get("train", {}).get("average_aed", 0.0)
    aug_exon = ref_entry.get("train", {}).get("exon_sensitivity", 0.0)
    for k, v in scores.items():
        if k in usr_weights:
            weights[k] = usr_weights.get(k)
        else:
            if k in RNASEQ_DENOVO_SOURCES:
                # Condition-specific RNA-seq sets only express a subset of genes,
                # so avoid penalizing high-precision models for lower genome-wide BUSCO.
                weights[k] = 2 if v.get("busco", 0.0) > 0.0 else 1
            elif (
                "train" not in v
            ):  # these are either user entered or from gapmm2/miniprot
                # can only do augustus busco comparison here
                if v["busco"] >= 0.99:
                    weights[k] = 2
                else:
                    busco_diff = (aug_busco - v["busco"]) * 100
                    # these are percents now
                    if busco_diff <= 1.5:
                        weights[k] = 2
                    else:
                        weights[k] = 1
            else:
                # short circut this logic if busco results are good
                busco_diff = aug_busco - v["busco"]  # higher better
                aed_diff = v["train"]["average_aed"] - aug_aed  # lower better
                exon_diff = aug_exon - v["train"]["exon_sensitivity"]  # higher better
                change = busco_diff + aed_diff + exon_diff
                if change <= -0.20:  # 20% better than augustus
                    weights[k] = 4
                elif change < 0:
                    weights[k] = 3
                elif change == 0:
                    weights[k] = 2
                elif change > 0.20:  # 20% worse than augustus
                    weights[k] = 1
                else:
                    # one more clarifiyer here, interject if busco score < 0.98
                    if v["busco"] >= 0.98:
                        weights[k] = 2
                    else:
                        weights[k] = 1

    # add any other usr_weights
    for k, v in usr_weights.items():
        if k not in weights:
            weights[k] = v

    # add hiq augustus. Already present iff user-supplied.
    if "augustus-hiq" not in weights and "augustus" in weights:
        weights["augustus-hiq"] = weights["augustus"] + 2
    # now we want a list with tool:weight annotations
    weight_list = []
    for k, v in weights.items():
        weight_list.append(f"{k}:{v}")
    return weight_list
