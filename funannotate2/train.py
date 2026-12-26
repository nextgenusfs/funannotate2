import datetime
import getpass
import json
import logging
import os
import random
import shutil
import sys
from collections import OrderedDict, defaultdict

from buscolite.busco import runbusco
from buscolite.gff import gffwriter
from buscolite.utilities import summary_writer
from gfftk.fasta import fasta2dict, softwrap
from gfftk.gff import dict2gff3, gff2dict
from natsort import natsorted

from .abinitio import train_augustus, train_genemark, train_glimmerhmm, train_snap
from .fastx import analyzeAssemblySimple, filter_contigs_by_length, simplify_headers
from .interlap import InterLap
from .log import finishLogging, startLogging, system_info
from .utilities import (
    augustus_species_from_taxonomy,
    busco_lineage_from_taxonomy,
    checkfile,
    create_directories,
    ensure_busco_lineage,
    lookup_taxonomy,
    naming_slug,
    runSubprocess,
    which_path,
    rename_gff_contigs,
    validate_busco_lineage,
    validate_augustus_species,
)
from .config import busco_taxonomy, augustus_species


def train(args):
    """
    Train ab initio gene prediction tools using a provided training set or generate one using BUSCO analysis.

    This function sets up the environment for training gene prediction tools such as Augustus, SNAP, and GlimmerHMM.
    It begins by creating necessary directories and setting up logging. The genome is loaded, and quality checks are performed.
    If a training set is not provided, BUSCO analysis is run to generate one. The training set is filtered and split into
    test and train sets. The function then executes training routines for each tool and saves the results in a JSON file.

    Parameters:
    - args (argparse.Namespace): Command-line arguments passed to the function.

    Returns:
    None
    """
    # This function is a wrapper for training augustus, snap, glimmerhmm, etc. If a training set is not passed
    # then it will run buscolite to generate a training set. Training set in GFF3 format will then be used to run
    # the training functions located in abinitio.py, ie train_snap(), train_augustus(), train_glimmerhmm(), etc.
    misc_dir, res_dir, log_dir = create_directories(args.out, base="train")
    # start logger
    global logger
    logger = startLogging(logfile=os.path.join(log_dir, "funannotate-train.log"))
    log = logger.info
    system_info(log)

    # load genome and do some QC checks
    # for downstream processing lets output the original genome to train_results
    original_genome = os.path.join(res_dir, os.path.basename(args.fasta))
    if os.path.abspath(args.fasta) != os.path.abspath(original_genome):
        shutil.copyfile(args.fasta, original_genome)
    # run QC checks on the local copy (safe when input path is read-only)
    logger.info("Loading genome assembly and running QC checks")
    stats, bad_names, nuc_errors = analyzeAssemblySimple(
        original_genome, header_max=args.header_length
    )
    if len(bad_names) > 0:
        bad_string = ", ".join(bad_names)
        logger.critical(
            f"{len(bad_names)} contigs have headers that are longer than maximum of {args.header_length} characters\n{bad_string}"
        )
        raise SystemExit(1)
    if len(nuc_errors) > 0:
        bad_string = ", ".join(f"{x[0]}: {x[1]}" for x in nuc_errors)
        logger.critical(
            f"{len(nuc_errors)} contigs contain non-IUPAC characters\n{bad_string}"
        )
        raise SystemExit(1)
    logger.info(f"Genome stats:\n{json.dumps(stats, indent=2)}")

    # create filtered genome for training (remove short contigs and simplify headers)
    TrainingGenomeFasta = os.path.join(misc_dir, "genome.training.fasta")
    training_header_map, kept_count, filtered_count, kept_length, filtered_length = (
        filter_contigs_by_length(
            original_genome,
            TrainingGenomeFasta,
            min_length=args.min_contig_length,
            base="contig_",
        )
    )

    logger.info(
        f"Filtered genome for training: kept {kept_count} contigs ({kept_length:,} bp), "
        f"filtered {filtered_count} contigs ({filtered_length:,} bp) shorter than {args.min_contig_length:,} bp"
    )

    # get taxonomy information
    taxonomy = lookup_taxonomy(args.species)
    logger.info(f"Getting taxonomy information\n{json.dumps(taxonomy, indent=2)}")

    # validate and set augustus species
    if args.augustus_species:
        if not validate_augustus_species(args.augustus_species):
            logger.critical(f"Invalid Augustus species: {args.augustus_species}")
            logger.critical(
                f"Valid options are: {', '.join(sorted(augustus_species.keys()))}"
            )
            raise SystemExit(1)
        aug_species = args.augustus_species
        logger.info(f"Using user-specified Augustus species: {aug_species}")
    else:
        # choose best Augustus species; guard a missing/unresolvable taxonomy
        # (the #93/#94 taxonomy-fallback fix, applied to the Augustus path -- #60)
        aug_species = augustus_species_from_taxonomy(taxonomy, default=None)
        if aug_species is None:
            aug_species = "aspergillus_fumigatus"
            logger.warning(
                f"Could not resolve an Augustus species for '{args.species}' "
                f"(taxonomy unavailable or unrecognized); defaulting to '{aug_species}'. "
                "Ab initio gene predictions will be unreliable for a non-fungal genome."
            )
        else:
            logger.info(
                f"Choosing best Augustus species based on taxonomy: {aug_species}"
            )

    # validate and set busco lineage
    if args.busco_lineage:
        if not validate_busco_lineage(args.busco_lineage):
            logger.critical(f"Invalid BUSCO lineage: {args.busco_lineage}")
            logger.critical(
                f"Valid options are: {', '.join(sorted(busco_taxonomy.keys()))}"
            )
            raise SystemExit(1)
        busco_species = args.busco_lineage
        logger.info(f"Using user-specified BUSCO lineage: {busco_species}")
    else:
        # choose best BUSCO species; guard a missing/unresolvable taxonomy
        # (the #93/#94 fix landed in predict(), applied here too)
        busco_species = busco_lineage_from_taxonomy(taxonomy, default=None)
        if busco_species is None:
            busco_species = "fungi"
            logger.warning(
                f"Could not resolve a BUSCO lineage for species '{args.species}' "
                f"(taxonomy unavailable or unrecognized); defaulting to '{busco_species}'. "
                "BUSCO completeness scoring will be unreliable for a non-fungal genome."
            )
    # Ensure the BUSCO lineage exists under FUNANNOTATE2_DB (downloading
    # it if necessary) and capture its on-disk path for buscolite + the
    # params.json output below.
    busco_model_path = ensure_busco_lineage(busco_species, logger)

    # run buscolite on genome to get training set
    filt_train_models = os.path.join(misc_dir, "training-models.final.gff3")
    if not os.path.isfile(filt_train_models):
        if args.training_set is None:
            args.training_set = os.path.join(misc_dir, "busco_training_set.gff3")
            if not os.path.isfile(args.training_set):
                logger.info(
                    f"Choosing best busco species based on taxonomy: {busco_species}"
                )
                log("Running buscolite to generate training set using filtered genome")
                run_buscolite(
                    TrainingGenomeFasta,
                    busco_model_path,
                    args.training_set,
                    species=aug_species,
                    cpus=args.cpus,
                    log=logger,
                )
                if not checkfile(args.training_set):
                    logger.critical("BUSCOlite failed to generate training set")
                    raise SystemExit(1)
            else:
                logger.info(f"Existing BUSCO results found: {args.training_set}")
        else:
            # Map user training set contigs directly via training_header_map so
            # short-contig filtering never shifts contig_N assignments.
            train_temp = os.path.join(misc_dir, "training-set.temp.gff3")
            gff_rename_map = {v: k for k, v in training_header_map.items()}
            skipped_lines = 0
            with open(args.training_set, "r") as infile, open(train_temp, "w") as outfile:
                for line in infile:
                    if line.startswith("##FASTA"):
                        break
                    if line.startswith("#") or not line.strip():
                        outfile.write(line)
                        continue
                    cols = line.split("\t")
                    if len(cols) >= 9 and cols[0] in gff_rename_map:
                        cols[0] = gff_rename_map[cols[0]]
                        outfile.write("\t".join(cols))
                    else:
                        skipped_lines += 1
            if skipped_lines > 0:
                logger.info(
                    f"Excluded {skipped_lines} training GFF3 feature lines on filtered contigs (< {args.min_contig_length:,} bp)"
                )
            args.training_set = train_temp

        # load GFF3 training set against the filtered training genome
        raw_train_set = gff2dict(args.training_set, TrainingGenomeFasta)
        # user might pass in a training set that has other models, we only want protein coding, so filter
        train_set = {
            k: v
            for k, v in raw_train_set.items()
            if "mRNA" in v.get("type", ()) and v.get("CDS") and len(v["CDS"][0]) > 0
        }
        logger.info(
            f"Training set [{args.training_set}] loaded with {len(train_set)} gene models"
        )

        if len(train_set) == 0:
            logger.critical(
                "No gene models found in training set after contig length filtering"
            )
            raise SystemExit(1)

        # now filter training set using the filtered genome
        models4training = selectTrainingModels(
            TrainingGenomeFasta, train_set, tmpdir=misc_dir, log=logger
        )
        dict2gff3(models4training, filt_train_models)
    else:
        logger.info(f"Using existing training set: {filt_train_models}")
        models4training = trainmodels2dict(TrainingGenomeFasta, filt_train_models)

    # split into test/train sets with size limits to prevent memory issues
    total_models = len(models4training)
    if total_models < 2:
        logger.critical(
            f"Need at least 2 valid training models to split into train/test sets (got {total_models})"
        )
        raise SystemExit(1)

    max_train_models = args.max_train_models
    max_test_models = 200
    max_total_models = max_train_models + max_test_models

    # If we have too many models, subsample the best ones (already ranked by selectTrainingModels)
    if total_models > max_total_models:
        logger.info(
            f"Large training set detected ({total_models:,} models). "
            f"Subsampling to {max_total_models:,} for speed and memory considerations."
        )
        subsampled_keys = list(models4training.keys())[:max_total_models]
        models4training = {k: models4training[k] for k in subsampled_keys}
        total_models = len(models4training)

    # Reserve at least 1 test model (20% capped at max_test_models) without inflating n_test
    n_test = max(1, min(int(total_models * 0.20), max_test_models))
    n_train = min(total_models - n_test, max_train_models)
    if n_train < total_models - n_test:
        logger.info(
            f"Training set size limited to {n_train:,} models (from {total_models - n_test:,}) based on --max-train-models={max_train_models:,}."
        )

    logger.info(
        f"{total_models:,} gene models selected for training, now splitting into test [n={n_test}] and train [n={n_train}]"
    )

    test_model_keys = random.sample(list(models4training.keys()), n_test)
    test_model_keys_set = set(test_model_keys)
    available_train_keys = [
        x for x in models4training.keys() if x not in test_model_keys_set
    ]
    train_model_keys = available_train_keys[:n_train]

    test_models = {k: models4training[k] for k in test_model_keys}
    train_models = {k: models4training[k] for k in train_model_keys}
    filt_train_models_final = os.path.join(misc_dir, "training-models.train.gff3")
    dict2gff3(train_models, filt_train_models_final)

    # run augustus training functions
    logger.info("Training augustus using filtered training set")
    augustus_train = train_augustus(
        TrainingGenomeFasta,
        train_models,
        test_models,
        folder=misc_dir,
        log=logger,
        cpus=args.cpus,
        optimize=getattr(args, "optimize_augustus", False),
    )
    augustus_train["training_set"] = filt_train_models_final

    # run snap training functions
    logger.info("Training snap using filtered training set")
    snap_train = train_snap(
        TrainingGenomeFasta, train_models, test_models, folder=misc_dir, log=logger
    )
    snap_train["training_set"] = filt_train_models_final

    # run glimmerHMM training functions
    logger.info("Training glimmerHMM using filtered training set")
    glimm_train = train_glimmerhmm(
        TrainingGenomeFasta,
        train_models,
        test_models,
        folder=misc_dir,
        log=logger,
        asm_size=stats["size"],
        cpus=args.cpus,
    )
    glimm_train["training_set"] = filt_train_models_final

    # if adding more software make sure to include here
    train_data = {
        "augustus": augustus_train,
        "glimmerhmm": glimm_train,
        "snap": snap_train,
    }

    # check if genemark is installed, if so then run self training
    if which_path("gmes_petap.pl") and which_path("gmhmme3"):
        logger.info(f"Training GeneMark-ES using {args.genemark_mode} mode")
        fungus_flag = False
        if taxonomy and taxonomy.get("kingdom") == "Fungi":
            fungus_flag = True
        genemark_train = train_genemark(
            TrainingGenomeFasta,
            filt_train_models_final,
            test_models,
            folder=misc_dir,
            fungus=fungus_flag,
            cpus=args.cpus,
            log=logger,
            training_mode=args.genemark_mode,
            max_training_length=50000000,
        )
        if genemark_train.get("location"):
            genemark_train["training_set"] = (
                "self training"
                if args.genemark_mode == "unsupervised"
                else filt_train_models_final
            )
            train_data["genemark"] = genemark_train
        else:
            logger.warning("GeneMark training did not produce a valid model; skipping.")
    else:
        logger.info(
            f"GeneMark-ES not installed, skipping training: gmes_petap.pl in PATH={which_path('gmes_petap.pl')}; gmhmme3 in PATH={which_path('gmhmme3')}"
        )

    # now lets get these data together and save as parameters.json file
    name_slug = naming_slug(args.species, args.strain)
    params_json = os.path.join(res_dir, f"{name_slug}.params.json")
    tdata = {
        "name": name_slug,
        "species": args.species,
        "taxonomy": taxonomy,
        "busco-lineage": busco_model_path,
        "assembly": stats,
        "abinitio": train_data,
        "date": datetime.datetime.now(),
        "user": getpass.getuser(),
    }
    with open(params_json, "w") as outfile:
        outfile.write(json.dumps(tdata, indent=2, default=str))
    logger.info(f"Ab initio training finished: {params_json}")
    logger.info(
        "The params.json file can be passed to funannotate2 predict or installed globally with funannotate2 species"
    )

    # finish
    finishLogging(log, vars(sys.modules[__name__])["__name__"])


def run_buscolite(
    genome,
    lineage,
    output,
    species="anidulans",
    cpus=1,
    flanks=2000,
    mode="genome",
    log=None,
    summary=False,
):
    """
    Run BUSCO analysis on a genome using the specified lineage.

    This function performs a BUSCO analysis on the provided genome file using the specified
    lineage. It writes the results to an output file and optionally generates a summary file.

    Parameters:
    - genome (str): Path to the input genome file.
    - lineage (str): BUSCO lineage to use for analysis.
    - output (str): Path to the output file to write the results.
    - species (str, optional): Species to use for analysis (default is "anidulans").
    - cpus (int, optional): Number of CPUs to use for analysis (default is 1).
    - flanks (int, optional): Offset value for flanking regions (default is 2000).
    - mode (str, optional): Analysis mode (default is "genome").
    - log (logging.Logger or callable, optional): Logger object or callable (default uses module logger).
    - summary (bool or str, optional): Path to summary file to write (default is False).

    Returns:
    None
    """
    if log is None:
        log = logging.getLogger(__name__)
    d, m, stats, cfg = runbusco(
        genome,
        lineage,
        species=species,
        mode=mode,
        cpus=cpus,
        offset=flanks,
        logger=log if hasattr(log, "info") else False,
        verbosity=1,
    )
    msg = "Analysis complete:\n single-copy={}\n fragmented={}\n duplicated={}\n total={}".format(
        stats["single-copy"],
        stats["fragmented"],
        stats["duplicated"],
        stats["total"],
    )
    if hasattr(log, "info"):
        log.info(msg)
    else:
        log(msg)
    with open(output, "w") as outfile:
        gffwriter(d, outfile)
    if summary:
        with open(summary, "w") as outfile:
            summary_writer(d, m, [], cfg, outfile, mode=mode)


def _extract_flanked_model(fa, v, flank_length):
    """Extract genomic sequence +/- flank_length around a model's CDS and shifted CDS coords."""
    cds_sorted = sorted(v["CDS"][0], key=lambda x: x[0])
    cstart = max(0, cds_sorted[0][0] - flank_length)
    cend = min(len(fa[v["contig"]]), cds_sorted[-1][1] + flank_length)
    gSeq = fa[v["contig"]][cstart:cend]
    assert (cend - cstart) == len(gSeq)
    cdsCoords = [(x[0] - cstart, x[1] - cstart) for x in v["CDS"][0]]
    cdsStart = min(min(x) for x in cdsCoords)
    cdsEnd = max(max(x) for x in cdsCoords)
    assert (len(gSeq) - (cdsEnd - cdsStart)) <= 2 * flank_length
    return gSeq, cdsCoords


def count_multi_CDS_genes(indict):
    """
    Count genes with more than one CDS in a funannotate annotation dictionary.

    This function iterates over a dictionary of funannotate annotations and counts the number
    of genes that have more than one coding sequence (CDS). It returns the total number of genes
    and the number of genes with multiple CDS.

    Parameters:
    - indict (dict): A dictionary containing funannotate annotations.

    Returns:
    - tuple: A tuple containing:
      - int: Total number of genes.
      - int: Number of genes with more than one CDS.
    """
    # take funannotate annotation dictionary and return number of genes with more than one CDS
    counter = 0
    for k, v in natsorted(list(indict.items())):
        if len(v["CDS"][0]) > 1:
            counter += 1
    return len(indict), counter


def selectTrainingModels(
    genome, train_dict, tmpdir="/tmp", flank_length=1000, mult_cds_threshold=0.65, log=None
):
    """
    Filter and sort gene models from a GFF3 file based on completeness, non-overlapping nature, and number of exons.

    This function processes gene models from a GFF3 file, ensuring they are complete and non-overlapping.
    It sorts the models by the number of exons, preferring those with more exons. The function also
    performs a pairwise DIAMOND search to ensure gene model uniqueness and returns a dictionary of
    filtered and sorted gene models.

    Parameters:
    - genome (str): Path to the genome file in FASTA format.
    - train_dict (dict): A dictionary containing gene models from a GFF3 file.
    - tmpdir (str, optional): Temporary directory for intermediate files (default is "/tmp").
    - flank_length (int, optional): Length of flanking regions to include (default is 1000).
    - mult_cds_threshold (float, optional): Threshold for ratio of multi-CDS genes (default is 0.65).

    Returns:
    - dict: A dictionary of filtered and sorted gene models ready for training.
    """

    def _sortDictCDS(d):
        return len(d[1]["CDS"][0])

    def _sortDict(d):
        return (d[1]["contig"], d[1]["location"][0])

    active_log = log or globals().get("logger") or logging.getLogger(__name__)

    # check number of multi-cds genes
    countGenes, countGenesCDS = count_multi_CDS_genes(train_dict)
    if countGenes == 0:
        return {}
    active_log.debug(f"{countGenes} training set genes; {countGenesCDS} have multi-CDS")

    # calculate ratio of multi-CDS genes
    multiCDSratio = countGenesCDS / countGenes
    multiCDScheck = multiCDSratio >= mult_cds_threshold
    if multiCDScheck:
        active_log.debug(
            f"multi-CDS ratio is high ({multiCDSratio:.2f}), filtering out single-CDS genes for training"
        )

    proteins = os.path.join(tmpdir, "training-set.proteins.fa")
    augdmnddb = os.path.join(tmpdir, "training-set.dmnd")
    augblastout = os.path.join(tmpdir, "training-set.self.blast.txt")

    candidates = {}
    exon_counts = {}
    with open(proteins, "w") as protout:
        for k, v in natsorted(list(train_dict.items())):
            prot = v.get("protein", [""])[0] if v.get("protein") else ""
            cds = v.get("CDS", [[]])[0] if v.get("CDS") else []
            if not (prot and prot.startswith("M") and prot.endswith("*") and cds):
                continue
            if multiCDScheck and len(cds) <= 1:
                continue
            candidates[k] = v
            exon_counts[k] = len(cds)
            protout.write(f">{k}\n{softwrap(prot)}\n")

    if not candidates:
        active_log.warning("0 models passed completeness/multi-CDS filters for training")
        return {}

    # make sure gene models are unique, so do pairwise diamond search @ 80% identity
    cmd = ["diamond", "makedb", "--in", proteins, "--db", augdmnddb]
    runSubprocess(cmd, active_log, only_failed=True)
    cmd = [
        "diamond",
        "blastp",
        "--query",
        proteins,
        "--db",
        augdmnddb,
        "--more-sensitive",
        "-o",
        augblastout,
        "-f",
        "6",
        "qseqid",
        "sseqid",
        "pident",
        "--query-cover",
        "80",
        "--subject-cover",
        "80",
        "--id",
        "80",
        "--no-self-hits",
    ]
    runSubprocess(cmd, active_log, only_failed=True)

    blast_results = []
    with open(augblastout, "r") as blast:
        for line in blast:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 2:
                continue
            qid, sid = parts[0], parts[1]
            if qid not in exon_counts or sid not in exon_counts:
                continue
            blast_results.append((qid, exon_counts[qid], sid, exon_counts[sid]))

    sortedBlast = natsorted(blast_results, key=lambda x: x[1], reverse=True)
    blastignore = set()
    for qid, q_exons, sid, s_exons in sortedBlast:
        if qid in blastignore or sid in blastignore:
            continue
        if q_exons >= s_exons:
            blastignore.add(sid)
        else:
            blastignore.add(qid)
    active_log.debug("{:,} models fail blast identity threshold".format(len(blastignore)))

    # Greedy non-overlapping selection: prefer higher exon counts in each overlap cluster
    accepted_inter = defaultdict(InterLap)
    GenesPass = {}
    surviving = [
        (k, v) for k, v in candidates.items() if k not in blastignore
    ]
    surviving.sort(key=lambda item: (-len(item[1]["CDS"][0]), item[0]))
    for k, v in surviving:
        loc = sorted((v["location"][0], v["location"][1]))
        if loc in accepted_inter[v["contig"]]:
            continue
        GenesPass[k] = v
        accepted_inter[v["contig"]].add((loc[0], loc[1]))

    # Sort final selected models: by exon count descending if multiCDScheck, else by location
    if multiCDScheck:
        sGenes = sorted(iter(GenesPass.items()), key=_sortDictCDS, reverse=True)
    else:
        sGenes = sorted(iter(GenesPass.items()), key=_sortDict)
    sortedGenes = OrderedDict(sGenes)
    active_log.info(
        "{:,} of {:,} models pass training parameters".format(
            len(sortedGenes), len(train_dict)
        )
    )
    # Normalize names and preserve ranking order (do NOT re-sort alphabetically!)
    fa = fasta2dict(genome)
    final = OrderedDict()
    for i, (k, v) in enumerate(sortedGenes.items()):
        gene_name = "g_" + str(i + 1)
        v["ids"] = [gene_name + "-T1"]
        gSeq, cdsCoords = _extract_flanked_model(fa, v, flank_length)
        v["train_dna"] = gSeq
        v["train_coords"] = cdsCoords
        final[gene_name] = v

    return final


def trainmodels2dict(genome, models, flank_length=1000):
    """
    Parse existing gene models and return a modified dictionary with flanking sequences.

    This function processes gene models from a GFF3 file and a genome FASTA file. It extracts
    sequences with specified flanking regions for each gene model, ensuring they are not pseudogenes
    or non-coding RNAs. The function returns a dictionary with the modified gene models, including
    the extracted sequences and coordinates.

    Parameters:
    - genome (str): Path to the input genome file in FASTA format.
    - models (str): Path to the input gene models file in GFF3 format.
    - flank_length (int, optional): Length of flanking sequences to include (default is 1000).

    Returns:
    - dict: A dictionary containing modified gene models with flanking sequences and coordinates.
    """
    fa = fasta2dict(genome)
    Genes = gff2dict(models, genome)
    final = {}
    for k, v in Genes.items():
        if v["pseudo"] is True or "ncRNA" in v["type"]:
            continue
        if not v.get("CDS") or not v["CDS"][0]:
            continue
        gSeq, cdsCoords = _extract_flanked_model(fa, v, flank_length)
        v["train_dna"] = gSeq
        v["train_coords"] = cdsCoords
        final[k] = v
    return final
