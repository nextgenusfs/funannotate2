import copy
import json
import os
import re
import shutil
import sys
import time
from collections import OrderedDict

from gfftk.convert import _dict2proteins, _dict2transcripts
from gfftk.fasta import fasta2lengths
from gfftk.genbank import dict2tbl, table2asn, tbl2dict
from gfftk.gff import dict2gff3, gff2dict
from gfftk.stats import annotation_stats

from .config import busco_taxonomy
from .log import finishLogging, startLogging, system_info
from .name_cleaner import (
    NameCleaner,
    write_new_valid_annotations,
    write_problematic_annotations,
)
from .search import (
    busco2tsv,
    busco_search,
    dbcan2tsv,
    dbcan_search,
    digitize_sequences,
    merops2tsv,
    merops_blast,
    parse_annotations,
    pfam2tsv,
    pfam_search,
    swissprot2tsv,
    swissprot_blast,
)
from .utilities import (
    busco_lineage_from_taxonomy,
    checkfile,
    create_directories,
    create_tmpdir,
    ensure_busco_lineage,
    find_files,
    load_json,
    lookup_taxonomy,
    naming_slug,
    resolve_annotation_key,
    validate_busco_lineage,
)


def _report_parsing_errors(parse_errors, logger):
    """
    Report parsing errors for annotation files in a user-friendly format.

    Parameters:
    - parse_errors (dict): Dictionary containing parsing error information
    - logger: Logger instance for reporting errors
    """
    file_path = parse_errors.get("file", "Unknown file")

    # Report file-level errors
    if "file_error" in parse_errors:
        logger.error(f"Failed to read annotation file: {file_path}")
        logger.error(f"Error: {parse_errors['file_error']}")
        return

    # Report parsing statistics
    total_lines = parse_errors.get("total_lines", 0)
    parsed_lines = parse_errors.get("parsed_lines", 0)
    malformed_lines = parse_errors.get("malformed_lines", [])
    empty_lines = parse_errors.get("empty_lines", 0)
    comment_lines = parse_errors.get("comment_lines", 0)

    if malformed_lines:
        logger.warning(f"Parsing issues found in annotation file: {file_path}")
        logger.warning(
            f"Total lines: {total_lines}, Successfully parsed: {parsed_lines}"
        )
        logger.warning(
            f"Skipped: {len(malformed_lines)} malformed, {empty_lines} empty, {comment_lines} comment lines"
        )

        # Report details for first few malformed lines
        max_errors_to_show = 5
        logger.warning(
            f"First {min(len(malformed_lines), max_errors_to_show)} malformed lines:"
        )

        for error_info in malformed_lines[:max_errors_to_show]:
            line_num = error_info.get("line_number", "Unknown")
            line_content = error_info.get("line_content", "")
            error_msg = error_info.get("error", "Unknown error")

            # Truncate very long lines for display
            if len(line_content) > 100:
                line_content = line_content[:97] + "..."

            logger.warning(f"  Line {line_num}: {error_msg}")
            logger.warning(f"    Content: '{line_content}'")

        if len(malformed_lines) > max_errors_to_show:
            remaining = len(malformed_lines) - max_errors_to_show
            logger.warning(f"  ... and {remaining} more malformed lines")

        logger.warning(
            "Consider fixing the annotation file format or contact the tool provider"
        )
    elif empty_lines > 0 or comment_lines > 0:
        logger.info(
            f"Annotation file {file_path}: skipped {empty_lines} empty and {comment_lines} comment lines"
        )


def _report_parsing_summary(parsing_errors, logger):
    """
    Report a summary of all parsing errors encountered during annotation processing.

    Parameters:
    - parsing_errors (list): List of parsing error dictionaries
    - logger: Logger instance for reporting errors
    """
    if not parsing_errors:
        return

    total_files_with_errors = len(parsing_errors)
    total_malformed_lines = sum(
        len(pe.get("malformed_lines", [])) for pe in parsing_errors
    )
    total_parsed_lines = sum(pe.get("parsed_lines", 0) for pe in parsing_errors)
    files_with_file_errors = sum(1 for pe in parsing_errors if "file_error" in pe)

    logger.warning("=" * 60)
    logger.warning("ANNOTATION FILE PARSING SUMMARY")
    logger.warning("=" * 60)
    logger.warning(f"Files processed with parsing issues: {total_files_with_errors}")

    if files_with_file_errors > 0:
        logger.warning(f"Files that could not be read: {files_with_file_errors}")

    if total_malformed_lines > 0:
        logger.warning(f"Total malformed lines skipped: {total_malformed_lines}")
        logger.warning(f"Total lines successfully parsed: {total_parsed_lines}")

        logger.warning("\nFiles with parsing issues:")
        for pe in parsing_errors:
            if pe.get("malformed_lines") or "file_error" in pe:
                file_path = pe.get("file", "Unknown file")
                if "file_error" in pe:
                    logger.warning(f"  {file_path}: FILE ERROR - {pe['file_error']}")
                else:
                    malformed_count = len(pe.get("malformed_lines", []))
                    parsed_count = pe.get("parsed_lines", 0)
                    logger.warning(
                        f"  {file_path}: {malformed_count} malformed lines, {parsed_count} parsed successfully"
                    )

    logger.warning("\nRecommendations:")
    logger.warning(
        "1. Check annotation files are properly formatted (3 tab-separated columns)"
    )
    logger.warning("2. Ensure no extra spaces, missing tabs, or empty columns")
    logger.warning("3. Contact the annotation tool provider if issues persist")
    logger.warning("=" * 60)


def _sortDict(d):
    return (d[1]["location"][0], d[1]["location"][1])


def annotate(args):
    # parse the input and get files that you need
    taxonomy = None
    if args.input_dir:
        if os.path.isdir(args.input_dir):
            predict_dir = os.path.join(args.input_dir, "predict_results")
            if os.path.isdir(predict_dir):
                if not args.fasta:
                    fasta_files = find_files(predict_dir, ".fasta")
                    if len(fasta_files) == 1:
                        args.fasta = os.path.abspath(fasta_files[0])
                # Only auto-discover TBL/GFF3 when neither was explicitly provided
                if not args.tbl and not args.gff3:
                    tbl_files = find_files(predict_dir, ".tbl")
                    if len(tbl_files) == 1:
                        args.tbl = os.path.abspath(tbl_files[0])
                    gff_files = find_files(predict_dir, ".gff3")
                    if len(gff_files) == 1:
                        args.gff3 = os.path.abspath(gff_files[0])
                summaryjson = find_files(predict_dir, "summary.json")
                if len(summaryjson) == 1:
                    predict_json = load_json(summaryjson[0])
                    taxonomy = predict_json.get("taxonomy")
                    if not args.species:
                        args.species = predict_json.get("species")
                    if not args.strain:
                        args.strain = predict_json.get("strain")
            else:
                sys.stderr.write(
                    f"WARNING: predict_results directory not found in {args.input_dir}\n"
                )
            if not args.out:
                args.out = args.input_dir
        else:
            sys.stderr.write("ERROR: -i,--input-dir is not a directory\n")
            raise SystemExit(1)
    if not args.fasta:
        sys.stderr.write(
            "ERROR: -f,--fasta is required if not passing an existing funannotate2 --input-dir \n"
        )
        raise SystemExit(1)
    if not args.tbl and not args.gff3:
        sys.stderr.write(
            "ERROR: annotation required [-t,--tbl or -g,--gff3] if not passing an existing funannotate2 --input-dir \n"
        )
        raise SystemExit(1)
    if not args.out:
        sys.stderr.write(
            "ERROR: -o,--out is required if not passing an existing funannotate2 --input-dir \n"
        )
        raise SystemExit(1)
    if not args.species:
        sys.stderr.write(
            "ERROR: -s,--species is required if not provided by --input-dir summary.json\n"
        )
        raise SystemExit(1)

    # create output directories
    misc_dir, res_dir, log_dir = create_directories(args.out, base="annotate")

    # start logger
    logger = startLogging(logfile=os.path.join(log_dir, "funannotate-annotate.log"))
    log = logger.info
    system_info(log)

    # log the parsed input files
    if args.input_dir:
        logger.info(
            f"Parsed input files from --input-dir {args.input_dir}\n  --fasta {args.fasta}\n  --tbl {args.tbl}\n  --gff3 {args.gff3}\n  --out {args.out}"
        )

    # create a tmpdir for intermediate files (cleaned up in finally)
    tmp_dir = create_tmpdir(args.tmpdir, base="annotate")
    logger.info(f"temporary files located in: {tmp_dir}")
    try:
        return _run_annotate_body(
            args, taxonomy, logger, log, misc_dir, res_dir, log_dir, tmp_dir
        )
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)
        finishLogging(log, __name__)


def _run_annotate_body(
    args, taxonomy, logger, log, misc_dir, res_dir, log_dir, tmp_dir
):
    # we need to get the protein sequences and gene models in Genes object
    if args.tbl:
        Genes, parse_errors = tbl2dict(args.tbl, args.fasta)
        if len(parse_errors) > 0:
            logger.warning(
                f"There were {len(parse_errors)} error(s) parsing the TBL annotation file:\n"
                + "\n".join(str(e) for e in parse_errors[:10])
            )
    elif args.gff3:
        Genes = gff2dict(args.gff3, args.fasta)

    # Get genome stats from the annotation
    genome_stats_data = annotation_stats(Genes)
    logger.info("Parsed genome stats:")
    logger.info(f"\n{json.dumps(genome_stats_data, indent=2)}")
    Proteins = os.path.join(misc_dir, "proteome.fasta")

    # Write protein sequences
    _dict2proteins(Genes, output=Proteins, strip_stop=True)

    pfam_all = os.path.join(misc_dir, "pfam.results.json")
    pfam_annots = os.path.join(misc_dir, "annotations.pfam.tsv")
    dbcan_all = os.path.join(misc_dir, "dbcan.results.json")
    dbcan_annots = os.path.join(misc_dir, "annotations.dbcan.tsv")

    # Lazily digitize proteome only when at least one pyhmmer search needs to run
    digital_seqs = None
    if not checkfile(pfam_annots) or not checkfile(dbcan_annots):
        digital_seqs = digitize_sequences(Proteins)

    # run Pfam mapping
    if not checkfile(pfam_annots):
        logger.info("Annotating proteome with pyhmmer against the Pfam-A database")
        start = time.time()
        pfam = pfam_search(digital_seqs, cpus=args.cpus)
        end = time.time()
        if pfam is None:
            logger.warning(
                "Pfam-A database not found in FUNANNOTATE2_DB; skipping Pfam search"
            )
            pfam_dict = {}
        else:
            logger.info(
                f"Pfam-A search resulted in {len(pfam)} hits and finished in {round(end - start, 2)} seconds"
            )
            pfam_dict = pfam2tsv(pfam, pfam_all, pfam_annots)
    else:
        pfam_dict, _ = parse_annotations(pfam_annots)
        logger.info(
            f"Existing Pfam-A results found, loaded annotations for {len(pfam_dict)} gene models"
        )

    # now lets try dbCAN with same method
    if not checkfile(dbcan_annots):
        logger.info(
            "Annotating proteome with pyhmmer against the dbCAN (CAZyme) database"
        )
        start = time.time()
        dbcan = dbcan_search(digital_seqs, cpus=args.cpus)
        end = time.time()
        if dbcan is None:
            logger.warning(
                "dbCAN database not found in FUNANNOTATE2_DB; skipping dbCAN search"
            )
            dbcan_dict = {}
        else:
            logger.info(
                f"dbCAN search resulted in {len(dbcan)} hits and finished in {round(end - start, 2)} seconds"
            )
            dbcan_dict = dbcan2tsv(dbcan, dbcan_all, dbcan_annots)
    else:
        dbcan_dict, _ = parse_annotations(dbcan_annots)
        logger.info(
            f"Existing dbCAN results found, loaded annotations for {len(dbcan_dict)} gene models"
        )
    digital_seqs = None

    # diamond based routines below
    swiss_all = os.path.join(misc_dir, "uniprot-swissprot.results.json")
    swiss_annots = os.path.join(misc_dir, "annotations.uniprot-swissprot.tsv")
    if not checkfile(swiss_annots):
        logger.info(
            "Annotating proteome with diamond against the UniProtKB/Swiss-Prot database"
        )
        start = time.time()
        swiss = swissprot_blast(Proteins, cpus=args.cpus, tmpdir=tmp_dir)
        end = time.time()
        if swiss is None:
            logger.warning(
                "UniProtKB/Swiss-Prot database not found in FUNANNOTATE2_DB; skipping Swiss-Prot search"
            )
            swiss_dict = {}
        else:
            logger.info(
                f"UniProtKB/Swiss-Prot search resulted in {len(swiss)} hits and finished in {round(end - start, 2)} seconds"
            )
            swiss_dict = swissprot2tsv(swiss, swiss_all, swiss_annots)
    else:
        swiss_dict, _ = parse_annotations(swiss_annots)
        logger.info(
            f"Existing UniProtKB/Swiss-Prot results found, loaded annotations for {len(swiss_dict)} gene models"
        )

    # merops
    merops_all = os.path.join(misc_dir, "merops.results.json")
    merops_annots = os.path.join(misc_dir, "annotations.merops.tsv")
    if not checkfile(merops_annots):
        logger.info(
            "Annotating proteome with diamond against the MEROPS protease database"
        )
        start = time.time()
        merops = merops_blast(Proteins, cpus=args.cpus, tmpdir=tmp_dir)
        end = time.time()
        if merops is None:
            logger.warning(
                "MEROPS database not found in FUNANNOTATE2_DB; skipping MEROPS search"
            )
            merops_dict = {}
        else:
            logger.info(
                f"MEROPS search resulted in {len(merops)} hits and finished in {round(end - start, 2)} seconds"
            )
            merops_dict = merops2tsv(merops, merops_all, merops_annots)
    else:
        merops_dict, _ = parse_annotations(merops_annots)
        logger.info(
            f"Existing MEROPS results found, loaded annotations for {len(merops_dict)} gene models"
        )

    # busco proteome analysis
    busco_all = os.path.join(misc_dir, "busco.results.json")
    busco_annots = os.path.join(misc_dir, "annotations.busco.tsv")
    if not checkfile(busco_annots):
        if not taxonomy:
            # get taxonomy information
            taxonomy = lookup_taxonomy(args.species)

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
        # Ensure the BUSCO lineage is available under BUSCO_DOWNLOAD_PATH,
        # falling back to FUNANNOTATE2_DB if BUSCO_DOWNLOAD_PATH is not set,
        # downloading it if needed. In dockerized usage the lineage from a
        # previous train/predict run is gone when annotate starts in a fresh
        # container, so this guards against the cryptic "<path> is not a
        # directory" failure from buscolite further down.
        busco_model_path = ensure_busco_lineage(busco_species, logger)

        # run busco proteome screen
        logger.info(
            f"BUSCOlite [conserved ortholog] search using {busco_species} models"
        )
        start = time.time()
        busco_results = busco_search(
            Proteins, busco_model_path, cpus=args.cpus, logger=logger
        )
        end = time.time()
        busco_dict = busco2tsv(busco_results, busco_model_path, busco_all, busco_annots)
        logger.info(
            f"BUSCOlite search resulted in {len(busco_dict)} hits and finished in {round(end - start, 2)} seconds"
        )
    else:
        busco_dict, _ = parse_annotations(busco_annots)
        logger.info(
            f"Existing BUSCOlite results found, loaded annotations for {len(busco_dict)} gene models"
        )

    # load any annotations from cli and merge rest of annotations
    all_annotations = [pfam_dict, dbcan_dict, swiss_dict, merops_dict, busco_dict]
    # we need to look for any additional annotations that might be added by f2a
    annots_in_dir = sorted(
        find_files(misc_dir, ".annotations.txt")
        + find_files(misc_dir, ".annotations.tsv")
    )
    parsing_errors = []
    seen_annot_files = set()
    for annotfile in annots_in_dir:
        abs_annot = os.path.abspath(annotfile)
        if abs_annot in seen_annot_files:
            continue
        seen_annot_files.add(abs_annot)
        a, parse_errors = parse_annotations(annotfile)
        logger.info(f"Loaded {len(a)} annotations from {annotfile}")

        # Report parsing errors if any
        if parse_errors["malformed_lines"] or "file_error" in parse_errors:
            parsing_errors.append(parse_errors)
            _report_parsing_errors(parse_errors, logger)

        all_annotations.append(a)
    if args.annotations:
        for annotfile in args.annotations:
            abs_annot = os.path.abspath(annotfile)
            if abs_annot in seen_annot_files:
                continue
            seen_annot_files.add(abs_annot)
            a, parse_errors = parse_annotations(annotfile)
            logger.info(f"Loaded {len(a)} annotations from {annotfile}")

            # Report parsing errors if any
            if parse_errors["malformed_lines"] or "file_error" in parse_errors:
                parsing_errors.append(parse_errors)
                _report_parsing_errors(parse_errors, logger)

            all_annotations.append(a)

    # merge annotations into the gene/funannotate dictionary
    merged = {}
    sources = {}
    for annot in all_annotations:
        for g, f in annot.items():
            if g not in merged:
                merged[g] = {k: list(v) for k, v in f.items()}
                for key in f:
                    sources[key] = sources.get(key, 0) + 1
            else:
                for key, value in f.items():
                    if key not in merged[g]:
                        merged[g][key] = list(value)
                    else:
                        for item in value:
                            if item not in merged[g][key]:
                                merged[g][key].append(item)
                    sources[key] = sources.get(key, 0) + 1
    logger.info(f"Found functional annotation for {len(merged)} gene models")
    logger.info(f"Annotation sources: {sources}")

    # Clean gene names and product descriptions using the curated database
    logger.info("Cleaning gene names and product descriptions using curated database")
    if args.curated_names:
        logger.info(f"Using custom annotations from {args.curated_names}")
        name_cleaner = NameCleaner(custom_file=args.curated_names)
    else:
        name_cleaner = NameCleaner()

    # Write problematic annotations to file for manual curation (reuse NameCleaner)
    problematic_file = os.path.join(res_dir, "Gene2Products.need-curating.txt")
    num_problematic = write_problematic_annotations(
        merged, problematic_file, cleaner=name_cleaner
    )
    if num_problematic > 0:
        logger.info(
            f"Found {num_problematic} problematic gene names/products that need manual curation"
        )
        logger.info(f"See {problematic_file} for details")

    # Write new valid annotations to file for potential addition to curated database
    new_valid_file = os.path.join(res_dir, "Gene2Products.new-valid.txt")
    num_new_valid = write_new_valid_annotations(
        merged, new_valid_file, cleaner=name_cleaner
    )
    if num_new_valid > 0:
        logger.info(
            f"Found {num_new_valid} new valid gene names/products that could be added to the curated database"
        )
        logger.info(f"See {new_valid_file} for details")

    # First, clean the merged annotations
    cleaned_merged = {}
    for gene_id, annot in merged.items():
        cleaned_annot = name_cleaner.process_annotation(annot, gene_id=gene_id)
        cleaned_merged[gene_id] = cleaned_annot

    def _merge_unique(target_list, new_values):
        for item in new_values:
            if item not in target_list:
                target_list.append(item)

    # Merge functional annotations into deep copies of Genes (never overwrite existing values)
    Annotation = {}
    for k, v in Genes.items():
        n = copy.deepcopy(v)
        n_ids = len(n["ids"])
        for i, x in enumerate(n["ids"]):
            fa_sources = []
            if x in cleaned_merged:
                fa_sources.append(cleaned_merged[x])
            if k in cleaned_merged and k != x:
                fa_sources.append(cleaned_merged[k])
            if fa_sources:
                fa = {}
                for src in fa_sources:
                    for fk, fv in src.items():
                        if fk not in fa:
                            fa[fk] = list(fv) if isinstance(fv, list) else fv
                        elif isinstance(fa[fk], list) and isinstance(fv, list):
                            _merge_unique(fa[fk], fv)
                if fa.get("product"):
                    if "product" not in n or len(n["product"]) < n_ids:
                        n["product"] = n.get("product", []) + [None] * (
                            n_ids - len(n.get("product", []))
                        )
                    n["product"][i] = fa["product"][0]
                if fa.get("db_xref"):
                    if "db_xref" not in n or len(n["db_xref"]) < n_ids:
                        n["db_xref"] = n.get("db_xref", []) + [
                            [] for _ in range(n_ids - len(n.get("db_xref", [])))
                        ]
                    _merge_unique(n["db_xref"][i], fa["db_xref"])
                if fa.get("name"):
                    if "gene_synonym" not in n or not isinstance(n["gene_synonym"], list):
                        n["gene_synonym"] = []
                    if not n.get("name"):
                        n["name"] = fa["name"][0]
                        _merge_unique(n["gene_synonym"], fa["name"][1:])
                    else:
                        extra = [nm for nm in fa["name"] if nm != n["name"]]
                        _merge_unique(n["gene_synonym"], extra)
                if fa.get("note"):
                    if "note" not in n or len(n["note"]) < n_ids:
                        n["note"] = n.get("note", []) + [
                            [] for _ in range(n_ids - len(n.get("note", [])))
                        ]
                    _merge_unique(n["note"][i], fa["note"])
                ec_key = resolve_annotation_key(fa, "EC_number")
                if ec_key is not None:
                    ec_target = (
                        "EC_number"
                        if "EC_number" in n or "ec_number" not in n
                        else "ec_number"
                    )
                    if ec_target not in n or len(n[ec_target]) < n_ids:
                        n[ec_target] = n.get(ec_target, []) + [
                            [] for _ in range(n_ids - len(n.get(ec_target, [])))
                        ]
                    combined_ec = []
                    for key_variant in ("EC_number", "ec_number"):
                        if key_variant in fa and isinstance(fa[key_variant], list):
                            _merge_unique(combined_ec, fa[key_variant])
                    if not combined_ec and isinstance(fa[ec_key], list):
                        _merge_unique(combined_ec, fa[ec_key])
                    _merge_unique(n[ec_target][i], combined_ec)
                go_key = resolve_annotation_key(fa, "go_terms")
                if go_key is not None:
                    if "go_terms" not in n or len(n["go_terms"]) < n_ids:
                        n["go_terms"] = n.get("go_terms", []) + [
                            [] for _ in range(n_ids - len(n.get("go_terms", [])))
                        ]
                    raw_go = []
                    for key_variant in ("go_terms", "go_term"):
                        if key_variant in fa and isinstance(fa[key_variant], list):
                            _merge_unique(raw_go, fa[key_variant])
                    if not raw_go and isinstance(fa[go_key], list):
                        _merge_unique(raw_go, fa[go_key])
                    normalized_go = []
                    for item in raw_go:
                        m = re.search(r"GO:\d+", str(item))
                        normalized_go.append(m.group(0) if m else item)
                    _merge_unique(n["go_terms"][i], normalized_go)
        Annotation[k] = n

    logger.info("Converting to GenBank format")
    finalTBL = os.path.join(res_dir, f"{naming_slug(args.species, args.strain)}.tbl")
    sGenes = sorted(iter(Annotation.items()), key=_sortDict)
    sortedGenes = OrderedDict(sGenes)
    scaff2genes = {}
    for k, v in list(sortedGenes.items()):
        scaff2genes.setdefault(v["contig"], []).append(k)
    scaffLen = fasta2lengths(args.fasta)
    seq_center = getattr(args, "seq_center", "FUN2")
    seq_ref = getattr(args, "seq_ref", "1")
    trans_table = getattr(args, "translation_table", 1)
    errors, _, _, _ = dict2tbl(
        sortedGenes,
        scaff2genes,
        scaffLen,
        seq_center,
        seq_ref,
        [],
        output=finalTBL,
        annotations=True,
        external=True,
    )
    if len(errors) > 0:
        logger.warning(
            "Errors detected in creation of TBL file:\n{}".format("\n".join(errors))
        )
    finalGBK = os.path.join(res_dir, f"{naming_slug(args.species, args.strain)}.gbk")
    table2asn(
        finalTBL,
        args.fasta,
        organism=args.species,
        strain=args.strain,
        tmpdir=misc_dir,
        table=trans_table,
        cleanup=False,
        output=finalGBK,
    )

    finalGFF3 = os.path.join(res_dir, f"{naming_slug(args.species, args.strain)}.gff3")
    finalProteins = os.path.join(
        res_dir, f"{naming_slug(args.species, args.strain)}.proteins.fa"
    )
    finalTranscripts = os.path.join(
        res_dir, f"{naming_slug(args.species, args.strain)}.transcripts.fa"
    )
    finalFA = os.path.join(res_dir, f"{naming_slug(args.species, args.strain)}.fasta")
    finalSummary = os.path.join(
        res_dir, f"{naming_slug(args.species, args.strain)}.summary.json"
    )

    logger.info("Writing rest of the output annotation files")
    dict2gff3(sortedGenes, output=finalGFF3)
    _dict2proteins(sortedGenes, output=finalProteins, strip_stop=True)
    _dict2transcripts(sortedGenes, output=finalTranscripts)

    if not (os.path.exists(finalFA) and os.path.samefile(args.fasta, finalFA)):
        shutil.copy2(args.fasta, finalFA)

    stats = annotation_stats(sortedGenes)
    with open(finalSummary, "w") as f:
        json.dump(stats, f, indent=4)

    logger.info("Annotation Summary:")
    logger.info(f"\n{json.dumps(stats, indent=2)}")

    if parsing_errors:
        _report_parsing_summary(parsing_errors, logger)
