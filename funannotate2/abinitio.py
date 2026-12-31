import errno
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import uuid
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pyfastx
from gfftk.fasta import fasta2dict, softwrap
from gfftk.gff import dict2gff3, gff2dict, gtf2dict, validate_models
from natsort import natsorted

from .config import env
from .genbank import gff3_to_gbio
from .interlap import InterLap
from .utilities import (
    checkfile,
    execute,
    print_table,
    readBlocks,
    runSubprocess,
    which_path,
)


# Track whether the gmhmme3 license banner has been logged this run.
# gmhmme3 prints a multi-line banner to both stdout and stderr on every
# invocation, which pollutes the log file when called once per contig.
_GENEMARK_BANNER_LOGGED = False

_GENEMARK_BANNER_MARKERS = (
    "GeneMark.hmm eukaryotic",
    "days remaining in the license period",
)


def _genemark_output_filter(log, stdout, stderr):
    """runSubprocess output_filter for gmhmme3.

    Logs the license banner at most once per Python process; forwards any
    other (non-banner) content to log.debug so real warnings/errors are kept.
    """
    global _GENEMARK_BANNER_LOGGED

    def split_banner(text):
        if not text:
            return "", ""
        banner_lines = []
        other_lines = []
        for line in text.splitlines():
            if any(m in line for m in _GENEMARK_BANNER_MARKERS):
                banner_lines.append(line)
            else:
                other_lines.append(line)
        return "\n".join(banner_lines), "\n".join(l for l in other_lines if l.strip())

    out_banner, out_other = split_banner(stdout)
    err_banner, err_other = split_banner(stderr)

    if not _GENEMARK_BANNER_LOGGED:
        banner = out_banner or err_banner
        if banner and hasattr(log, "debug"):
            log.debug(banner)
        if banner:
            _GENEMARK_BANNER_LOGGED = True

    if hasattr(log, "debug"):
        if out_other:
            log.debug(out_other)
        if err_other:
            log.debug(err_other)


class reversor:
    def __init__(self, obj):
        self.obj = obj

    def __eq__(self, other):
        return other.obj == self.obj

    def __lt__(self, other):
        return other.obj < self.obj


def run_trnascan(genome, predictions, cpus=1, folder="/tmp", log=sys.stderr.write):
    """
    Run tRNAscan-SE to predict tRNA genes in a genome and convert the results to GFF3 format.

    This function processes the genome file to predict tRNA genes, filters predictions based on length, and writes the results in GFF3 format.

    Args:
        genome (str): Path to the input genome file.
        predictions (str): Path to save the predicted tRNA genes in GFF3 format.
        cpus (int, optional): Number of CPUs to use for prediction. Defaults to 1.
        folder (str, optional): Temporary folder to store intermediate files. Defaults to '/tmp'.
        log (function, optional): Logger function for debug and error messages. Defaults to sys.stderr.write.

    Returns:
        int: Returns 0 if successful.
    """

    def _trnaraw2gff3(raw, gff3):
        """
        Sequence   		tRNA   	Bounds 	tRNA	Anti	Intron Bounds	Inf
        Name       	tRNA #	Begin  	End    	Type	Codon	Begin	End	Score	Note
        --------   	------	-----  	------ 	----	-----	-----	----	------	------
        scaffold_1 	1	661826 	661896 	Gly	GCC	0	0	64.0
        scaffold_1 	2	1175981	1176054	Ile	AAT	0	0	74.0
        scaffold_1 	3	1306530	1306629	Ser	TGA	1306567	1306585	66.8
        scaffold_1 	4	1343311	1343240	iMet	CAT	0	0	69.3
        scaffold_1 	5	1331666	1331595	Gly	CCC	0	0	47.0
        scaffold_1 	6	1225093	1225001	Ser	CGA	1225056	1225045	73.4
        scaffold_1 	7	1078648	1078577	Ala	AGC	0	0	68.8
        """
        with open(gff3, "w") as outfile:
            outfile.write("##gff-version 3\n")
            with open(raw, "r") as infile:
                data = infile.readlines()
            tdata = [[x.strip() for x in d.rstrip().split("\t")] for d in data[3:]]
            for i, pred in enumerate(tdata):
                if len(pred) < 9:
                    continue
                feature = "gene"
                (
                    contig,
                    n,
                    start,
                    end,
                    t_type,
                    anticodon,
                    intron_start,
                    intron_end,
                    score,
                ) = pred[:9]
                if len(pred) >= 10 and "pseudo" in pred[9].lower():
                    feature = "pseudogene"
                start = int(start)
                end = int(end)
                intron_start = int(intron_start)
                intron_end = int(intron_end)
                gene_name = f"{t_type}_{i + 1}"
                trna_name = f"{gene_name}_tRNA"
                product = f"tRNA-{t_type}"
                note = f"Predicted {anticodon} anticodon"
                if start < end:
                    strand = "+"
                    outfile.write(
                        f"{contig}\ttRNAScan-SE\t{feature}\t{start}\t{end}\t{score}\t{strand}\t.\tID={gene_name};\n"
                    )
                    outfile.write(
                        f"{contig}\ttRNAScan-SE\ttRNA\t{start}\t{end}\t{score}\t{strand}\t.\tID={trna_name};Parent={gene_name};product={product};note={note};\n"
                    )
                    if intron_start > 0 and intron_end > 0 and start <= intron_start - 1 and intron_end + 1 <= end:
                        outfile.write(
                            f"{contig}\ttRNAScan-SE\texon\t{start}\t{intron_start - 1}\t.\t{strand}\t.\tID={trna_name}.exon1;Parent={trna_name};\n"
                        )
                        outfile.write(
                            f"{contig}\ttRNAScan-SE\texon\t{intron_end + 1}\t{end}\t.\t{strand}\t.\tID={trna_name}.exon2;Parent={trna_name};\n"
                        )
                    else:
                        outfile.write(
                            f"{contig}\ttRNAScan-SE\texon\t{start}\t{end}\t.\t{strand}\t.\tID={trna_name}.exon1;Parent={trna_name};\n"
                        )
                else:
                    strand = "-"
                    outfile.write(
                        f"{contig}\ttRNAScan-SE\t{feature}\t{end}\t{start}\t{score}\t{strand}\t.\tID={gene_name};\n"
                    )
                    outfile.write(
                        f"{contig}\ttRNAScan-SE\ttRNA\t{end}\t{start}\t{score}\t{strand}\t.\tID={trna_name};Parent={gene_name};product={product};note={note};\n"
                    )
                    if intron_start > 0 and intron_end > 0 and end <= intron_end - 1 and intron_start + 1 <= start:
                        outfile.write(
                            f"{contig}\ttRNAScan-SE\texon\t{end}\t{intron_end - 1}\t.\t{strand}\t.\tID={trna_name}.exon1;Parent={trna_name};\n"
                        )
                        outfile.write(
                            f"{contig}\ttRNAScan-SE\texon\t{intron_start + 1}\t{start}\t.\t{strand}\t.\tID={trna_name}.exon2;Parent={trna_name};\n"
                        )
                    else:
                        outfile.write(
                            f"{contig}\ttRNAScan-SE\texon\t{end}\t{start}\t.\t{strand}\t.\tID={trna_name}.exon1;Parent={trna_name};\n"
                        )

    # generate isolated temporary directory inside folder (or system tmpdir)
    base_dir = folder if folder else tempfile.gettempdir()
    tmpdir = os.path.join(base_dir, f"trnascan-{uuid.uuid4()}")
    os.makedirs(tmpdir, exist_ok=True)
    tRNAout = os.path.join(tmpdir, "tRNAscan.out")
    tRNAlenOut = os.path.join(tmpdir, "tRNAscan.len-filtered.out")
    cmd = [
        "tRNAscan-SE",
        "-o",
        os.path.abspath(tRNAout),
        "--thread",
        str(cpus),
        os.path.abspath(genome),
    ]
    try:
        with tempfile.TemporaryDirectory() as tmpdirname:
            runSubprocess(cmd, log, cwd=tmpdirname)

        # enforce NCBI length rules (1-based inclusive)
        with open(tRNAlenOut, "w") as lenOut, open(tRNAout, "r") as infile:
            for line in infile:
                if (
                    line.startswith("Sequence")
                    or line.startswith("Name")
                    or line.startswith("--------")
                ):
                    lenOut.write(f"{line}")
                else:
                    cols = line.strip().split("\t")
                    if len(cols) < 4:
                        continue
                    try:
                        length = abs(int(cols[3]) - int(cols[2])) + 1
                    except ValueError:
                        continue
                    if 50 <= length <= 150:
                        lenOut.write(f"{line}")
        # convert to GFF3 format
        _trnaraw2gff3(tRNAlenOut, predictions)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    return 0


def train_glimmerhmm(
    genome,
    train_gff,
    test_models,
    species=None,
    minintron=10,
    maxintron=3000,
    folder="/tmp",
    asm_size=None,
    log=sys.stderr.write,
    cpus=1,
):
    """
    Train a GlimmerHMM model using the provided genome and training data, and optimize parameters through grid search.

    This function prepares the training data, runs the initial training, and performs parameter optimization to improve model accuracy.

    Args:
        genome (str): Path to the genome file.
        train_gff (str or dict): Training data in GFF format or a dictionary.
        test_models (dict): Dictionary of test models.
        species (str, optional): Species name. Defaults to None.
        minintron (int, optional): Minimum intron size. Defaults to 10.
        maxintron (int, optional): Maximum intron size. Defaults to 3000.
        folder (str, optional): Directory to store temporary files. Defaults to "/tmp".
        asm_size (float, optional): Assembly size for parameter calculation. Defaults to None.
        log (function, optional): Logger for messages. Defaults to sys.stderr.write.

    Returns:
        dict: A dictionary containing the training results and the location of the trained model.
    """

    def _dict2glimmer(input, exon_out, fasta_out):
        # take funannotate dictionary convert to glimmer training format
        with open(fasta_out, "w") as fastaout:
            with open(exon_out, "w") as outfile:
                for k, v in input.items():
                    try:
                        fastaout.write(f">{k}\n{softwrap(v['train_dna'])}\n")
                    except KeyError:
                        print(k, v)
                        raise SystemExit(1)
                    for c in v["train_coords"]:
                        if v["strand"] == "+":
                            outfile.write("{:} {:} {:}\n".format(k, c[0], c[1]))
                        else:
                            outfile.write("{:} {:} {:}\n".format(k, c[1], c[0]))
                    outfile.write("\n")

    def _glimmer_config(input):
        # parse glimmer config file and return a dictionary
        cfg = {}
        with open(input, "r") as infile:
            for line in infile:
                line = line.rstrip()
                if " " in line:
                    key, value = line.split(" ", 1)
                    if key not in cfg:
                        cfg[key] = value
        return cfg

    def _new_glimmer_train_data(init_train, cfg, new_train):
        # init_train is the existing directory
        # cfg is the glimmer config dictionary
        # new_train is the new directory to be created
        if not os.path.isdir(new_train):
            os.makedirs(new_train)
        with open(os.path.join(new_train, "train_0_100.cfg"), "w") as outfile:
            for k, v in cfg.items():
                outfile.write("{:} {:}\n".format(k, v))
        for f in os.listdir(init_train):
            if ".cfg" not in f:
                shutil.copy(os.path.join(init_train, f), new_train)

    def _load_training_parameters(train_dir):
        # load training parameters from glimmer config file
        cfg = _glimmer_config(os.path.join(train_dir, "train_0_100.cfg"))
        params = {
            "split_penalty": {0: {}, 1: {}, 2: {}, 3: {}, 4: {}},
            "intergenic_val": {},
            "intergenic_penalty": {0: {}, 10: {}, 25: {}, 50: {}, 100: {}},
            "MeanIntergen": {},
            "BoostExon": {0: {}, 5: {}, 10: {}, 12: {}, 15: {}},
            "BoostSplice": {0: {}, 5: {}, 10: {}, 12: {}, 15: {}},
            "BoostSgl": {0: {}, 5: {}, 10: {}, 12: {}, 15: {}},
            "use_intron_distrib": {0: {}, 1: {}},
        }
        # set the params based on the initial tranining in cfg
        iv = float(cfg["intergenic_val"])
        if iv <= 200:
            params["intergenic_val"] = {
                iv: {},
                iv + 200: {},
                iv + 500: {},
                iv + 1000: {},
                iv + 1500: {},
            }
        elif iv <= 500:
            params["intergenic_val"] = {
                iv - 200: {},
                iv: {},
                iv + 200: {},
                iv + 500: {},
                iv + 1000: {},
            }
        else:
            params["intergenic_val"] = {
                iv - 500: {},
                iv - 200: {},
                iv: {},
                iv + 200: {},
                iv + 500: {},
            }
        mi = float(cfg["MeanIntergen"])
        if mi <= 1000:
            params["MeanIntergen"] = {
                mi: {},
                mi + 500: {},
                mi + 1000: {},
                mi + 1500: {},
                mi + 2000: {},
            }
        elif mi <= 2000:
            params["MeanIntergen"] = {
                mi - 500: {},
                mi: {},
                mi + 500: {},
                mi + 1000: {},
                mi + 1500: {},
            }
        else:
            params["MeanIntergen"] = {
                mi - 1000: {},
                mi - 500: {},
                mi: {},
                mi + 500: {},
                mi + 1000: {},
            }
        return params

    # generate training directory ontop of the dir that is passed
    tmpdir = os.path.join(folder, "glimmerhmm")
    if os.path.isdir(tmpdir):
        shutil.rmtree(tmpdir)
    os.makedirs(tmpdir)

    # generate glimmer training input
    # load gff3 into dictionary
    if isinstance(train_gff, (str, os.PathLike)):
        Genes = gff2dict(
            os.path.abspath(os.fspath(train_gff)), os.path.abspath(genome), logger=log
        )
        fa = fasta2dict(genome)
        for k, v in Genes.items():
            if "train_dna" not in v or "train_coords" not in v:
                if not v.get("CDS") or not v["CDS"][0]:
                    continue
                cds_sorted = sorted(v["CDS"][0], key=lambda x: x[0])
                cstart = max(0, cds_sorted[0][0] - 1000)
                cend = min(len(fa[v["contig"]]), cds_sorted[-1][1] + 1000)
                v["train_dna"] = fa[v["contig"]][cstart:cend]
                v["train_coords"] = [(x[0] - cstart, x[1] - cstart) for x in v["CDS"][0]]
    elif isinstance(train_gff, dict):
        Genes = train_gff
    else:
        raise TypeError(f"Expected train_gff path or dict, got {type(train_gff).__name__}")
    glimmExons = os.path.join(tmpdir, "glimmer.exons")
    glimmFasta = os.path.join(tmpdir, "glimmer.fasta")

    # calculate glimmer exon file needed for training
    _dict2glimmer(Genes, glimmExons, glimmFasta)

    TrainData = os.path.abspath(os.path.join(tmpdir, "train"))

    time_start = time.time()
    if not os.path.isdir(TrainData):
        # now run trainGlimmerHMM
        cmd = [
            "trainGlimmerHMM",
            os.path.abspath(glimmFasta),
            os.path.abspath(glimmExons),
            "-d",
            "train",
        ]
        runSubprocess(cmd, log, cwd=tmpdir, only_failed=True)
    train_end = time.time()
    train_elapsed = time.strftime("%H:%M:%S", time.gmtime(train_end - time_start))

    # Update config cleanly without duplicating keys
    glimmCFG = os.path.join(tmpdir, "train", "train_0_100.cfg")
    os.rename(glimmCFG, glimmCFG + ".bak")
    min_intergenic = 200.0
    mean_intergenic = 1000.0
    if asm_size:
        min_intergenic = max(200.0, round(asm_size / 1e6, 0))
        mean_intergenic = max(1000.0, round((asm_size / 1e6) * 3, 0))
    init_cfg = _glimmer_config(glimmCFG + ".bak")
    init_cfg["split_penalty"] = 2
    init_cfg["use_intron_distrib"] = 0
    init_cfg["MeanIntergen"] = mean_intergenic
    init_cfg["intergenic_val"] = min_intergenic
    init_cfg["intergenic_penalty"] = 25
    init_cfg["BoostSplice"] = 0
    init_cfg["BoostSgl"] = 0
    with open(glimmCFG, "w") as outfile:
        for k, v in init_cfg.items():
            outfile.write(f"{k} {v}\n")

    # write the test models to their own directory
    test_dir = os.path.join(tmpdir, "test")
    if not os.path.isdir(test_dir):
        os.makedirs(test_dir)
        for k, v in test_models.items():
            with open(os.path.join(test_dir, f"{k}.fa"), "w") as outfile:
                outfile.write(f">{k}\n{softwrap(v['train_dna'])}\n")

    def _score_key(r):
        return (
            r["average_aed"],
            reversor(r["nucleotide_precision"]),
            reversor(r["exon_precision"]),
            reversor(r["gene_precision"]),
        )

    # Evaluate baseline before optimization
    base_cfg = _glimmer_config(glimmCFG)
    baseline_train = test_training(
        TrainData, test_models, tmpdir, tool="glimmerhmm", cpus=cpus, log=log
    )

    optimize_dir = os.path.join(tmpdir, "optimize")
    os.makedirs(optimize_dir, exist_ok=True)

    # get the parameters to try to optimize
    grid_search = _load_training_parameters(TrainData)
    best_params = {}
    for k, v in grid_search.items():
        res = {}
        for i in v.keys():
            new_cfg = base_cfg.copy()
            new_cfg[k] = i
            new_train = os.path.join(optimize_dir, f"train_{k}_{i}")
            _new_glimmer_train_data(TrainData, new_cfg, new_train)
            try:
                r = test_training(
                    new_train, test_models, tmpdir, tool="glimmerhmm", cpus=cpus, log=log
                )
            finally:
                shutil.rmtree(new_train, ignore_errors=True)
            res[i] = r
        sRes = sorted(res.items(), key=lambda x: _score_key(x[1]))
        best_params[k] = sRes[0]

    # apply best params and verify they don't regress relative to baseline
    os.rename(glimmCFG, glimmCFG + ".init")
    with open(glimmCFG, "w") as outfile:
        for k, v in base_cfg.items():
            if k in best_params:
                outfile.write(f"{k} {best_params[k][0]}\n")
            else:
                outfile.write(f"{k} {v}\n")

    final_train = test_training(
        TrainData, test_models, tmpdir, tool="glimmerhmm", cpus=cpus, log=log
    )
    if _score_key(final_train) > _score_key(baseline_train):
        shutil.copyfile(glimmCFG + ".init", glimmCFG)
        final_train = baseline_train

    optimize_end = time.time()
    optimize_elapsed = time.strftime("%H:%M:%S", time.gmtime(optimize_end - train_end))
    if hasattr(log, "info"):
        log.info(
            "Initial training completed in {} and parameter optimization completed in {}s\n{}".format(
                train_elapsed,
                optimize_elapsed,
                json.dumps(final_train, indent=2, default=str),
            )
        )
    else:
        log(
            "Initial training completed in {} and parameter optimization completed in {}s\n{}".format(
                train_elapsed,
                optimize_elapsed,
                json.dumps(final_train, indent=2, default=str),
            )
        )

    return {"location": TrainData, "train_results": final_train}


def run_glimmerhmm(
    genome, train_data, predictions, folder="/tmp", log=sys.stderr.write
):
    """
    Run GlimmerHMM on the input genome to predict genes and output the results in GFF3 format.

    This function executes GlimmerHMM using the specified genome and training data, processes the raw output,
    and converts it to a GFF3 format file containing gene predictions.

    Args:
        genome (str): Path to the input genome file.
        train_data (str): Path to the training data file for GlimmerHMM.
        predictions (str): Path to save the predicted gene annotations in GFF3 format.
        folder (str, optional): Temporary folder to store intermediate files. Defaults to "/tmp".
        log (function, optional): Logger function to write debug and error messages. Defaults to sys.stderr.write.

    Returns:
        int: Returns 0 if successful.
    """

    def _glimmer2gff3(input, output):
        """
        scaffold_39     GlimmerHMM      mRNA    23692   25015   .       +       .       ID=scaffold_39.path1.gene12;Name=scaffold_39.path1.gene12
        scaffold_39     GlimmerHMM      CDS     23692   23886   .       +       0       ID=scaffold_39.cds12.1;Parent=scaffold_39.path1.gene12;Name=scaffold_39.path1.gene12;Note=initial-exon
        scaffold_39     GlimmerHMM      CDS     24282   24624   .       +       0       ID=scaffold_39.cds12.2;Parent=scaffold_39.path1.gene12;Name=scaffold_39.path1.gene12;Note=internal-exon
        scaffold_39     GlimmerHMM      CDS     24711   25015   .       +       2       ID=scaffold_39.cds12.3;Parent=scaffold_39.path1.gene12;Name=scaffold_39.path1.gene12;Note=final-exon
        scaffold_39     GlimmerHMM      mRNA    25874   27899   .       -       .       ID=scaffold_39.path1.gene13;Name=scaffold_39.path1.gene13
        scaffold_39     GlimmerHMM      CDS     25874   26973   .       -       2       ID=scaffold_39.cds13.1;Parent=scaffold_39.path1.gene13;Name=scaffold_39.path1.gene13;Note=final-exon
        scaffold_39     GlimmerHMM      CDS     27257   27899   .       -       0       ID=scaffold_39.cds13.2;Parent=scaffold_39.path1.gene13;Name=scaffold_39.path1.gene13;Note=initial-exon
        """
        with open(output, "w") as outfile:
            outfile.write("##gff-version 3\n")
            exonCounts = {}
            GeneCount = 1
            skipList = set()
            idsSeen = {}
            with open(input, "r") as infile:
                for i, line in enumerate(infile):
                    if line.startswith("##sequence-region"):
                        idsSeen = {}
                    if line.startswith("#") or line.startswith("\n"):
                        continue
                    line = line.strip()
                    if line.count("\t") < 8:
                        if hasattr(log, "error"):
                            log.error(
                                "ERROR parsing GlimmerHMM Raw output in line {}:\n   {}".format(
                                    i + 1, line
                                )
                            )
                        else:
                            log(
                                "ERROR parsing GlimmerHMM Raw output in line {}:\n   {}".format(
                                    i + 1, line
                                )
                            )
                        continue
                    (
                        contig,
                        source,
                        feature,
                        start,
                        end,
                        score,
                        strand,
                        phase,
                        attributes,
                    ) = line.split("\t")
                    ID, Parent, Name = (None,) * 3
                    info = attributes.split(";")
                    for x in info:
                        if x.startswith("ID="):
                            ID = x.replace("ID=", "")
                        elif x.startswith("Parent="):
                            Parent = x.replace("Parent=", "")
                    if Parent and Parent in skipList:
                        continue
                    if feature == "mRNA":
                        genelen = int(end) - int(start) + 1
                        if genelen < 150:
                            skipList.add(ID)
                            continue
                        geneID = f"{contig}-g{GeneCount}"
                        transID = f"{contig}-g{GeneCount}.t1"
                        idsSeen[ID] = (geneID, transID)
                        outfile.write(
                            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tID={};Alias={};\n".format(
                                contig,
                                "glimmerhmm",
                                "gene",
                                start,
                                end,
                                score,
                                strand,
                                phase,
                                geneID,
                                ID,
                            )
                        )
                        outfile.write(
                            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tID={};Parent={};Alias={};\n".format(
                                contig,
                                "glimmerhmm",
                                "mRNA",
                                start,
                                end,
                                ".",
                                strand,
                                ".",
                                transID,
                                geneID,
                                ID,
                            )
                        )
                        GeneCount += 1
                    elif feature == "CDS":
                        if Parent in idsSeen:
                            geneID, transID = idsSeen.get(Parent)
                            if transID not in exonCounts:
                                exonCounts[transID] = 1
                            else:
                                exonCounts[transID] += 1
                            num = exonCounts.get(transID)
                            outfile.write(
                                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tID={}.exon{};Parent={};\n".format(
                                    contig,
                                    "glimmerhmm",
                                    "exon",
                                    start,
                                    end,
                                    ".",
                                    strand,
                                    ".",
                                    transID,
                                    num,
                                    transID,
                                )
                            )
                            outfile.write(
                                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tID={}.cds;Parent={};\n".format(
                                    contig,
                                    "glimmerhmm",
                                    feature,
                                    start,
                                    end,
                                    score,
                                    strand,
                                    phase,
                                    transID,
                                    transID,
                                )
                            )
                        else:
                            if hasattr(log, "error"):
                                log.error(
                                    "ERROR parsing GlimmerHMM Raw output in line {}:\n   {}".format(
                                        i + 1, line
                                    )
                                )
                            else:
                                log(
                                    "ERROR parsing GlimmerHMM Raw output in line {}:\n   {}".format(
                                        i + 1, line
                                    )
                                )

    glimmer_bin = which_path("glimmerhmm")
    if not glimmer_bin:
        raise FileNotFoundError("glimmerhmm executable not found in PATH")
    cmd = [
        glimmer_bin,
        os.path.abspath(genome),
        os.path.abspath(train_data),
        "-g",
        "-f",
        "-n",
        "1",
    ]
    with tempfile.TemporaryDirectory() as tmpdirname:
        glimmerRaw = os.path.join(tmpdirname, "glimmerHMM.output.raw")
        runSubprocess(
            cmd,
            log,
            cwd=tmpdirname,
            stdout=glimmerRaw,
            monitor_memory=True,
            process_name=f"glimmerhmm-{os.path.basename(genome)}",
        )
        # now convert to proper GFF3 format
        _glimmer2gff3(glimmerRaw, predictions)

    return 0


def train_genemark(
    genome,
    train_gff,
    test_models,
    fungus=False,
    folder="/tmp",
    cpus=1,
    log=sys.stderr.write,
    training_mode="fast",
    max_training_length=10000000,  # 10 Mb default
):
    """
    Train a GeneMark model using optimized training approaches.

    This function supports multiple training modes:
    - 'fast': Use training models + subset genome + hints (recommended)
    - 'unsupervised': Traditional self-training on entire genome (slow)
    - 'guided': Use training models + full genome + hints (most accurate)

    Args:
        genome (str): Path to the genome file for training.
        train_gff (str): Path to the training GFF file.
        test_models (dict): Dictionary containing test models for evaluation.
        fungus (bool, optional): Indicates if the genome belongs to a fungus. Defaults to False.
        folder (str, optional): Directory path for storing temporary files. Defaults to "/tmp".
        cpus (int, optional): Number of CPUs to use for training. Defaults to 1.
        log (function, optional): Logger for writing debug and error messages. Defaults to sys.stderr.write.
        training_mode (str, optional): Training mode ('hybrid', 'self', 'supervised'). Defaults to 'hybrid'.
        max_training_length (int, optional): Maximum genome length for training (bp). Defaults to 10000000.

    Returns:
        dict: A dictionary with the location of the trained GeneMark model and training results.
    """
    # generate training directory
    tmpdir = os.path.join(folder, "genemark")
    if os.path.isdir(tmpdir):
        shutil.rmtree(tmpdir)
    os.makedirs(tmpdir)

    # define training model
    genemark_mod = os.path.join(tmpdir, "gmhmm.mod")
    train_start = time.time()

    # Choose training approach based on mode
    if training_mode == "guided":
        # Use training models + full genome + hints (most accurate)
        success = _train_genemark_supervised(
            genome, train_gff, genemark_mod, fungus, tmpdir, cpus, log
        )
    elif training_mode == "fast":
        # Use training models + subset genome + hints (recommended)
        success = _train_genemark_hybrid(
            genome,
            train_gff,
            genemark_mod,
            fungus,
            tmpdir,
            cpus,
            max_training_length,
            log,
        )
    else:  # training_mode == "unsupervised"
        # Traditional self-training on entire genome (slow)
        success = _train_genemark_self(
            genome, genemark_mod, fungus, tmpdir, cpus, folder, log
        )

    if success and checkfile(genemark_mod):
        # then it appears to work, now we can test it
        init_train = test_training(
            genemark_mod,
            test_models,
            tmpdir,
            tool="genemark",
            log=log,
        )
        train_end = time.time()
        train_elapsed = time.strftime("%H:%M:%S", time.gmtime(train_end - train_start))
        if hasattr(log, "info"):
            log.info(
                "Initial training completed in {}s\n{}".format(
                    train_elapsed, json.dumps(init_train, indent=2, default=str)
                )
            )
        else:
            log(
                "Initial training completed in {}s\n{}".format(
                    train_elapsed, json.dumps(init_train, indent=2, default=str)
                )
            )
        return {"location": os.path.abspath(genemark_mod), "train_results": init_train}
    else:
        return {"location": None, "train_results": None}


def _train_genemark_self(genome, genemark_mod, fungus, tmpdir, cpus, folder, log):
    """Unsupervised self-training on entire genome (slow but thorough)."""
    if os.path.abspath(genome) != os.path.abspath(
        os.path.join(folder, os.path.basename(genome))
    ):
        shutil.copyfile(genome, os.path.join(folder, os.path.basename(genome)))

    cmd = [
        "gmes_petap.pl",
        "--ES",
        "--cores",
        str(cpus),
        "--work_dir",
        "genemark",
        "--training",
    ]
    if fungus:
        cmd.append("--fungus")
    cmd += ["--sequence", os.path.basename(genome)]

    try:
        runSubprocess(cmd, log, cwd=folder, raise_not_exit=True)
        return True
    except Exception as e:
        if hasattr(log, "error"):
            log.error(f"GeneMark self-training failed: {e}")
        return False


def _parse_gff3_simple(gff_file):
    """Simple GFF3 parser for hint generation (no genome required)."""
    models = {}
    current_gene = None
    current_mrna = None

    with open(gff_file, "r") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue

            parts = line.strip().split("\t")
            if len(parts) != 9:
                continue

            (
                contig,
                source,
                feature_type,
                start,
                end,
                score,
                strand,
                phase,
                attributes,
            ) = parts
            start, end = int(start), int(end)

            # Parse attributes
            attr_dict = {}
            for attr in attributes.split(";"):
                if "=" in attr:
                    key, value = attr.split("=", 1)
                    attr_dict[key] = value

            if feature_type == "gene":
                gene_id = attr_dict.get("ID", f"gene_{len(models)}")
                current_gene = gene_id
                models[gene_id] = {
                    "contig": contig,
                    "type": "gene",
                    "location": [start, end],
                    "strand": strand,
                    "ids": {"ID": gene_id},
                    "mRNA": [],
                }

            elif feature_type == "mRNA" and current_gene:
                mrna_id = attr_dict.get("ID", f"{current_gene}-T1")
                current_mrna = {
                    "type": "mRNA",
                    "location": [start, end],
                    "strand": strand,
                    "ids": {"ID": mrna_id},
                    "CDS": [],
                }
                models[current_gene]["mRNA"].append(current_mrna)

            elif feature_type == "CDS" and current_mrna is not None:
                cds_id = attr_dict.get(
                    "ID",
                    f"{current_mrna['ids']['ID']}.cds{len(current_mrna['CDS']) + 1}",
                )
                cds_feature = {
                    "type": "CDS",
                    "location": [start, end],
                    "strand": strand,
                    "phase": int(phase) if phase != "." else 0,
                    "ids": {"ID": cds_id},
                }
                current_mrna["CDS"].append(cds_feature)

    return models


def _generate_genemark_hints(input_gff, output_hints, genome=None):
    """Convert gene annotations to GeneMark-compatible hints (ProtHint style)."""
    try:
        # Load gene models
        if isinstance(input_gff, str):
            # Parse GFF3 manually to avoid genome dependency
            models = _parse_gff3_simple(input_gff)
        elif isinstance(input_gff, dict):
            models = input_gff
        else:
            raise ValueError(
                f"input_gff must be file path or dictionary, got {type(input_gff)}"
            )

        hints = []

        for gene_id, gene_data in models.items():
            contig = gene_data["contig"]

            # Process each mRNA
            for mrna in gene_data.get("mRNA", []):
                if "CDS" not in mrna or len(mrna["CDS"]) == 0:
                    continue

                cds_features = mrna["CDS"]
                strand = mrna["strand"]

                # Sort CDS by position
                if strand == "+":
                    cds_features = sorted(cds_features, key=lambda x: x["location"][0])
                else:
                    cds_features = sorted(
                        cds_features, key=lambda x: x["location"][0], reverse=True
                    )

                # Generate start codon hint (first CDS)
                first_cds = cds_features[0]
                if strand == "+":
                    start_pos = first_cds["location"][0]
                    hints.append(
                        [
                            contig,
                            "ProtHint",
                            "start_codon",
                            str(start_pos),
                            str(start_pos + 2),
                            "10",
                            strand,
                            ".",
                            "src=P;pri=4",
                        ]
                    )
                else:
                    start_pos = first_cds["location"][1]
                    hints.append(
                        [
                            contig,
                            "ProtHint",
                            "start_codon",
                            str(start_pos - 2),
                            str(start_pos),
                            "10",
                            strand,
                            ".",
                            "src=P;pri=4",
                        ]
                    )

                # Generate stop codon hint (last CDS)
                last_cds = cds_features[-1]
                if strand == "+":
                    stop_pos = last_cds["location"][1]
                    hints.append(
                        [
                            contig,
                            "ProtHint",
                            "stop_codon",
                            str(stop_pos - 2),
                            str(stop_pos),
                            "10",
                            strand,
                            ".",
                            "src=P;pri=4",
                        ]
                    )
                else:
                    stop_pos = last_cds["location"][0]
                    hints.append(
                        [
                            contig,
                            "ProtHint",
                            "stop_codon",
                            str(stop_pos),
                            str(stop_pos + 2),
                            "10",
                            strand,
                            ".",
                            "src=P;pri=4",
                        ]
                    )

                # Generate intron hints (between CDS features)
                for i in range(len(cds_features) - 1):
                    current_cds = cds_features[i]
                    next_cds = cds_features[i + 1]

                    if strand == "+":
                        intron_start = current_cds["location"][1] + 1
                        intron_end = next_cds["location"][0] - 1
                    else:
                        intron_start = next_cds["location"][1] + 1
                        intron_end = current_cds["location"][0] - 1

                    if intron_start < intron_end:  # Valid intron
                        hints.append(
                            [
                                contig,
                                "ProtHint",
                                "intron",
                                str(intron_start),
                                str(intron_end),
                                "10",
                                strand,
                                ".",
                                "src=P;pri=4",
                            ]
                        )

        # Write hints file
        with open(output_hints, "w") as f:
            f.write("##gff-version 3\n")
            for hint in hints:
                f.write("\t".join(hint) + "\n")

        return True

    except Exception as e:
        return False


def _generate_genemark_hints_for_subset(train_gff, output_hints, subset_genome):
    """Generate hints for training subset genome with coordinate mapping."""
    try:
        # Parse the subset genome to get region mappings
        region_mappings = {}  # Maps original_contig -> [(region_name, start_offset, end_offset)]

        with open(subset_genome, "r") as f:
            for line in f:
                if line.startswith(">"):
                    # Parse header: >region_1_training_block_contig1_1
                    header = line.strip()[1:]
                    parts = header.split("_")
                    if len(parts) >= 4 and parts[0] == "region":
                        region_name = header
                        # Extract original contig name from region_id
                        # Format: region_1_training_block_contig1_1
                        if "training_block_" in header:
                            contig_part = header.split("training_block_")[1]
                            original_contig = "_".join(
                                contig_part.split("_")[:-1]
                            )  # Remove the final number

                            if original_contig not in region_mappings:
                                region_mappings[original_contig] = []

                            # For now, assume region starts at 0 in the subset
                            # We'll need to get the actual coordinates from the training subset creation
                            region_mappings[original_contig].append(
                                (region_name, 0, None)
                            )

        # Load training models
        models = _parse_gff3_simple(train_gff)
        hints = []

        for gene_id, gene_data in models.items():
            original_contig = gene_data["contig"]

            # Skip if this contig is not in our subset
            if original_contig not in region_mappings:
                continue

            # For simplicity, use the first region for this contig
            # In a more sophisticated version, we'd check which region contains this gene
            region_name = region_mappings[original_contig][0][0]

            # Process each mRNA
            for mrna in gene_data.get("mRNA", []):
                if "CDS" not in mrna or len(mrna["CDS"]) == 0:
                    continue

                cds_features = mrna["CDS"]
                strand = mrna["strand"]

                # Sort CDS by position
                if strand == "+":
                    cds_features = sorted(cds_features, key=lambda x: x["location"][0])
                else:
                    cds_features = sorted(
                        cds_features, key=lambda x: x["location"][0], reverse=True
                    )

                # Generate start codon hint (first CDS) - use region name
                first_cds = cds_features[0]
                if strand == "+":
                    start_pos = first_cds["location"][0]
                    hints.append(
                        [
                            region_name,  # Use region name instead of original contig
                            "ProtHint",
                            "start_codon",
                            str(start_pos),
                            str(start_pos + 2),
                            "10",
                            strand,
                            ".",
                            "src=P;pri=4",
                        ]
                    )
                else:
                    start_pos = first_cds["location"][1]
                    hints.append(
                        [
                            region_name,
                            "ProtHint",
                            "start_codon",
                            str(start_pos - 2),
                            str(start_pos),
                            "10",
                            strand,
                            ".",
                            "src=P;pri=4",
                        ]
                    )

                # Generate stop codon hint (last CDS)
                last_cds = cds_features[-1]
                if strand == "+":
                    stop_pos = last_cds["location"][1]
                    hints.append(
                        [
                            region_name,
                            "ProtHint",
                            "stop_codon",
                            str(stop_pos - 2),
                            str(stop_pos),
                            "10",
                            strand,
                            ".",
                            "src=P;pri=4",
                        ]
                    )
                else:
                    stop_pos = last_cds["location"][0]
                    hints.append(
                        [
                            region_name,
                            "ProtHint",
                            "stop_codon",
                            str(stop_pos),
                            str(stop_pos + 2),
                            "10",
                            strand,
                            ".",
                            "src=P;pri=4",
                        ]
                    )

                # Generate intron hints (between CDS features)
                for i in range(len(cds_features) - 1):
                    current_cds = cds_features[i]
                    next_cds = cds_features[i + 1]

                    if strand == "+":
                        intron_start = current_cds["location"][1] + 1
                        intron_end = next_cds["location"][0] - 1
                    else:
                        intron_start = next_cds["location"][1] + 1
                        intron_end = current_cds["location"][0] - 1

                    if intron_start < intron_end:  # Valid intron
                        hints.append(
                            [
                                region_name,
                                "ProtHint",
                                "intron",
                                str(intron_start),
                                str(intron_end),
                                "10",
                                strand,
                                ".",
                                "src=P;pri=4",
                            ]
                        )

        # Write hints file
        with open(output_hints, "w") as f:
            f.write("##gff-version 3\n")
            for hint in hints:
                f.write("\t".join(hint) + "\n")

        return True

    except Exception as e:
        return False


def collect_genemark_intron_hints_from_alignments(
    transcript_alignments=None, protein_alignments=None
):
    """Collect GeneMark ProtHint intron rows grouped by contig from alignment GFF3s.

    Returns:
        dict[str, list[list[str]]]: Mapping of contig -> list of GFF3 column lists.
    """
    hints_by_contig = {}

    def _add_from_file(path, src_tag):
        parsed = alignments2dict(path, {})
        for align_data in parsed.values():
            contig = align_data["contig"]
            strand = align_data["strand"]
            exons = sorted(align_data.get("mRNA", []), key=lambda seg: seg[0])
            if len(exons) < 2:
                continue
            for i in range(len(exons) - 1):
                intron_start = exons[i][1] + 1
                intron_end = exons[i + 1][0] - 1
                if intron_start <= intron_end:
                    hints_by_contig.setdefault(contig, []).append(
                        [
                            contig,
                            "ProtHint",
                            "intron",
                            str(intron_start),
                            str(intron_end),
                            "1",
                            strand,
                            ".",
                            f"src={src_tag}",
                        ]
                    )

    if transcript_alignments and isinstance(transcript_alignments, str) and os.path.isfile(transcript_alignments):
        _add_from_file(transcript_alignments, "E")
    if protein_alignments and isinstance(protein_alignments, str) and os.path.isfile(protein_alignments):
        _add_from_file(protein_alignments, "P")
    return hints_by_contig


def _generate_genemark_hints_from_alignments(
    transcript_alignments=None,
    protein_alignments=None,
    output_hints=None,
    contig_filter=None,
    log=None,
):
    """Generate GeneMark ProtHint intron hints from transcript and/or protein alignments."""
    try:
        hints_by_contig = collect_genemark_intron_hints_from_alignments(
            transcript_alignments=transcript_alignments,
            protein_alignments=protein_alignments,
        )
        if contig_filter is not None:
            hints = hints_by_contig.get(contig_filter, [])
        else:
            hints = [row for rows in hints_by_contig.values() for row in rows]

        if output_hints and hints:
            hints.sort(key=lambda r: (r[0], int(r[3]), int(r[4])))
            with open(output_hints, "w") as f:
                f.write("##gff-version 3\n")
                for hint in hints:
                    f.write("\t".join(hint) + "\n")
            return True

        return len(hints) > 0
    except Exception as e:
        if log is not None and hasattr(log, "warning"):
            log.warning(f"Failed to generate GeneMark alignment hints: {e}")
        return False


def _train_genemark_supervised(
    genome, train_gff, genemark_mod, fungus, tmpdir, cpus, log
):
    """Guided training using full genome + hints (most accurate)."""
    # This approach uses gmes_petap.pl with training data
    # Copy genome to working directory
    genome_copy = os.path.join(tmpdir, os.path.basename(genome))
    shutil.copyfile(genome, genome_copy)

    # Generate hints from training data
    hints_file = os.path.join(tmpdir, "training_hints.gff")
    hints_success = _generate_genemark_hints(train_gff, hints_file, genome)

    # Run GeneMark with hints if available, otherwise training only
    cmd = [
        "gmes_petap.pl",
        "--ES",
        "--cores",
        str(cpus),
        "--training",
        "--sequence",
        os.path.basename(genome),
    ]

    if hints_success:
        cmd.extend(["--evidence", "training_hints.gff"])
        if hasattr(log, "info"):
            log.info("Using training hints for guided GeneMark training")
    else:
        if hasattr(log, "warning"):
            log.warning("Failed to generate hints, using training-only mode")

    if fungus:
        cmd.append("--fungus")

    try:
        runSubprocess(cmd, log, cwd=tmpdir, raise_not_exit=True)
        return True
    except Exception as e:
        if hasattr(log, "error"):
            log.error(f"GeneMark supervised training failed: {e}")
        return False


def _train_genemark_hybrid(
    genome, train_gff, genemark_mod, fungus, tmpdir, cpus, max_training_length, log
):
    """Fast training: subset genome + hints (recommended for speed)."""

    # Create a subset genome for training
    training_genome = os.path.join(tmpdir, "training_subset.fasta")

    # Strategy: Create a training genome that includes:
    # 1. ALL selected training models (with flanks) - no size limit
    # 2. Additional genomic regions for pattern learning (if space allows)

    if hasattr(log, "info"):
        log.info("Creating optimized training genome")

    success = _create_training_subset_genome(
        genome, train_gff, training_genome, max_training_length, log
    )

    if not success:
        if hasattr(log, "warning"):
            log.warning(
                "Failed to create training subset, falling back to guided training"
            )
        return _train_genemark_supervised(
            genome, train_gff, genemark_mod, fungus, tmpdir, cpus, log
        )

    # For fast mode, skip hints for now due to coordinate mapping complexity
    # TODO: Implement proper coordinate mapping for hints in subset genome
    cmd = [
        "gmes_petap.pl",
        "--ES",
        "--cores",
        str(cpus),
        "--training",
        "--sequence",
        os.path.basename(training_genome),
    ]

    if fungus:
        cmd.append("--fungus")

    if hasattr(log, "info"):
        log.info(
            "Fast GeneMark training on subset genome (hints disabled for coordinate mapping)"
        )

    try:
        runSubprocess(cmd, log, cwd=tmpdir, raise_not_exit=True)
        return True
    except Exception as e:
        if hasattr(log, "error"):
            log.error(f"GeneMark hybrid training failed: {e}")
        return False


def _create_training_subset_genome(genome, train_gff, output_genome, max_length, log):
    """Create a subset genome for efficient GeneMark training."""
    try:
        from gfftk.gff import gff2dict
        from .fastx import fasta2dict

        # Load genome and training models
        genome_dict = fasta2dict(genome)

        # Handle both file path and dictionary inputs for train_gff
        if isinstance(train_gff, str):
            train_models = gff2dict(train_gff, genome)
        elif isinstance(train_gff, dict):
            train_models = train_gff
        else:
            raise ValueError(
                f"train_gff must be a file path (str) or dictionary, got {type(train_gff)}"
            )

        # Strategy: Include ALL training models first, then add genomic regions if space allows
        flank_size = 5000  # 5kb flanks around training models
        selected_regions = []
        total_length = 0

        # First pass: group training models by contig and merge overlapping regions
        # This creates contiguous genomic blocks instead of fragmented individual genes
        contig_models = {}
        for model_id, model_data in train_models.items():
            contig = model_data["contig"]
            if contig not in genome_dict:
                continue

            if contig not in contig_models:
                contig_models[contig] = []

            start = max(0, model_data["location"][0] - flank_size)
            end = min(len(genome_dict[contig]), model_data["location"][1] + flank_size)
            contig_models[contig].append((start, end, model_id))

        # Merge overlapping regions on each contig
        merged_regions = []
        for contig, regions in contig_models.items():
            # Sort by start position
            regions.sort(key=lambda x: x[0])

            # Merge overlapping intervals
            merged = []
            for start, end, model_id in regions:
                if merged and start <= merged[-1][1]:
                    # Overlapping or adjacent - merge
                    merged[-1] = (
                        merged[-1][0],
                        max(merged[-1][1], end),
                        merged[-1][2] + f",{model_id}",
                    )
                else:
                    # Non-overlapping - add new region
                    merged.append((start, end, model_id))

            # Add merged regions to final list
            for i, (start, end, model_ids) in enumerate(merged):
                region_length = end - start
                selected_regions.append(
                    (contig, start, end, f"training_block_{contig}_{i + 1}")
                )
                total_length += region_length
                merged_regions.append((contig, start, end, len(model_ids.split(","))))

        if hasattr(log, "info"):
            total_models = sum(region[3] for region in merged_regions)
            log.info(
                f"Loaded {total_models} training models from {len(contig_models)} contigs"
            )

        # Second pass: add genomic regions from unused contigs for additional context
        # This provides additional genomic diversity for pattern learning
        genomic_regions_added = 0
        if total_length < max_length:
            remaining_space = max_length - total_length
            used_contigs = set(region[0] for region in selected_regions)

            for contig, seq in genome_dict.items():
                if contig in used_contigs:
                    continue  # Skip contigs that already have training blocks

                # Take chunks from unused contigs to provide genomic diversity
                chunk_size = min(remaining_space, len(seq), 100000)  # Max 100kb chunks
                if chunk_size > 5000:  # Only include meaningful chunks
                    selected_regions.append(
                        (contig, 0, chunk_size, f"genomic_{contig}")
                    )
                    remaining_space -= chunk_size
                    total_length += chunk_size
                    genomic_regions_added += 1

                if remaining_space <= 0:
                    break

        # Write subset genome
        with open(output_genome, "w") as outfile:
            for i, (contig, start, end, region_id) in enumerate(selected_regions):
                seq = genome_dict[contig][start:end]
                outfile.write(f">region_{i + 1}_{region_id}\n{seq}\n")

        if hasattr(log, "info"):
            log.info(
                f"Created training subset: {len(selected_regions)} regions, {total_length:,} bp total"
            )

        return True

    except Exception as e:
        if hasattr(log, "error"):
            log.error(f"Failed to create training subset genome: {e}")
        return False


def run_genemark_with_hints(
    genome,
    train_data,
    predictions,
    transcript_alignments=None,
    protein_alignments=None,
    folder="/tmp",
    log=sys.stderr.write,
):
    """
    Run GeneMark prediction with optional hints from alignments.

    Args:
        genome (str): Path to the genome file.
        train_data (str): Path to the training data file.
        predictions (str): Path to save the predicted gene annotations.
        transcript_alignments (str, optional): Path to transcript alignment GFF3.
        protein_alignments (str, optional): Path to protein alignment GFF3.
        folder (str, optional): Directory to store temporary files.
        log (function, optional): Logger function.
    """
    tmpdir = os.path.join(folder, "genemark_predict")
    if os.path.isdir(tmpdir):
        shutil.rmtree(tmpdir)
    os.makedirs(tmpdir)

    # Copy files to working directory
    genome_copy = os.path.join(tmpdir, os.path.basename(genome))
    shutil.copyfile(genome, genome_copy)

    # Generate hints from alignments if provided
    hints_file = None
    if transcript_alignments or protein_alignments:
        hints_file = os.path.join(tmpdir, "prediction_hints.gff")
        hints_success = _generate_genemark_hints_from_alignments(
            transcript_alignments, protein_alignments, hints_file
        )
        if not hints_success:
            hints_file = None
            if hasattr(log, "warning"):
                log.warning("Failed to generate hints from alignments")

    # Run GeneMark prediction
    cmd = [
        "gmes_petap.pl",
        "--ES",
        "--predict_with",
        train_data,
        "--sequence",
        os.path.basename(genome_copy),
    ]

    if hints_file:
        cmd.extend(["--evidence", "prediction_hints.gff"])
        if hasattr(log, "info"):
            log.info("Using alignment hints for GeneMark prediction")

    try:
        runSubprocess(cmd, log, cwd=tmpdir)

        # Convert output to GFF3 and copy to final location
        genemark_output = os.path.join(tmpdir, "genemark.gtf")
        if os.path.exists(genemark_output):
            shutil.copyfile(genemark_output, predictions)
        else:
            # Look for other possible output files
            for f in os.listdir(tmpdir):
                if f.endswith(".gtf") or f.endswith(".gff3"):
                    shutil.copyfile(os.path.join(tmpdir, f), predictions)
                    break

        # Clean up
        shutil.rmtree(tmpdir)

    except Exception as e:
        if hasattr(log, "error"):
            log.error(f"GeneMark prediction failed: {e}")
        if os.path.exists(tmpdir):
            shutil.rmtree(tmpdir)


def run_genemark(
    genome, train_data, predictions, folder="/tmp", log=sys.stderr.write, hints=None
):
    """
    Run GeneMark to predict genes in a genome using specified training data and save the predictions to a file.

    This function executes GeneMark on the provided genome and training data, processes the output,
    and converts it to GFF3 format for gene annotations.

    Args:
        genome (str): Path to the genome file.
        train_data (str): Path to the training data file.
        predictions (str): Path to save the predicted gene annotations.
        folder (str, optional): Directory to store temporary files. Defaults to "/tmp".
        log (function, optional): Logger function to write debug and error messages. Defaults to sys.stderr.write.
        hints (str, optional): Path to hints file for GeneMark.hmm plus mode.

    Returns:
        None
    """
    # run genemark, note gmhmme3 only works on a single contig
    # and need to have both genome and training file in working directory
    # Run gmhmme3 inside an isolated per-call temp dir to prevent parallel
    # TOCTOU races on gmhmm.mod and SameFileError on 0-byte hints.
    use_hints = bool(hints and checkfile(hints))
    with tempfile.TemporaryDirectory() as workdir:
        genome_name = os.path.basename(genome)
        mod_name = os.path.basename(train_data)
        tmpout = os.path.basename(predictions) + ".gtf"
        shutil.copy2(os.path.abspath(genome), os.path.join(workdir, genome_name))
        shutil.copy2(os.path.abspath(train_data), os.path.join(workdir, mod_name))

        cmd = [
            "gmhmme3",
            "-f",
            "gtf",
            "-k",
            "0.03",
            "-m",
            mod_name,
            "-o",
            tmpout,
        ]
        if use_hints:
            hints_name = os.path.basename(hints)
            shutil.copy2(os.path.abspath(hints), os.path.join(workdir, hints_name))
            cmd.extend(["-d", hints_name])
            if hasattr(log, "info"):
                log.info(f"Using hints file for GeneMark: {hints_name}")

        cmd.append(genome_name)
        runSubprocess(
            cmd,
            log,
            cwd=workdir,
            monitor_memory=True,
            process_name=f"genemark-{genome_name}",
            output_filter=_genemark_output_filter,
        )
        Genes = gtf2dict(os.path.join(workdir, tmpout), genome)
    Cleaned = {}
    for k, v in natsorted(Genes.items()):
        new_gene = f"{v['contig']}-genemark.{k.replace('_g', '')}"
        new_model = v
        new_model["ids"] = [f"{new_gene}-T1"]
        Cleaned[new_gene] = new_model
    dict2gff3(Cleaned, output=predictions)


def train_snap(
    genome,
    train_gff,
    test_models,
    species=None,
    minintron=10,
    maxintron=3000,
    folder="/tmp",
    log=sys.stderr.write,
):
    """
    Train a SNAP model using the provided genome and gene models for training.

    This function prepares the training data, converts it to ZFF format, and runs SNAP training. It evaluates the model using test data and logs the results.

    Args:
        genome (str): Path to the genome file.
        train_gff (str or dict): Path to the GFF file containing gene models for training or a dictionary of gene models.
        test_models (dict): Dictionary of test gene models.
        species (str, optional): Species name. Defaults to None.
        minintron (int, optional): Minimum intron length. Defaults to 10.
        maxintron (int, optional): Maximum intron length. Defaults to 3000.
        folder (str, optional): Folder path for temporary files. Defaults to "/tmp".
        log (function, optional): Logger for debug and error messages. Defaults to sys.stderr.write.

    Returns:
        dict: A dictionary containing the location of the trained model and training results.
    """

    def _dict2zff(scaffoldDict, GeneDict, output):
        # take funannotate dictionary convert to zff training format
        with open(output, "w") as outfile:
            for k, v in natsorted(list(scaffoldDict.items())):
                outfile.write(">{:}\n".format(k))
                for genes in v:
                    gd = GeneDict.get(genes)
                    for i in range(0, len(gd["ids"])):
                        cds_list = gd["CDS"][i]
                        n_cds = len(cds_list)
                        for num, c in enumerate(cds_list):
                            if gd["strand"] == "+":
                                start = c[0]
                                end = c[1]
                            else:
                                start = c[1]
                                end = c[0]
                            if n_cds == 1:
                                feature_label = "Esngl"
                            elif num == 0:
                                feature_label = "Einit"
                            elif num == n_cds - 1:
                                feature_label = "Eterm"
                            else:
                                feature_label = "Exon"
                            outfile.write(
                                "{}\t{}\t{}\t{}\n".format(
                                    feature_label, start, end, gd["ids"][i]
                                )
                            )

    # generate training directory ontop of the dir that is passed
    tmpdir = os.path.join(folder, "snap")
    if os.path.isdir(tmpdir):
        shutil.rmtree(tmpdir)
    os.makedirs(tmpdir)

    # setup training files and check if exists
    snapHMM = os.path.join(tmpdir, "snap-trained.hmm")
    train_start = time.time()
    # load gff3 into dictionary
    if isinstance(train_gff, str):
        Genes = gff2dict(train_gff, genome)
    elif isinstance(train_gff, dict):
        Genes = train_gff
    # load genome into dictionary
    SeqRecords = fasta2dict(genome)

    # sort the dictionary
    def _sortDict(d):
        return (d[1]["contig"], d[1]["location"][0])

    sGenes = sorted(iter(Genes.items()), key=_sortDict)
    sortedGenes = OrderedDict(sGenes)
    scaff2genes = {}
    for k, v in list(sortedGenes.items()):
        if v["contig"] not in scaff2genes:
            scaff2genes[v["contig"]] = [k]
        else:
            scaff2genes[v["contig"]].append(k)

    # get only scaffolds that have gene models for training
    if hasattr(log, "debug"):
        log.debug(
            "{:} gene models to train snap on {:} scaffolds".format(
                len(sGenes), len(scaff2genes)
            )
        )
    else:
        log(
            "{:} gene models to train snap on {:} scaffolds".format(
                len(sGenes), len(scaff2genes)
            )
        )
    trainingFasta = os.path.join(tmpdir, "snap-training.scaffolds.fasta")
    with open(trainingFasta, "w") as outfile:
        for title, seq in SeqRecords.items():
            if title in scaff2genes:
                outfile.write(">{:}\n{:}\n".format(title, softwrap(seq)))

    # convert to ZFF format
    origzff = os.path.join(tmpdir, "snap.training.zff")
    _dict2zff(scaff2genes, Genes, origzff)

    # now run SNAP training
    cmd = [
        "fathom",
        os.path.basename(origzff),
        os.path.basename(trainingFasta),
        "-categorize",
        "1000",
        "-min-intron",
        str(minintron),
        "-max-intron",
        str(maxintron),
    ]
    runSubprocess(cmd, log, cwd=tmpdir)

    cmd = ["fathom", "uni.ann", "uni.dna", "-export", "1000", "-plus"]
    runSubprocess(cmd, log, cwd=tmpdir)

    cmd = ["forge", "-min-intron", str(minintron), "-lcmask", "export.ann", "export.dna"]
    runSubprocess(cmd, log, cwd=tmpdir)

    hmm_assembler = which_path("hmm-assembler.pl")
    if not hmm_assembler:
        raise FileNotFoundError("hmm-assembler.pl not found in PATH")
    cmd = ["perl", hmm_assembler, "-r", "snap-trained", "."]
    runSubprocess(cmd, log, stdout=snapHMM, cwd=tmpdir)

    # now we can test the trained model
    train_elapsed = time.strftime("%H:%M:%S", time.gmtime(time.time() - train_start))
    init_train = test_training(snapHMM, test_models, tmpdir, tool="snap", log=log)
    if hasattr(log, "info"):
        log.info(
            "Initial training completed in {}s\n{}".format(
                train_elapsed, json.dumps(init_train, indent=2, default=str)
            )
        )
    else:
        log(
            "Initial training completed in {}s\n{}".format(
                train_elapsed, json.dumps(init_train, indent=2, default=str)
            )
        )

    # if this does not fail, then return some info in dict format
    return {"location": os.path.abspath(snapHMM), "train_results": init_train}


def run_snap(genome, train_data, predictions, folder="/tmp", log=sys.stderr.write):
    """
    Run SNAP prediction on a genome using training data and save the predictions in GFF3 format.

    This function executes SNAP on the provided genome and training data, processes the raw output,
    and converts it to GFF3 format for gene annotations.

    Args:
        genome (str): Path to the input genome file.
        train_data (str): Path to the training data file.
        predictions (str): Path to save the predicted annotations in GFF3 format.
        folder (str, optional): Directory to store temporary files. Defaults to '/tmp'.
        log (function, optional): Logger function for debug and error messages. Defaults to sys.stderr.write.

    Returns:
        int: Statistics about the predicted genes.
    """

    def _rawgff2gff3(input, fasta, output):
        """
        Scaffold_14	SNAP	Einit	804252	804255	7.048	-	.	Scaffold_14-snap.140
        Scaffold_14	SNAP	Exon	804163	804179	7.593	-	.	Scaffold_14-snap.140
        Scaffold_14	SNAP	Exon	803941	804099	-2.039	-	.	Scaffold_14-snap.140
        Scaffold_14	SNAP	Exon	803381	803862	-18.305	-	.	Scaffold_14-snap.140
        Scaffold_14	SNAP	Exon	802730	803259	5.042	-	.	Scaffold_14-snap.140
        Scaffold_14	SNAP	Eterm	802118	802671	-25.335	-	.	Scaffold_14-snap.140
        Scaffold_14	SNAP	Einit	807525	807529	7.047	-	.	Scaffold_14-snap.141
        Scaffold_14	SNAP	Exon	807420	807438	5.233	-	.	Scaffold_14-snap.141
        Scaffold_14	SNAP	Exon	807061	807342	49.005	-	.	Scaffold_14-snap.141
        Scaffold_14	SNAP	Exon	806749	807029	37.047	-	.	Scaffold_14-snap.141
        Scaffold_14	SNAP	Exon	805337	805357	11.064	-	.	Scaffold_14-snap.141
        Scaffold_14	SNAP	Eterm	805256	805307	19.709	-	.	Scaffold_14-snap.141
        Scaffold_14	SNAP	Einit	805508	805516	-1.215	+	.	Scaffold_14-snap.142
        Scaffold_14	SNAP	Exon	805537	806007	39.041	+	.	Scaffold_14-snap.142
        Scaffold_14	SNAP	Exon	806024	806389	20.790	+	.	Scaffold_14-snap.142
        Scaffold_14	SNAP	Exon	807668	807988	15.778	+	.	Scaffold_14-snap.142
        Scaffold_14	SNAP	Exon	811164	811182	11.201	+	.	Scaffold_14-snap.142
        Scaffold_14	SNAP	Exon	811230	811265	10.856	+	.	Scaffold_14-snap.142
        Scaffold_14	SNAP	Exon	812078	812083	16.816	+	.	Scaffold_14-snap.142
        Scaffold_14	SNAP	Exon	812322	812385	18.924	+	.	Scaffold_14-snap.142
        Scaffold_14	SNAP	Exon	813339	813414	11.856	+	.	Scaffold_14-snap.142
        Scaffold_14	SNAP	Exon	813886	813966	20.982	+	.	Scaffold_14-snap.142
        Scaffold_14	SNAP	Exon	814631	814799	27.101	+	.	Scaffold_14-snap.142
        Scaffold_14	SNAP	Eterm	814837	815456	35.426	+	.	Scaffold_14-snap.142
        """
        # need to load/generate a funannotate dictionary, then output to gff3 format
        Genes = {}
        contig = ""
        with open(input, "r") as infile:
            for line in infile:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                # basic gff easily parsable format here
                cols = line.split("\t")
                if len(cols) < 9:
                    continue
                contig = cols[0]
                ID = cols[8]
                start = int(cols[3])
                end = int(cols[4])
                strand = cols[6]
                # score = cols[5]  # Unused variable
                phase = "?"
                if ID not in Genes:
                    Genes[ID] = {
                        "name": None,
                        "type": ["mRNA"],
                        "transcript": [],
                        "cds_transcript": [],
                        "protein": [],
                        "5UTR": [[]],
                        "3UTR": [[]],
                        "codon_start": [],
                        "ids": [ID + "-T1"],
                        "CDS": [[(start, end)]],
                        "mRNA": [[(start, end)]],
                        "strand": strand,
                        "location": (start, end),
                        "contig": contig,
                        "product": ["hypothetical protein"],
                        "source": "snap",
                        "phase": [[phase]],
                        "db_xref": [[]],
                        "EC_number": [[]],
                        "gene_synonym": [],
                        "go_terms": [[]],
                        "note": [[]],
                        "partialStart": [],
                        "partialStop": [],
                        "pseudo": False,
                    }
                else:
                    Genes[ID]["CDS"][0].append((start, end))
                    Genes[ID]["mRNA"][0].append((start, end))
                    Genes[ID]["phase"][0].append(phase)
                    if start < Genes[ID]["location"][0]:
                        Genes[ID]["location"] = (start, Genes[ID]["location"][1])
                    if end > Genes[ID]["location"][1]:
                        Genes[ID]["location"] = (Genes[ID]["location"][0], end)
        # translate, check partial, etc
        SeqRecords = fasta2dict(fasta)
        # loop through and make sure CDS and exons are properly sorted and codon_start is correct, translate to protein space
        Genes = validate_models(
            Genes, SeqRecords, logger=log, table=1, gap_filter=False
        )
        # now write to GFF3
        dict2gff3(Genes, output)
        return 0

    # now run SNAP prediction inside isolated tmpdirname
    cmd = [
        "snap",
        "-gff",
        "-quiet",
        os.path.abspath(train_data),
        os.path.abspath(genome),
    ]
    with tempfile.TemporaryDirectory() as tmpdirname:
        snapRaw = os.path.join(tmpdirname, "snap-prediction-raw.gff")
        runSubprocess(
            cmd,
            log,
            stdout=snapRaw,
            cwd=tmpdirname,
            monitor_memory=True,
            process_name=f"snap-{os.path.basename(genome)}",
        )
        # convert zff to proper gff3
        gene_stats = _rawgff2gff3(snapRaw, genome, predictions)
    return gene_stats


def run_augustus(
    genome,
    train_data,
    predictions,
    folder="/tmp",
    log=sys.stderr.write,
    hints=False,
    config_path=False,
):
    """
    Run Augustus gene prediction tool on the specified genome using the provided training data.

    This function executes Augustus with the specified parameters, processes the output, and saves the gene predictions in GFF3 format.

    Args:
        genome (str): Path to the genome file.
        train_data (str): Species-specific training data for Augustus.
        predictions (str): Path to store the predicted annotations in GFF3 format.
        folder (str, optional): Temporary folder to use for running Augustus. Defaults to '/tmp'.
        log (function, optional): Logger function for writing debug and error messages. Defaults to sys.stderr.write.
        hints (str, optional): Path to hints file for Augustus. Defaults to False.
        config_path (str, optional): Path to Augustus configuration file. Defaults to False.

    Returns:
        int: Returns 0 if successful.
    """
    # function to run augustus, can be slow if pass entire genome here
    cmd = [
        "augustus",
        f"--species={train_data}",
        "--gff3=on",
        "--UTR=off",
        "--stopCodonExcludedFromCDS=False",
        f"--extrinsicCfgFile={os.path.join(os.path.dirname(os.path.abspath(__file__)), 'resources', 'extrinsic.E.XNT.RM.cfg')}",
    ]
    if config_path:
        cmd.append(f"--AUGUSTUS_CONFIG_PATH={config_path}")
    if hints:
        cmd.append(f"--hintsfile={os.path.abspath(hints)}")
    cmd.append(os.path.abspath(genome))

    with tempfile.TemporaryDirectory() as tmpdirname:
        runSubprocess(
            cmd,
            log,
            stdout=predictions,
            cwd=tmpdirname,
            monitor_memory=True,
            process_name=f"augustus-{os.path.basename(genome)}",
        )
    # finally parse the combined output and be done
    parse_augustus_gff3(predictions)

    return 0


def run_augustus_join(
    genome,
    train_data,
    predictions,
    folder="/tmp",
    log=sys.stderr.write,
    hints=False,
    config_path=False,
):
    """
    Run Augustus to predict genes on a genome using specified training data and hints, then join predictions.

    This function executes Augustus on the provided genome, processes the output in chunks to improve performance,
    joins the predictions, and parses the final output.

    Args:
        genome (str): Path to the genome file.
        train_data (str): Species-specific training data for Augustus.
        predictions (str): Path to store the predicted annotations in GFF3 format.
        folder (str, optional): Temporary folder to use for running Augustus. Defaults to '/tmp'.
        log (function, optional): Logger function for writing debug and error messages. Defaults to sys.stderr.write.
        hints (str, optional): Path to hints file for Augustus. Defaults to False.
        config_path (str, optional): Path to Augustus configuration file. Defaults to False.

    Returns:
        int: Returns 0 if successful.
    """
    # need to find the join_genes script
    JOINPREDS = which_path("join_aug_pred.pl")

    if not JOINPREDS:
        if env["AUGUSTUS_BASE"]:
            p = os.path.join(env["AUGUSTUS_BASE"], "join_aug_pred.pl")
            if os.path.isfile(p):
                JOINPREDS = p
    # function to run augustus, can be slow if pass entire genome here
    cmd = [
        "augustus",
        f"--species={train_data}",
        "--gff3=on",
        "--UTR=off",
        "--stopCodonExcludedFromCDS=False",
        f"--extrinsicCfgFile={os.path.join(os.path.dirname(os.path.abspath(__file__)), 'resources', 'extrinsic.E.XNT.RM.cfg')}",
    ]
    if config_path:
        cmd.append(f"--AUGUSTUS_CONFIG_PATH={config_path}")
    if hints:
        cmd.append(f"--hintsfile={os.path.abspath(hints)}")
    # get the prediction start/stop
    p_ranges = rangify_genome(genome)
    time_start = time.time()
    with tempfile.TemporaryDirectory() as tmpdirname:
        aug_preds = []
        for k, v in p_ranges.items():
            for i, r in enumerate(v):  # loop through each range as separate process
                aug_out = os.path.join(tmpdirname, f"{k}_part{i}.augustus.gff3")
                aug_preds.append(aug_out)
                run_cmd = cmd + [
                    f"--predictionStart={r[0]}",
                    f"--predictionEnd={r[1]}",
                    os.path.abspath(genome),
                ]
                runSubprocess(run_cmd, log, stdout=aug_out, cwd=tmpdirname)
        # when this is all finished, then need to join them all
        combined_preds = os.path.join(tmpdirname, "all_augustus_preds.gff3")
        with open(combined_preds, "w") as outfile:
            for fname in aug_preds:
                with open(fname) as infile:
                    for line in infile:
                        outfile.write(line)
        # now join them all
        subprocess.run([JOINPREDS], stdin=combined_preds, stdout=predictions)
    # finally parse the combined output and be done
    parse_augustus_gff3(predictions)
    elapsed = time.time() - time_start
    elapsed_str = time.strftime("%Hh%Mm%Ss", time.gmtime(elapsed))
    # Log the completion message using the provided log function
    if hasattr(log, "info"):
        log.info(f"Augustus took {elapsed_str} to predict genes on {genome}")
    else:
        log(f"Augustus took {elapsed_str} to predict genes on {genome}")
    return 0


def rangify_genome(genome, overlap=20000):
    """
    Generate ranges for a given genome by breaking large contigs into chunks with optional overlap.

    This function processes the genome file, dividing large contigs into smaller chunks to improve processing speed,
    particularly for tools like Augustus that are slow with large contigs.

    Args:
        genome (str): Path to the genome file in FASTA format.
        overlap (int, optional): Overlap size between chunks. Defaults to 20000.

    Returns:
        dict: A dictionary containing ranges for each contig in the genome.
    """
    # augustus is really slow if given large contigs, break these up into chunks seems faster
    # this function will return dictionary of ranges
    ranges = {}
    for title, seq in pyfastx.Fasta(genome, build_index=False, uppercase=False):
        if len(seq) <= 1e6:
            ranges[title] = [(1, len(seq))]
        else:
            n_parts = int(len(seq) / 1e6 + 1)
            chunks = len(seq) / n_parts
            for i in range(0, n_parts):
                if i == 0:
                    start = 1
                    end = int(chunks + overlap)
                else:
                    start = int(end - overlap)
                    end = int(start + chunks + overlap)
                if end > len(seq):
                    end = len(seq)
                if title not in ranges:
                    ranges[title] = [(start, end)]
                else:
                    ranges[title].append((start, end))
    return ranges


def parse_augustus_gff3(aug, hiq_support=90):
    """
    Parse an Augustus GFF3 file to filter gene predictions with supporting evidence.

    This function processes an Augustus GFF3 file, identifies gene predictions with transcript support,
    and rewrites the GFF3 file with updated fields based on the level of support.

    Args:
        aug (str): Path to the Augustus GFF3 file.
        hiq_support (int, optional): Minimum percentage of transcript support for high-quality predictions. Defaults to 90.

    Returns:
        None
    """
    # this will look for gene predictions that have supporting evidence
    # will also re-write GFF3 properly
    bak = f"{aug}.bak"
    os.rename(aug, bak)
    with open(aug, "w") as outfile:
        outfile.write("##gff-version 3\n")
    tmp_out = aug + ".tmp"
    try:
        with open(tmp_out, "w") as outfile, open(bak, "r") as augustus:
            for pred in readBlocks(augustus, "# start gene"):
                if not pred:
                    continue
                if pred[0].startswith("# This output") or pred[0].startswith(
                    "##gff-version 3"
                ):
                    continue
                geneID = ""
                support_val = 0.0
                gfflines = []
                for line in pred:
                    line = line.rstrip("\r\n")
                    if line.startswith("# start gene"):
                        geneID = line.strip().split()[-1]
                    elif line.startswith("# % of transcript supported by hints"):
                        try:
                            support_val = float(line.strip().split()[-1])
                        except (ValueError, IndexError):
                            support_val = 0.0
                    elif not line.startswith("#"):
                        if (
                            "\tgene\t" in line
                            or "\ttranscript\t" in line
                            or "\tCDS\t" in line
                        ):
                            gfflines.append(line.split("\t"))
                ex_count = 0
                source_tag = "augustus-hiq" if support_val >= hiq_support else "augustus"
                for x in gfflines:
                    if len(x) < 9:
                        continue
                    x[5] = "."
                    x[8] = x[8].replace(geneID, f"{x[0]}-{geneID}")
                    x[1] = source_tag
                    if x[2] == "transcript":
                        x[2] = "mRNA"
                        ex_count = 0
                    outfile.write("{}\n".format("\t".join(x)))
                    if x[2] == "CDS":
                        x[2] = "exon"
                        ex_count += 1
                        x[8] = x[8].replace(".cds", f".exon{ex_count}")
                        x[7] = "."
                        outfile.write("{}\n".format("\t".join(x)))
        os.replace(tmp_out, aug)
    finally:
        if os.path.exists(tmp_out):
            os.remove(tmp_out)
    os.remove(bak)


def train_augustus(
    genome,
    train_gff,
    test_models,
    species=None,
    minintron=10,
    maxintron=3000,
    folder="/tmp",
    log=sys.stderr.write,
    optimize=False,
    n_train=150,
    cpus=1,
):
    """
    Train an Augustus model using the provided genome and training data.

    Args:
        genome (str): Path to the genome file.
        train_gff (str): Path to the training GFF file.
        test_models (dict): Dictionary of test models.
        species (str, optional): Species name for training. Defaults to None.
        minintron (int, optional): Minimum intron length. Defaults to 10.
        maxintron (int, optional): Maximum intron length. Defaults to 3000.
        folder (str, optional): Folder path for temporary files. Defaults to "/tmp".
        log (function, optional): Logging function. Defaults to sys.stderr.write.
        optimize (bool or str, optional): Flag to optimize training. Defaults to False.
        n_train (int, optional): Number of training instances. Defaults to 150.
        cpus (int, optional): Number of CPUs to use. Defaults to 1.

    Returns:
        dict: Dictionary containing the location of the trained model, species name, and training results.
    """
    # get augustus training scripts
    OPTIMIZE = which_path("optimize_augustus.pl")
    NEW_SPECIES = which_path("new_species.pl")

    if not OPTIMIZE and env["AUGUSTUS_BASE"]:
        p = os.path.join(env["AUGUSTUS_BASE"], "optimize_augustus.pl")
        if os.path.isfile(p):
            OPTIMIZE = p
    if not NEW_SPECIES and env["AUGUSTUS_BASE"]:
        p = os.path.join(env["AUGUSTUS_BASE"], "new_species.pl")
        if os.path.isfile(p):
            NEW_SPECIES = p
    if optimize and not OPTIMIZE:
        raise Exception(
            "Missing optimize_augustus.pl script, ensure that the augustus scripts directory is in your PATH"
        )
    if not (optimize and optimize is not True) and not NEW_SPECIES:
        raise Exception(
            "Missing new_species.pl script, ensure that the augustus scripts directory is in your PATH"
        )
    if not env.get("AUGUSTUS_CONFIG") or not os.path.isdir(env["AUGUSTUS_CONFIG"]):
        raise RuntimeError(
            "AUGUSTUS_CONFIG_PATH is not set or does not point to a valid directory"
        )

    if not species:
        species = str(uuid.uuid4())

    # isolate training files in separate folder
    tmpdir = os.path.join(folder, "augustus")
    if os.path.isdir(tmpdir):
        shutil.rmtree(tmpdir)
    os.makedirs(tmpdir)
    os.makedirs(os.path.join(tmpdir, "species"))

    train_start = time.time()
    # for augustus training needs to be in genbank format
    trainingset = os.path.join(tmpdir, "augustus.training.gb")

    gb_total, _ = gff3_to_gbio(
        genome,
        train_gff,
        trainingset,
        train_test=bool(optimize),
        offset=1000,
        lowercase=True,
    )

    # copy over augustus training files/dirs you'll need
    shutil.copytree(
        os.path.join(env["AUGUSTUS_CONFIG"], "species", "generic"),
        os.path.join(tmpdir, "species", "generic"),
    )
    shutil.copytree(
        os.path.join(env["AUGUSTUS_CONFIG"], "parameters"),
        os.path.join(tmpdir, "parameters"),
    )
    shutil.copytree(
        os.path.join(env["AUGUSTUS_CONFIG"], "model"),
        os.path.join(tmpdir, "model"),
    )
    shutil.copytree(
        os.path.join(env["AUGUSTUS_CONFIG"], "extrinsic"),
        os.path.join(tmpdir, "extrinsic"),
    )
    shutil.copytree(
        os.path.join(env["AUGUSTUS_CONFIG"], "profile"),
        os.path.join(tmpdir, "profile"),
    )
    # optimize from an existing training set
    train_log = os.path.join(tmpdir, "augustus_training.log")
    if optimize and optimize is not True:
        shutil.copytree(
            os.path.join(env["AUGUSTUS_CONFIG"], "species", optimize),
            os.path.join(tmpdir, "species", species),
        )
        # rename only basename inside species directory (never parent paths)
        species_dir = os.path.join(tmpdir, "species", species)
        for fname in os.listdir(species_dir):
            src_path = os.path.join(species_dir, fname)
            if not os.path.isfile(src_path):
                continue
            new_fname = fname.replace(optimize, species)
            dst_path = os.path.join(species_dir, new_fname)
            if "parameters.cfg" in fname:
                tmp_cfg = dst_path + ".tmp"
                with open(src_path, "r") as infile, open(tmp_cfg, "w") as outfile:
                    for line in infile:
                        outfile.write(line.replace(optimize, species))
                os.replace(tmp_cfg, dst_path)
                if dst_path != src_path:
                    os.remove(src_path)
            elif dst_path != src_path:
                os.rename(src_path, dst_path)
        # see what initial results are
        aug_init_training = os.path.join(tmpdir, "augustus.initial.training.txt")
        init_train = test_augustus_predictions(
            tmpdir, species, trainingset, aug_init_training
        )
        if hasattr(log, "info"):
            log.info(f"Augustus initial training results:\n{init_train}")
        else:
            log(f"Augustus initial training results:\n{init_train}")
        optimize_cmd = [
            OPTIMIZE,
            f"--AUGUSTUS_CONFIG_PATH={tmpdir}",
            f"--species={species}",
            "--UTR=off",
            f"--cpus={cpus}",
            "--rounds=1",
            f"{os.path.basename(trainingset)}",
        ]
        with open(train_log, "w") as logfile:
            if hasattr(log, "debug"):
                log.debug(f"{' '.join(optimize_cmd)}")
            else:
                log(f"{' '.join(optimize_cmd)}")
            subprocess.run(
                optimize_cmd, cwd=tmpdir, stdout=logfile, stderr=logfile, check=True
            )
    else:
        new_species_cmd = [
            NEW_SPECIES,
            f"--AUGUSTUS_CONFIG_PATH={tmpdir}",
            f"--species={species}",
        ]

        etraining_cmd = [
            "etraining",
            f"--species={species}",
            f"--AUGUSTUS_CONFIG_PATH={tmpdir}",
            f"{os.path.basename(trainingset)}",
        ]
        with open(train_log, "w") as logfile:
            if hasattr(log, "debug"):
                log.debug(f"{' '.join(new_species_cmd)}")
            else:
                log(f"{' '.join(new_species_cmd)}")
            subprocess.run(new_species_cmd, stdout=logfile, stderr=logfile, check=True)
            if hasattr(log, "debug"):
                log.debug(f"{' '.join(etraining_cmd)}")
            else:
                log(f"{' '.join(etraining_cmd)}")
            subprocess.run(
                etraining_cmd, cwd=tmpdir, stdout=logfile, stderr=logfile, check=True
            )

        # see if optimize is True
        if optimize and optimize is True:
            aug_init_training = os.path.join(tmpdir, "augustus.initial.training.txt")
            init_train = test_augustus_predictions(
                tmpdir, species, trainingset, aug_init_training
            )
            if hasattr(log, "info"):
                log.info(f"Augustus initial training results:\n{init_train}")
            else:
                log(f"Augustus initial training results:\n{init_train}")
            optimize_cmd = [
                OPTIMIZE,
                f"--AUGUSTUS_CONFIG_PATH={tmpdir}",
                f"--species={species}",
                "--UTR=off",
                f"--cpus={cpus}",
                "--rounds=1",
                f"{os.path.basename(trainingset)}",
            ]
            with open(train_log, "a") as logfile:
                if hasattr(log, "debug"):
                    log.debug(f"{' '.join(optimize_cmd)}")
                else:
                    log(f"{' '.join(optimize_cmd)}")
                subprocess.run(
                    optimize_cmd, cwd=tmpdir, stdout=logfile, stderr=logfile, check=True
                )

    # now predict the test to see accuracy
    init_train = test_training(
        species,
        test_models,
        tmpdir,
        tool="augustus",
        aug_config_dir=tmpdir,
        cpus=cpus,
        log=log,
    )
    train_elapsed = time.strftime("%H:%M:%S", time.gmtime(time.time() - train_start))
    if hasattr(log, "info"):
        log.info(
            "Initial training completed in {}s\n{}".format(
                train_elapsed, json.dumps(init_train, indent=2, default=str)
            )
        )
    else:
        log(
            "Initial training completed in {}s\n{}".format(
                train_elapsed, json.dumps(init_train, indent=2, default=str)
            )
        )
    # aug_final_training = os.path.join(tmpdir, "augustus.final.training.txt")
    # final_train = test_augustus_predictions(
    #    tmpdir, species, trainingset, aug_final_training
    # )
    # log.info(f"Augustus final training results:\n{final_train}")

    # now return output
    return {
        "location": os.path.abspath(tmpdir),
        "species": species,
        "train_results": init_train,
    }


def test_augustus_predictions(config_dir, species, trainingset, output):
    """
    Test Augustus predictions against a reference set and output the comparison results.

    This function compares the predicted gene models from Augustus with a reference set of gene models,
    evaluates the accuracy, and writes the results to an output file.

    Args:
        predictions (str): Path to the file containing Augustus predictions in GFF3 format.
        reference (str): Path to the reference gene models file in GFF3 format.
        output (str): Path to save the comparison results.
        log (function, optional): Logger function for writing debug and error messages. Defaults to sys.stderr.write.

    Returns:
        None
    """
    aug_cmd = [
        "augustus",
        f"--AUGUSTUS_CONFIG_PATH={config_dir}",
        f"--species={species}",
        f"{trainingset}.test",
    ]
    with open(output, "w") as initrain:
        subprocess.run(aug_cmd, stdout=initrain, check=True)

    train_results = getTrainResults(output)
    trainTable = [
        ["Feature", "Specificity", "Sensitivity"],
        [
            "nucleotides",
            "{:.1%}".format(train_results[0]),
            "{:.1%}".format(train_results[1]),
        ],
        [
            "exons",
            "{:.1%}".format(train_results[2]),
            "{:.1%}".format(train_results[3]),
        ],
        [
            "genes",
            "{:.1%}".format(train_results[4]),
            "{:.1%}".format(train_results[5]),
        ],
    ]
    train_table = print_table(trainTable, return_str=True)
    return train_table


def getTrainResults(input):
    """
    Read a file containing training results and extract specific values related to nucleotide, exon, and gene levels.

    This function processes the input file to find lines starting with "nucleotide level", "exon level", and "gene level",
    extracts relevant values from these lines, and returns them as a tuple of floats.

    Args:
        input (str): Path to the file containing training results.

    Returns:
        tuple: A tuple containing six float values:
            - Two values from the nucleotide level line.
            - Two values from the exon level line.
            - Two values from the gene level line.
    """
    with open(input, "r") as train:
        for line in train:
            try:
                line = line.decode("utf-8")
            except AttributeError:
                pass
            line = line.rstrip()
            if line.startswith("nucleotide level"):
                line = line.replace(" ", "")
                values1 = line.split("|")  # get [1] and [2]
            if line.startswith("exon level"):
                line = line.replace(" ", "")  # get [6] and [7]
                values2 = line.split("|")
            if line.startswith("gene level"):
                line = line.replace(" ", "")
                values3 = line.split("|")  # get [6] and [7]
        return (
            float(values1[1]),
            float(values1[2]),
            float(values2[6]),
            float(values2[7]),
            float(values3[6]),
            float(values3[7]),
        )


def prot_alignments_to_hints(file):
    """
    Extract information from a GFF3 exonerate file to generate hints for gene prediction.

    This function processes the input file to create a contig-keyed dictionary with specific formatting rules,
    mimicking the exonerate2hints conversion. It adjusts CDS parts and introns to generate structured hints.

    Args:
        file (str): Path to the GFF3 exonerate file.

    Returns:
        dict: A dictionary where keys are contigs and values are lists of formatted hint lines.
    """
    # mimic exonerate2hints from GFF3 exonerate file
    # CDSpart +/- 15 bp to each match
    # intron as is
    # return a contig keyed dictionary with lines written as lists
    """
    #gff3 via EVM
    scaffold_20 exonerate   nucleotide_to_protein_match 225035  225823  82.13   +   .   ID=match.11677.2;Target=VC83_07547 1 96
    scaffold_20 exonerate   nucleotide_to_protein_match 53957   54342   92.93   +   .   ID=match.11677.3;Target=VC83_02595 1 129
    scaffold_20 exonerate   nucleotide_to_protein_match 54397   54904   92.93   +   .   ID=match.11677.3;Target=VC83_02595 130 299
    scaffold_107    exonerate   nucleotide_to_protein_match 77634   78119   89.95   -   .   ID=match.11677.5;Target=VC83_08471 1 163
    scaffold_107    exonerate   nucleotide_to_protein_match 77501   77546   89.95   -   .   ID=match.11677.5;Target=VC83_08471 163 178
    scaffold_107    exonerate   nucleotide_to_protein_match 77385   77422   89.95   -   .   ID=match.11677.5;Target=VC83_08471 179 191

    #corresponding exonerate2hints
    scaffold_20 xnt2h   CDSpart 225050  225808  .   +   .   src=XNT;grp=VC83_07547;pri=4
    scaffold_20 xnt2h   CDSpart 53972   54327   .   +   .   src=XNT;grp=VC83_02595;pri=4
    scaffold_20 xnt2h   intron  54343   54396   .   +   .   src=XNT;grp=VC83_02595;pri=4
    scaffold_20 xnt2h   CDSpart 54412   54889   .   +   .   src=XNT;grp=VC83_02595;pri=4
    scaffold_107    xnt2h   CDSpart 77649   78104   .   -   .   src=XNT;grp=VC83_08471;pri=4
    scaffold_107    xnt2h   intron  77547   77633   .   -   .   src=XNT;grp=VC83_08471;pri=4
    scaffold_107    xnt2h   CDSpart 77516   77531   .   -   .   src=XNT;grp=VC83_08471;pri=4
    scaffold_107    xnt2h   intron  77423   77500   .   -   .   src=XNT;grp=VC83_08471;pri=4
    scaffold_107    xnt2h   CDSpart 77400   77407   .   -   .   src=XNT;grp=VC83_08471;pri=4

    """
    Genes = {}
    with open(file, "r") as input:
        for line in input:
            if line.startswith("\n") or line.startswith("#"):
                continue
            line = line.rstrip()
            (
                contig,
                source,
                feature,
                start,
                end,
                score,
                strand,
                phase,
                attributes,
            ) = line.split("\t")
            start = int(start)
            end = int(end)
            ID, Target = (None,) * 2
            info = attributes.split(";")
            for x in info:
                if x.startswith("ID="):
                    ID = x.replace("ID=", "")
                elif x.startswith("Target="):
                    Target = x.replace("Target=", "").split(" ")[0]
            if not ID:
                continue
            if ID not in Genes:
                Genes[ID] = {
                    "id": ID,
                    "target": Target,
                    "loc": [(start, end)],
                    "strand": strand,
                    "contig": contig,
                }
            else:
                Genes[ID]["loc"].append((start, end))
    # now lets sort through and write hints file
    Output = {}
    for k, v in natsorted(list(Genes.items())):
        if v["contig"] not in Output:
            Output[v["contig"]] = []
        if v["strand"] == "+":
            sortedCDS = sorted(v["loc"], key=lambda tup: tup[0])
            for i, x in enumerate(sortedCDS):
                c_start = x[0] + 15
                c_end = x[1] - 15
                if c_start <= c_end:
                    Output[v["contig"]].append(
                        [
                            v["contig"],
                            "xnt2h",
                            "CDSpart",
                            c_start,
                            c_end,
                            ".",
                            v["strand"],
                            ".",
                            f"src=XNT;grp={v['target']};pri=4",
                        ]
                    )
                if i + 1 < len(sortedCDS):
                    intron_start = x[1] + 1
                    intron_end = sortedCDS[i + 1][0] - 1
                    if intron_start <= intron_end:
                        Output[v["contig"]].append(
                            [
                                v["contig"],
                                "xnt2h",
                                "intron",
                                intron_start,
                                intron_end,
                                ".",
                                v["strand"],
                                ".",
                                f"src=XNT;grp={v['target']};pri=4",
                            ]
                        )
        else:
            sortedCDS = sorted(v["loc"], key=lambda tup: tup[0], reverse=True)
            for i, x in enumerate(sortedCDS):
                c_start = x[0] + 15
                c_end = x[1] - 15
                if c_start <= c_end:
                    Output[v["contig"]].append(
                        [
                            v["contig"],
                            "xnt2h",
                            "CDSpart",
                            c_start,
                            c_end,
                            ".",
                            v["strand"],
                            ".",
                            f"src=XNT;grp={v['target']};pri=4",
                        ]
                    )
                if i + 1 < len(sortedCDS):
                    intron_start = sortedCDS[i + 1][1] + 1
                    intron_end = x[0] - 1
                    if intron_start <= intron_end:
                        Output[v["contig"]].append(
                            [
                                v["contig"],
                                "xnt2h",
                                "intron",
                                intron_start,
                                intron_end,
                                ".",
                                v["strand"],
                                ".",
                                f"src=XNT;grp={v['target']};pri=4",
                            ]
                        )
    return Output


def alignments2dict(input, Genes):
    """
    Parse a transcript_alignments file and create a dictionary structure for each alignment.

    This function reads a transcript_alignments file, processes each line to extract relevant information,
    and populates a dictionary with alignment details such as mRNA coordinates, strand, percent identity,
    and additional attributes.

    Args:
        input (str): Path to the transcript_alignments file.
        Genes (dict): Dictionary to store the gene information.

    Returns:
        dict: Updated Genes dictionary with alignment information.
    """
    with open(input, "r") as infile:
        for line in infile:
            if line.startswith("\n") or line.startswith("#"):
                continue
            line = line.rstrip()
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            (
                contig,
                source,
                feature,
                start,
                end,
                score,
                strand,
                phase,
                attributes,
            ) = cols[:9]
            start = int(start)
            end = int(end)
            ID, Target, Extra = (None,) * 3
            for x in attributes.split(";"):
                if x.startswith("ID="):
                    ID = x.replace("ID=", "")
                elif x.startswith("Target="):
                    parts = x.split(" ", 1)
                    Target = parts[0].replace("Target=", "")
                    Extra = parts[1] if len(parts) > 1 else ""
            if not ID:
                continue
            if ID not in Genes:
                Genes[ID] = {
                    "mRNA": [(start, end)],
                    "strand": strand,
                    "pident": [score],
                    "location": (start, end),
                    "contig": contig,
                    "extra": [Extra],
                }
            else:
                if contig != Genes[ID]["contig"]:
                    continue
                elif strand != Genes[ID]["strand"]:
                    continue
                else:
                    Genes[ID]["mRNA"].append((start, end))
                    Genes[ID]["pident"].append(score)
                    Genes[ID]["extra"].append(Extra)
                    # double check mRNA features are contained in gene coordinates
                    if start < Genes[ID]["location"][0]:
                        Genes[ID]["location"] = (start, Genes[ID]["location"][1])
                    if end > Genes[ID]["location"][1]:
                        Genes[ID]["location"] = (Genes[ID]["location"][0], end)
    return Genes


def introns_from_exons(input):
    """
    Generate a list of introns based on a list of exons.

    This function processes a list of exon tuples, where each tuple contains the start and end positions of an exon,
    and calculates the intron positions between consecutive exons.

    Args:
        input (list): A list of tuples representing exons, where each tuple contains the start and end positions of an exon.

    Returns:
        list: A list of tuples representing introns, where each tuple contains the start and end positions of an intron.
    """
    introns = []
    if len(input) > 1:
        for x in range(len(input) - 1):
            intron_start = input[x][1] + 1
            intron_end = input[x + 1][0] - 1
            if intron_start <= intron_end:
                introns.append((intron_start, intron_end))
    return introns


def dict2hints(input):
    """
    Generate an Augustus hints file from a simple alignments dictionary.

    This function takes a dictionary containing alignment information, sorts the annotations by contig and start location,
    and generates hints for Augustus by processing exons and introns.

    Args:
        input (dict): A dictionary containing alignment information.

    Returns:
        dict: A dictionary representing the Augustus hints file, where keys are contigs and values are lists of hint lines.
    """
    from collections import OrderedDict

    def _sortDict(d):
        return (d[1]["contig"], d[1]["location"][0])

    # sort the annotations by contig and start location
    sGenes = natsorted(iter(input.items()), key=_sortDict)
    sortedGenes = OrderedDict(sGenes)
    Output = {}
    for k, v in list(sortedGenes.items()):
        if v["contig"] not in Output:
            Output[v["contig"]] = []
        sortedExons = sorted(v["mRNA"], key=lambda tup: tup[0])
        introns = introns_from_exons(sortedExons)
        for i, exon in enumerate(sortedExons):
            if i == 0 or i == len(sortedExons) - 1:
                Output[v["contig"]].append(
                    [
                        v["contig"],
                        "b2h",
                        "ep",
                        exon[0],
                        exon[1],
                        0,
                        v["strand"],
                        ".",
                        f"grp={k};pri=4;src=E",
                    ]
                )
            else:
                Output[v["contig"]].append(
                    [
                        v["contig"],
                        "b2h",
                        "exon",
                        exon[0],
                        exon[1],
                        0,
                        v["strand"],
                        ".",
                        f"grp={k};pri=4;src=E",
                    ]
                )
        if len(introns) > 0:
            for z in introns:
                Output[v["contig"]].append(
                    [
                        v["contig"],
                        "b2h",
                        "intron",
                        z[0],
                        z[1],
                        1,
                        v["strand"],
                        ".",
                        f"grp={k};pri=4;src=E",
                    ]
                )
    return Output


def evidence2hints(prot, tran, all_contigs, outdir):
    """
    Generate hints files for Augustus based on protein and transcript alignments for each contig.

    This function processes protein and transcript alignment files to create hints for gene prediction.
    It combines and sorts the hints for each contig and writes them to separate files, utilizing the
    Augustus script `join_mult_hints.pl` to merge the hints.

    Args:
        prot (str): Path to the protein alignments file.
        tran (str): Path to the transcript alignments file.
        all_contigs (list): List of paths to all contig FASTA files.
        outdir (str): Path to the output directory to store the hints files.

    Returns:
        None
    """
    # get augustus script
    JOINHINTS = which_path("join_mult_hints.pl")
    if not JOINHINTS:
        if env["AUGUSTUS_BASE"]:
            p = os.path.join(env["AUGUSTUS_BASE"], "join_mult_hints.pl")
            if os.path.isfile(p):
                JOINHINTS = p
    # parse the alignments, combine, sort, write hints to file per contig
    pHints = {}
    tHints = {}
    if checkfile(prot):
        pHints = prot_alignments_to_hints(prot)
    if checkfile(tran):
        t = {}
        t = alignments2dict(tran, t)
        tHints = dict2hints(t)
    for contig in all_contigs:
        contig = os.path.basename(contig).replace(".fasta", "")
        cHints = []
        if contig in pHints:
            cHints += pHints[contig]
        if contig in tHints:
            cHints += tHints[contig]
        # now sort and write, pipe output to augustus join_multi_hints.pl
        if len(cHints) > 0:
            finalhints = os.path.join(outdir, f"{contig}.fasta.hintsfile")
            with open(finalhints, "w") as outfile:
                p = subprocess.Popen([JOINHINTS], stdin=subprocess.PIPE, stdout=outfile)
                for h in natsorted(cHints, key=lambda x: (x[3], x[4], x[2], x[1])):
                    try:
                        p.stdin.write(
                            "{}\n".format("\t".join([str(x) for x in h])).encode()
                        )
                    except IOError as e:
                        if e.errno == errno.EPIPE or e.errno == errno.EINVAL:
                            # Stop loop on "Invalid pipe" or "Invalid argument".
                            # No sense in continuing with broken pipe.
                            break
                        else:
                            # Raise any other error.
                            raise
                p.stdin.close()
                p.wait()


def gff3_models_to_hints(
    gff3_file,
    out_dir,
    all_contigs,
    priority=4,
    source="E",
    min_intron=11,
    max_intron=3000,
    suffix=".ont_hints.gff",
):
    """Convert splice-corrected GFF3 gene models into per-contig Augustus/GeneMark hint files.

    Streams exon rows grouped by transcript ``Parent`` ID (no genome FASTA reload) and writes
    ``exonpart`` (terminal exons), ``exon`` (internal exons), ``intron``, ``dss``, and ``ass``
    hints matching ``annorefine bam2hints`` coordinates and strand conventions.

    Args:
        gff3_file (str): Input GFF3 file (e.g. from ``annorefine.denovo(long_reads=True)``).
        out_dir (str): Directory where per-contig hint files are written.
        all_contigs (list): Contig FASTA paths; only matching basenames (without ``.fasta``) are emitted.
        priority (int, optional): Hint priority (``pri=``). Defaults to 4.
        source (str, optional): Hint source tag (``src=``). Defaults to "E".
        min_intron (int, optional): Minimum intron length (bp). Defaults to 11.
        max_intron (int, optional): Maximum intron length (bp). Defaults to 3000.
        suffix (str, optional): Output filename suffix appended to each contig FASTA basename.

    Returns:
        dict[str, str]: Mapping of contig FASTA basename -> generated hint file path.
    """
    if not checkfile(gff3_file):
        return {}

    contig_to_basename = {}
    for contig_path in all_contigs:
        c_name = os.path.basename(contig_path)
        c_stem = c_name[:-6] if c_name.endswith(".fasta") else os.path.splitext(c_name)[0]
        contig_to_basename[c_stem] = c_name

    # Collect exon spans per (contig_stem, strand, parent_tx_id)
    tx_exons = {}
    with open(gff3_file, "r") as infile:
        for line in infile:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 9 or cols[2] != "exon":
                continue
            c_stem = cols[0]
            if c_stem not in contig_to_basename:
                continue
            try:
                start = int(cols[3])
                end = int(cols[4])
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            strand = cols[6] if cols[6] in ("+", "-") else "."
            parent_ids = []
            for attr in cols[8].split(";"):
                if attr.startswith("Parent="):
                    parent_ids = [p.strip() for p in attr[7:].split(",") if p.strip()]
                    break
            if not parent_ids:
                continue
            for pid in parent_ids:
                tx_exons.setdefault((c_stem, strand, pid), []).append((start, end))

    hints_by_contig = {}
    attr_tail = f"pri={priority};src={source}"
    for (c_stem, strand, _pid), exons in tx_exons.items():
        exons.sort(key=lambda seg: (seg[0], seg[1]))
        bucket = hints_by_contig.setdefault(c_stem, [])
        n_exons = len(exons)
        for idx, (ex_start, ex_end) in enumerate(exons):
            ftype = "exonpart" if (idx == 0 or idx == n_exons - 1) else "exon"
            bucket.append((ex_start, ex_end, ftype, strand, 0))
            if idx < n_exons - 1:
                intron_start = ex_end + 1
                intron_end = exons[idx + 1][0] - 1
                intron_len = intron_end - intron_start + 1
                if intron_len >= min_intron and (max_intron <= 0 or intron_len <= max_intron):
                    bucket.append((intron_start, intron_end, "intron", strand, 1))
                    if strand == "-":
                        dss_pos, ass_pos = intron_end, intron_start
                    else:
                        dss_pos, ass_pos = intron_start, intron_end
                    bucket.append((dss_pos, dss_pos, "dss", strand, 0))
                    bucket.append((ass_pos, ass_pos, "ass", strand, 0))

    os.makedirs(out_dir, exist_ok=True)
    written = {}
    for c_stem, rows in hints_by_contig.items():
        if not rows:
            continue
        rows.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
        c_name = contig_to_basename[c_stem]
        out_path = os.path.join(out_dir, f"{c_name}{suffix}")
        with open(out_path, "w") as outfile:
            for start, end, ftype, strand, score in rows:
                outfile.write(
                    f"{c_stem}\tb2h\t{ftype}\t{start}\t{end}\t{score}\t{strand}\t.\t{attr_tail}\n"
                )
        written[c_name] = out_path
    return written


def calculate_similarity(query, reference):
    """
    Calculate annotation edit distance (AED) and other metrics between two sets of coordinates.

    This function computes the AED, sensitivity, and precision at both nucleotide and exon levels
    by comparing query and reference coordinate sets. It evaluates true positives, false negatives,
    and false positives to derive these metrics.

    AED = 1 - (SN + SP / 2)
    SN = fraction of ref predicted
    SP = fraction query overlapping the ref

    And also return bases, exon, and gene level metrics
    Sensitivity = TP / (TP+FN)
    Precision =   TP / (TP+FP)

    TP = true positives: query bases/features which agree with ref bases/features
    FN = false negatives: reference bases/features which are missing in the query bases/features
    FP = false positives: query bases/features which are missing in the reference bases/features

    Args:
        query (list of tuples): List of tuples representing query coordinates.
        reference (list of tuples): List of tuples representing reference coordinates.

    Returns:
        tuple: A tuple containing the following metrics:
            - AED (float): Annotation Edit Distance.
            - nuc_sense (float): Nucleotide level sensitivity.
            - nuc_prec (float): Nucleotide level precision.
            - exon_sense (float): Exon level sensitivity.
            - exon_prec (float): Exon level precision.
    """

    def _normalize(intervals):
        return sorted((min(a, b), max(a, b)) for a, b in intervals)

    def _merge(intervals):
        if not intervals:
            return []
        merged = [list(intervals[0])]
        for s, e in intervals[1:]:
            if s <= merged[-1][1] + 1:
                if e > merged[-1][1]:
                    merged[-1][1] = e
            else:
                merged.append([s, e])
        return [(s, e) for s, e in merged]

    def _length(list_tup):
        return sum(e - s + 1 for s, e in list_tup)

    def _overlap_len(a_merged, b_merged):
        i = 0
        j = 0
        total = 0
        while i < len(a_merged) and j < len(b_merged):
            lo = max(a_merged[i][0], b_merged[j][0])
            hi = min(a_merged[i][1], b_merged[j][1])
            if lo <= hi:
                total += hi - lo + 1
            if a_merged[i][1] < b_merged[j][1]:
                i += 1
            else:
                j += 1
        return total

    norm_q = _normalize(query)
    norm_r = _normalize(reference)
    if norm_q == norm_r:
        if not norm_r:
            return 0.000, 1.00, 1.00, 1.00, 1.00
        return 0.000, 1.00, 1.00, 1.00, 1.00
    if not norm_q or not norm_r:
        return 1.000, 0.00, 0.00, 0.00, 0.00

    merged_q = _merge(norm_q)
    merged_r = _merge(norm_r)
    qLen = _length(merged_q)
    rLen = _length(merged_r)
    TPbases = _overlap_len(merged_q, merged_r)
    nuc_sense = TPbases / rLen if rLen > 0 else 0.0
    nuc_prec = TPbases / qLen if qLen > 0 else 0.0

    qry_set = set(norm_q)
    ref_set = set(norm_r)
    eTP = len(qry_set & ref_set)
    eFP = len(qry_set - ref_set)
    eFN = len(ref_set - qry_set)
    exon_sense = eTP / (eTP + eFN) if (eTP + eFN) > 0 else 0.0
    exon_prec = eTP / (eTP + eFP) if (eTP + eFP) > 0 else 0.0

    AED = 1.0 - ((nuc_sense + nuc_prec) / 2.0)
    return AED, nuc_sense, nuc_prec, exon_sense, exon_prec


def test_training(
    train_data,
    test_models,
    tmpdir,
    tool="glimmerhmm",
    aug_config_dir=".",
    log=sys.stderr.write,
    cpus=1,
):
    """
    Test the model with training data that it has never seen before.

    This function evaluates the performance of a gene prediction model using unseen training data. It writes the model test DNA, runs the test on the test contigs using the specified tool, and calculates various metrics such as Annotation Edit Distance (AED), sensitivity, and precision at nucleotide and exon levels.

    Args:
        train_data (str): Path to the training data file.
        test_models (dict): Dictionary containing test models with their respective training DNA and coordinates.
        tmpdir (str): Path to the temporary directory for storing intermediate files.
        tool (str, optional): The gene prediction tool to use. Options are "glimmerhmm", "snap", "augustus", or "genemark". Defaults to "glimmerhmm".
        aug_config_dir (str, optional): Path to the Augustus configuration directory. Defaults to ".".
        log (function, optional): Logger function for writing debug and error messages. Defaults to sys.stderr.write.
        cpus (int, optional): Number of parallel worker threads for per-contig tools. Defaults to 1.

    Returns:
        dict: A dictionary containing the evaluation results, including AED, nucleotide sensitivity, nucleotide precision, exon sensitivity, exon precision, gene sensitivity, and gene precision.
    """
    if not test_models:
        return {
            "tool": tool,
            "model": os.path.basename(train_data),
            "n_test_genes": 0,
            "ref_genes_found": 0,
            "ref_genes_missed": 0,
            "extra_query_genes": 0,
            "average_aed": 1.0,
            "nucleotide_sensitivity": 0.0,
            "nucleotide_precision": 0.0,
            "exon_sensitivity": 0.0,
            "exon_precision": 0.0,
            "gene_sensitivity": 0.0,
            "gene_precision": 0.0,
        }

    test_dir = os.path.join(tmpdir, "test")
    os.makedirs(test_dir, exist_ok=True)
    contigs = []
    for k, v in test_models.items():
        dest = os.path.join(test_dir, f"{k}.fa")
        contigs.append(dest)
        if not os.path.isfile(dest):
            with open(dest, "w") as outfile:
                outfile.write(f">{k}\n{softwrap(v['train_dna'])}\n")

    def _add_pred(preds_dict, contig_id, gene_id, start, end, strand):
        s, e = (start, end) if start <= end else (end, start)
        ctg_entry = preds_dict.setdefault(contig_id, {})
        gene_entry = ctg_entry.setdefault(gene_id, {"coords": [], "strand": strand})
        gene_entry["coords"].append((s, e))

    def _write_combined_fasta():
        combined = os.path.join(test_dir, "test_all.fa")
        if not os.path.isfile(combined):
            with open(combined, "w") as outfile:
                for k, v in test_models.items():
                    outfile.write(f">{k}\n{softwrap(v['train_dna'])}\n")
        return combined

    preds = {}
    if tool == "glimmerhmm":
        glimmer_bin = which_path("glimmerhmm")
        if not glimmer_bin:
            raise FileNotFoundError("glimmerhmm executable not found in PATH")
        train_abs = os.path.abspath(train_data)

        def _run_glimmer_contig(c_path):
            rows = []
            cmd = [glimmer_bin, os.path.abspath(c_path), train_abs, "-g", "-f", "-n", "1"]
            with tempfile.TemporaryDirectory() as tmpdirname:
                for line in execute(cmd, cwd=tmpdirname):
                    if line.count("\t") == 8:
                        cols = line.rstrip().split("\t")
                        if cols[2] == "CDS":
                            gID = None
                            for x in cols[8].split(";"):
                                if x.startswith("Parent="):
                                    gID = x.split("=", 1)[-1]
                            if gID:
                                rows.append((cols[0], gID, int(cols[3]), int(cols[4]), cols[6]))
            return rows

        if cpus > 1 and len(contigs) > 1:
            with ThreadPoolExecutor(max_workers=cpus) as ex:
                for rows in ex.map(_run_glimmer_contig, contigs):
                    for ctg, gID, s, e, st in rows:
                        _add_pred(preds, ctg, gID, s, e, st)
        else:
            for c in contigs:
                for ctg, gID, s, e, st in _run_glimmer_contig(c):
                    _add_pred(preds, ctg, gID, s, e, st)

    elif tool == "snap":
        combined = _write_combined_fasta()
        cmd = ["snap", os.path.abspath(train_data), os.path.abspath(combined)]
        contig = None
        with tempfile.TemporaryDirectory() as tmpdirname:
            for line in execute(cmd, cwd=tmpdirname):
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                if line.startswith(">"):
                    contig = line[1:].split()[0]
                    continue
                parts = line.split("\t")
                if len(parts) < 9 or contig is None:
                    continue
                start = int(parts[1])
                end = int(parts[2])
                strand = parts[3]
                ID = parts[8]
                _add_pred(preds, contig, ID, start, end, strand)

    elif tool == "augustus":
        combined = _write_combined_fasta()
        cmd = [
            "augustus",
            f"--AUGUSTUS_CONFIG_PATH={os.path.abspath(aug_config_dir)}",
            f"--species={train_data}",
            "--gff3=on",
            "--UTR=off",
            "--stopCodonExcludedFromCDS=False",
            f"--extrinsicCfgFile={os.path.join(os.path.dirname(os.path.abspath(__file__)), 'resources', 'extrinsic.E.XNT.RM.cfg')}",
            os.path.abspath(combined),
        ]
        with tempfile.TemporaryDirectory() as tmpdirname:
            for line in execute(cmd, cwd=tmpdirname):
                if line.startswith("#"):
                    continue
                if line.count("\t") == 8:
                    cols = line.rstrip().split("\t")
                    if cols[2] == "CDS":
                        gID = None
                        for x in cols[8].split(";"):
                            if x.startswith("Parent="):
                                gID = x.split("=", 1)[-1]
                        if gID:
                            _add_pred(preds, cols[0], gID, int(cols[3]), int(cols[4]), cols[6])

    elif tool == "genemark":
        mod_name = os.path.basename(train_data)
        mod_dst = os.path.join(test_dir, mod_name)
        if os.path.abspath(train_data) != os.path.abspath(mod_dst):
            shutil.copyfile(train_data, mod_dst)

        def _run_gm_contig(c_path):
            rows = []
            c_base = os.path.basename(c_path)
            g_out_name = c_base + ".gtf"
            g_out = os.path.join(test_dir, g_out_name)
            cmd = [
                "gmhmme3",
                "-f",
                "gtf",
                "-k",
                "0.03",
                "-m",
                mod_name,
                "-o",
                g_out_name,
                c_base,
            ]
            runSubprocess(
                cmd,
                log,
                cwd=test_dir,
                output_filter=_genemark_output_filter,
            )
            if checkfile(g_out):
                with open(g_out) as infile:
                    for line in infile:
                        if not line.strip() or line.startswith("#"):
                            continue
                        if line.count("\t") == 8:
                            cols = line.rstrip().split("\t")
                            if cols[2] == "CDS":
                                gID = None
                                for x in cols[8].split(";"):
                                    x = x.strip()
                                    if x.startswith("gene_id"):
                                        gID = x.split()[-1].replace('"', "")
                                if gID:
                                    rows.append((cols[0], gID, int(cols[3]), int(cols[4]), cols[6]))
            return rows

        if cpus > 1 and len(contigs) > 1:
            with ThreadPoolExecutor(max_workers=cpus) as ex:
                for rows in ex.map(_run_gm_contig, contigs):
                    for ctg, gID, s, e, st in rows:
                        _add_pred(preds, ctg, gID, s, e, st)
        else:
            for c in contigs:
                for ctg, gID, s, e, st in _run_gm_contig(c):
                    _add_pred(preds, ctg, gID, s, e, st)

    # preds is keyed by gene name -> predicted gene id -> {coords, strand}
    data = {
        "aed": [],
        "nucleotide_sensitivity": [],
        "nucleotide_precision": [],
        "exon_sensitivity": [],
        "exon_precision": [],
        "rogue": [],
    }
    total_predicted_models = 0
    for k, v in preds.items():
        if k not in test_models:
            continue
        total_predicted_models += len(v)
        expected_coords = test_models[k]["train_coords"]
        expected_strand = test_models[k]["strand"]
        if len(v) == 1:
            gID = next(iter(v))
            if v[gID]["strand"] != expected_strand:
                data["rogue"].append(gID)
                continue
            aed, nucl_sens, nucl_precise, exon_sens, exon_precise = calculate_similarity(
                sorted(v[gID]["coords"], key=lambda x: x[0]),
                sorted(expected_coords, key=lambda x: x[0]),
            )
            data["aed"].append(aed)
            data["nucleotide_sensitivity"].append(nucl_sens)
            data["nucleotide_precision"].append(nucl_precise)
            data["exon_sensitivity"].append(exon_sens)
            data["exon_precision"].append(exon_precise)
        else:
            best_aed = 1.01
            best_model = None
            best_data = {}
            for m, cds in v.items():
                if cds["strand"] != expected_strand:
                    data["rogue"].append(m)
                    continue
                aed, nucl_sens, nucl_precise, exon_sens, exon_precise = calculate_similarity(
                    sorted(cds["coords"], key=lambda x: x[0]),
                    sorted(expected_coords, key=lambda x: x[0]),
                )
                best_data[m] = [aed, nucl_sens, nucl_precise, exon_sens, exon_precise]
                if aed < best_aed:
                    best_aed = aed
                    best_model = m
            for y, z in best_data.items():
                if y != best_model:
                    if y not in data["rogue"]:
                        data["rogue"].append(y)
                else:
                    data["aed"].append(z[0])
                    data["nucleotide_sensitivity"].append(z[1])
                    data["nucleotide_precision"].append(z[2])
                    data["exon_sensitivity"].append(z[3])
                    data["exon_precision"].append(z[4])

    # Gene-level metrics: exact matches are TP; all non-exact ref genes are FN;
    # all non-exact predicted models are FP.
    gTP = sum(1 for x in data["aed"] if x == 0.00)
    gFN = len(test_models) - gTP
    gFP = max(0, total_predicted_models - gTP)
    gene_sens = gTP / (gTP + gFN) if (gTP + gFN) > 0 else 0.0
    gene_prec = gTP / (gTP + gFP) if (gTP + gFP) > 0 else 0.0
    ref_missed = sum(1 for k in test_models if k not in preds)

    n_scored = len(data["aed"])
    result = {
        "tool": tool,
        "model": os.path.basename(train_data),
        "n_test_genes": len(test_models),
        "ref_genes_found": len(test_models) - ref_missed,
        "ref_genes_missed": ref_missed,
        "extra_query_genes": len(data["rogue"]),
        "average_aed": sum(data["aed"]) / n_scored if n_scored > 0 else 1.0,
        "nucleotide_sensitivity": sum(data["nucleotide_sensitivity"]) / n_scored if n_scored > 0 else 0.0,
        "nucleotide_precision": sum(data["nucleotide_precision"]) / n_scored if n_scored > 0 else 0.0,
        "exon_sensitivity": sum(data["exon_sensitivity"]) / n_scored if n_scored > 0 else 0.0,
        "exon_precision": sum(data["exon_precision"]) / n_scored if n_scored > 0 else 0.0,
        "gene_sensitivity": gene_sens,
        "gene_precision": gene_prec,
    }
    return result
