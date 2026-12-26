import datetime
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from email.utils import parsedate_to_datetime
from urllib.request import urlopen

import pyhmmer
import requests

from .config import env
from .fastx import countfasta
from .log import finishLogging, startLogging, system_info
from .utilities import checkfile, download, load_json

VALID_AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYBXZJUO*]+$", re.IGNORECASE)


def _get_db_dir():
    return env.get("FUNANNOTATE2_DB") or os.environ.get("FUNANNOTATE2_DB")


def _save_dbinfo(database_file, dbinfo):
    tmp_file = f"{database_file}.tmp"
    with open(tmp_file, "w") as dbfile:
        json.dump(dbinfo, dbfile, indent=2)
    os.replace(tmp_file, database_file)


def get_remote_last_modified(url, timeout=10):
    """Return 'YYYY-MM-DD' from the HTTP Last-Modified header, or None."""
    try:
        with requests.head(url, allow_redirects=True, timeout=timeout) as r:
            r.raise_for_status()
            lm = r.headers.get("Last-Modified")
            if lm:
                return parsedate_to_datetime(lm).strftime("%Y-%m-%d")
    except Exception:
        pass
    return None


def install(args):
    """
    Install databases based on user input and update options.

    This function initializes logging and retrieves database download links. It checks
    for existing databases and updates them if necessary, based on user-specified options
    such as force installation or update checks. The function supports installing various
    databases like UniProt, MEROPS, dbCAN, Pfam, and others, and logs the installation
    process and results.

    If the --show option is provided, it displays the currently installed databases
    without performing any installations or updates.

    Parameters:
    - args: Command-line arguments provided by the user.

    Returns:
    - None
    """
    # start logger
    global logger
    logger = startLogging()
    log = logger.info
    system_info(log)

    db_dir = _get_db_dir()
    if not db_dir:
        logger.error(
            "Backend database location $FUNANNOTATE2_DB environment variable has not been defined."
        )
        finishLogging(log, vars(sys.modules[__name__])["__name__"])
        raise SystemExit(1)

    # now get databases and ensure folders exist
    os.makedirs(db_dir, exist_ok=True)
    logger.info(
        f"The backend database location is from the $FUNANNOTATE2_DB env variable: {db_dir}"
    )
    os.makedirs(os.path.join(db_dir, "pretrained"), exist_ok=True)

    global today
    today = datetime.datetime.today().strftime("%Y-%m-%d")

    # pull the database JSON file
    # if text file with DB info is in database folder, parse into Dictionary
    DatabaseFile = os.path.join(db_dir, "funannotate-db-info.json")
    dbinfo = {}
    if checkfile(DatabaseFile):
        dbinfo = load_json(DatabaseFile)

    # If --show option is provided, display the installed databases as JSON and exit
    if hasattr(args, "show") and args.show:
        if not dbinfo:
            logger.info("No databases are currently installed.")
        else:
            # Clean up the database paths to show only filenames for cleaner output
            display_info = {}
            for db_name, db_info in dbinfo.items():
                display_info[db_name] = db_info.copy()
                if "db" in display_info[db_name]:
                    display_info[db_name]["db"] = os.path.basename(
                        display_info[db_name]["db"]
                    )

            # Print as formatted JSON
            logger.info("Currently installed databases:")
            logger.info(json.dumps(display_info, indent=2, sort_keys=True))
        # Finish logging and exit
        finishLogging(log, vars(sys.modules[__name__])["__name__"])
        return

    # Check if --db argument is provided for installation
    if not hasattr(args, "db") or not args.db:
        logger.error(
            "No databases specified for installation. Use -d/--db to specify databases to install."
        )
        finishLogging(log, vars(sys.modules[__name__])["__name__"])
        raise SystemExit(1)

    # Proceed with installation
    if "all" in args.db:
        db2install = [
            "merops",
            "uniprot",
            "dbCAN",
            "pfam",
            "go",
            "mibig",
            "interpro",
            "gene2product",
            "mito",
        ]
    else:
        db2install = args.db

    # load download links from GitHub if possible
    global DBURL
    try:
        logger.info("Retrieving download links from GitHub Repo")
        resp = requests.get(
            "https://raw.githubusercontent.com/nextgenusfs/funannotate2/main/funannotate2/downloads_v2.json",
            timeout=15,
        )
        resp.raise_for_status()
        DBURL = resp.json()["downloads"]
    except Exception as e:
        logger.warning(
            f"Unable to download links from GitHub ({e}), using local copy from funannotate2"
        )
        DBURL = load_json(os.path.join(os.path.dirname(__file__), "downloads_v2.json"))[
            "downloads"
        ]
    logger.info(json.dumps(DBURL, indent=2))

    # let user know what you are doing
    if args.force is False:
        if args.update is True:
            logger.info("Checking for newer versions of database files")
    else:
        logger.info(
            "--force option is passed, will re-download all database and re-format"
        )

    db_dispatch = {
        "uniprot": ("UniProtKB/Swiss-Prot database", "uniprot-release", uniprotDB),
        "mito": ("NCBI RefSeq mitochondrial database", "mito-release", mitoDB),
        "merops": ("MEROPS protease database", "merops", meropsDB),
        "dbCAN": ("dbCAN database", "dbCAN", dbCANDB),
        "pfam": ("Pfam-A database", "pfam-log", pfamDB),
        "go": ("Gene Ontology database", "go", goDB),
        "interpro": ("InterPro database", "interpro-tsv", interproDB),
        "mibig": ("MiBiG database", "mibig", mibigDB),
        "gene2product": ("Gene2Product database", "gene2product", curatedDB),
    }

    # now go through installdbs and download/update/etc
    for x in db2install:
        if x not in db_dispatch:
            logger.warning(f"Unknown database '{x}', skipping.")
            continue
        label, md5_url_key, installer_fn = db_dispatch[x]
        data = dbinfo.get(x) or {}
        if args.force is True:
            data = {}
        elif args.update is True and "md5" in data:
            check = remote_md5_updated(DBURL.get(md5_url_key), data["md5"])
            if check is None:
                logger.warning(
                    f"Unable to verify remote checksum for {label}; keeping existing database"
                )
            elif check is not False:
                logger.info(
                    f"{label} checksum suggests an update: existing={data['md5']} remote={check}"
                )
                data = {}
            else:
                logger.info(f"No change detected in {label}")
        # if its empty then need to run it
        if not data:
            data = installer_fn(wget=args.wget)
            dbinfo[x] = data
            _save_dbinfo(DatabaseFile, dbinfo)

    # for now just output database file as json
    logger.info(f"Database installation complete:\n{json.dumps(dbinfo, indent=2)}")

    # write the database json file atomically
    _save_dbinfo(DatabaseFile, dbinfo)

    # finish
    finishLogging(log, vars(sys.modules[__name__])["__name__"])


def calcmd5remote(url, timeout=60):
    """
    Calculate the MD5 hash of a remote file's headers or a small sample.

    This function tries HTTPS first, then falls back to FTP if needed.

    Parameters:
    - url (str): The URL of the file to calculate the MD5 hash for.
    - timeout (int, optional): Timeout in seconds for the request (default is 60).

    Returns:
    - str or None: The MD5 hash value / header-based identifier of the file, or None on error.
    """
    # Try HTTPS first
    try:
        # First try to get headers only, which is much faster
        with requests.head(url, timeout=timeout, allow_redirects=True) as response:
            response.raise_for_status()

            # Check if we have ETag or Last-Modified headers
            etag = response.headers.get("ETag")
            if etag:
                # Remove quotes if present
                return etag.strip("\"'")

            last_modified = response.headers.get("Last-Modified")
            if last_modified:
                # Use Last-Modified as a proxy for content
                return hashlib.md5(last_modified.encode()).hexdigest()

        # If we don't have useful headers, fall back to sampling the file
        with requests.get(url, stream=True, timeout=timeout) as response:
            response.raise_for_status()

            hash_obj = hashlib.md5()
            total_read = 0
            max_sample = 1024 * 1024  # 1MB sample

            for chunk in response.iter_content(chunk_size=4096):
                if not chunk:
                    break
                total_read += len(chunk)
                hash_obj.update(chunk)
                if total_read >= max_sample:
                    break

            return hash_obj.hexdigest()

    except requests.exceptions.RequestException as e:
        print(f"HTTPS request failed: {str(e)}")

        # If HTTPS fails and the URL is using HTTPS to access an FTP server, try direct FTP
        if url and "ftp." in url and url.startswith("https://"):
            try:
                ftp_url = url.replace("https://", "ftp://")
                print(f"Trying FTP fallback: {ftp_url}")

                with urlopen(ftp_url, timeout=timeout) as remote:
                    hash_obj = hashlib.md5()
                    total_read = 0
                    max_sample = 1024 * 1024  # 1MB sample

                    while True:
                        data = remote.read(4096)
                        if not data or total_read >= max_sample:
                            break
                        total_read += len(data)
                        hash_obj.update(data)

                    return hash_obj.hexdigest()
            except Exception as ftp_e:
                print(f"FTP fallback also failed: {str(ftp_e)}")

        return None


def remote_md5_updated(url, md5):
    newmd5 = calcmd5remote(url)
    if newmd5 is None:
        return None
    if newmd5 == md5:
        return False
    return newmd5


def meropsDB(wget=False):
    db_dir = _get_db_dir()
    fasta = os.path.join(db_dir, "meropsscan.lib")
    filtered = os.path.join(db_dir, "merops.formatted.fa")
    database = os.path.join(db_dir, "merops.dmnd")
    logger.info("Downloading Merops database")
    for x in [fasta, filtered, database]:
        if checkfile(x):
            os.remove(x)
    # get md5 remote to store so update works properly
    md5 = calcmd5remote(DBURL.get("merops"))
    release_date = (
        get_remote_last_modified(DBURL.get("merops"))
        or datetime.date.today().isoformat()
    )
    # download here
    download(DBURL.get("merops"), fasta, wget=wget)

    # reformat fasta headers and drop malformed sequences
    skipped = []
    with (
        open(filtered, "w") as filtout,
        open(fasta, encoding="utf8", errors="ignore") as infile,
    ):
        header = None
        seq_parts = []

        def write_record(hdr, parts):
            if hdr is None:
                return
            seq = "".join(parts)
            if not seq or not VALID_AA_RE.match(seq):
                skipped.append(hdr.split()[0].lstrip(">"))
                return
            filtout.write(f"{hdr}\n{seq}\n")

        for line in infile:
            if line.startswith(">"):
                write_record(header, seq_parts)
                line = line.rstrip()
                if "#" not in line:
                    skipped.append(line.split()[0].lstrip(">"))
                    header = None
                    seq_parts = []
                    continue
                ID = line.split()[0]
                family = line.split("#")[1]
                header = f"{ID} {family}"
                seq_parts = []
            else:
                cleaned = line.strip()
                if cleaned:
                    seq_parts.append(cleaned)
        # flush the final record
        write_record(header, seq_parts)

    if skipped:
        logger.warning(
            f"Skipped {len(skipped)} malformed MEROPS record(s): {', '.join(skipped)}"
        )

    cmd = ["diamond", "makedb", "--in", "merops.formatted.fa", "--db", "merops"]
    logger.info(f"Building diamond database: {' '.join(cmd)}")
    subprocess.run(cmd, cwd=db_dir, check=True)
    num_records = countfasta(filtered)
    return {
        "type": "diamond",
        "db": database,
        "version": release_date,
        "date": release_date,
        "n_records": num_records,
        "md5": md5,
    }


def uniprotDB(wget=False):
    db_dir = _get_db_dir()
    fasta = os.path.join(db_dir, "uniprot_sprot.fasta")
    database = os.path.join(db_dir, "uniprot.dmnd")
    versionfile = os.path.join(db_dir, "uniprot.release-date.txt")
    # remove existing files if they exist
    logger.info("Downloading UniProtKB/Swiss-Prot database")
    for x in [fasta, fasta + ".gz", versionfile, database]:
        if checkfile(x):
            os.remove(x)
    # get md5 remote to store so update works properly
    md5 = calcmd5remote(DBURL.get("uniprot-release"))
    download(DBURL.get("uniprot"), fasta + ".gz", wget=wget)
    download(DBURL.get("uniprot-release"), versionfile, wget=wget)
    subprocess.run(
        ["gunzip", "-f", "uniprot_sprot.fasta.gz"],
        cwd=db_dir,
        check=True,
    )
    unidate = ""
    univers = ""
    with io.open(versionfile, encoding="utf8", errors="ignore") as infile:
        for line in infile:
            if line.startswith("UniProtKB/Swiss-Prot Release"):
                rest, datepart = line.split(" of ")
                unidate = datetime.datetime.strptime(
                    datepart.rstrip(), "%d-%b-%Y"
                ).strftime("%Y-%m-%d")
                univers = rest.split(" ")[-1]
    # build diamond database
    cmd = ["diamond", "makedb", "--in", "uniprot_sprot.fasta", "--db", "uniprot"]
    logger.info(f"Building diamond database: {' '.join(cmd)}")
    subprocess.run(cmd, cwd=db_dir, check=True)
    num_records = countfasta(fasta)
    return {
        "type": "diamond",
        "db": database,
        "version": univers,
        "date": unidate,
        "n_records": num_records,
        "md5": md5,
    }


def dbCANDB(wget=False):
    db_dir = _get_db_dir()
    hmm = os.path.join(db_dir, "dbCAN.hmm")
    familyinfo = os.path.join(db_dir, "dbCAN-fam-HMMs.txt")
    versionfile = os.path.join(db_dir, "dbCAN.changelog.txt")
    logger.info("Downloading dbCAN database")
    # delete existing files only (skip subdirectories)
    for f in os.listdir(db_dir):
        if f.startswith("dbCAN."):
            path = os.path.join(db_dir, f)
            if os.path.isfile(path):
                os.remove(path)
    # get md5 remote to store so update works properly
    md5 = calcmd5remote(DBURL.get("dbCAN"))
    # download data
    download(DBURL.get("dbCAN"), hmm, wget=wget)

    # Try to copy familyinfo and versionfile from local package resources, fallback to download
    local_resources_dir = os.path.join(os.path.dirname(__file__), "resources")
    local_fam = os.path.join(local_resources_dir, "dbCAN-fam-HMMs.txt")
    local_changelog = os.path.join(local_resources_dir, "dbCAN.changelog.txt")

    if os.path.exists(local_fam) and os.path.exists(local_changelog):
        try:
            shutil.copy(local_fam, familyinfo)
            shutil.copy(local_changelog, versionfile)
            logger.info("Copied dbCAN metadata files from package resources")
        except Exception as e:
            logger.warning(
                f"Could not copy local metadata resources ({e}), falling back to download"
            )
            download(DBURL.get("dbCAN-tsv"), familyinfo, wget=wget)
            download(DBURL.get("dbCAN-log"), versionfile, wget=wget)
    else:
        download(DBURL.get("dbCAN-tsv"), familyinfo, wget=wget)
        download(DBURL.get("dbCAN-log"), versionfile, wget=wget)
    dbdate = ""
    dbvers = ""
    with io.open(versionfile, encoding="utf8", errors="ignore") as infile:
        head = [next(infile) for _ in range(2)]
    dbdate = head[1].replace("# ", "").rstrip()
    dbvers = head[0].split(" ")[-1].rstrip()
    dbdate = datetime.datetime.strptime(dbdate, "%m/%d/%Y").strftime("%Y-%m-%d")
    logger.info("Creating dbCAN HMM database and pressing with pyhmmer")
    with pyhmmer.plan7.HMMFile(hmm) as hmm_file:
        num_records = pyhmmer.hmmer.hmmpress(hmm_file, hmm)
    return {
        "type": "hmmer3",
        "db": hmm,
        "version": dbvers,
        "date": dbdate,
        "n_records": num_records,
        "md5": md5,
    }


def pfamDB(wget=False):
    db_dir = _get_db_dir()
    hmm = os.path.join(db_dir, "Pfam-A.hmm")
    familyinfo = os.path.join(db_dir, "Pfam-A.clans.tsv")
    versionfile = os.path.join(db_dir, "Pfam.version")
    # delete previous files only (skip subdirectories)
    for f in os.listdir(db_dir):
        if f.startswith("Pfam"):
            path = os.path.join(db_dir, f)
            if os.path.isfile(path):
                os.remove(path)
    logger.info("Downloading Pfam database")
    # get md5 remote to store so update works properly
    md5 = calcmd5remote(DBURL.get("pfam-log"))
    download(DBURL.get("pfam"), hmm + ".gz", wget=wget)
    download(DBURL.get("pfam-tsv"), familyinfo + ".gz", wget=wget)
    download(DBURL.get("pfam-log"), versionfile + ".gz", wget=wget)
    subprocess.run(["gunzip", "-f", "Pfam-A.hmm.gz"], cwd=db_dir, check=True)
    subprocess.run(["gunzip", "-f", "Pfam-A.clans.tsv.gz"], cwd=db_dir, check=True)
    subprocess.run(["gunzip", "-f", "Pfam.version.gz"], cwd=db_dir, check=True)
    num_records = 0
    pfamdate = ""
    pfamvers = ""
    with io.open(versionfile, encoding="utf8", errors="ignore") as infile:
        for line in infile:
            if line.startswith("Pfam release"):
                pfamvers = line.split(": ")[-1].rstrip()
            if line.startswith("Pfam-A families"):
                num_records = int(line.split(": ")[-1].rstrip())
            if line.startswith("Date"):
                pfamdate = line.split(": ")[-1].rstrip()
    logger.info("Creating Pfam HMM database and pressing with pyhmmer")
    with pyhmmer.plan7.HMMFile(hmm) as hmm_file:
        actual_recs = pyhmmer.hmmer.hmmpress(hmm_file, hmm)
    if num_records and actual_recs != num_records:
        raise RuntimeError(
            f"Pfam HMM count mismatch: expected {num_records}, pressed {actual_recs}"
        )
    return {
        "type": "hmmer3",
        "db": hmm,
        "version": pfamvers,
        "date": pfamdate,
        "n_records": num_records or actual_recs,
        "md5": md5,
    }


def goDB(wget=False):
    db_dir = _get_db_dir()
    goOBO = os.path.join(db_dir, "go.obo")
    logger.info("Downloading GO Ontology database")
    for x in [goOBO]:
        if checkfile(x):
            os.remove(x)
    # get md5 remote to store so update works properly
    md5 = calcmd5remote(DBURL.get("go"))
    download(DBURL.get("go"), goOBO, wget=wget)
    num_records = 0
    version = ""
    with io.open(goOBO, encoding="utf8", errors="ignore") as infile:
        for line in infile:
            if line.startswith("data-version:"):
                version = line.split(" ")[1].rstrip().replace("releases/", "")
            if line.startswith("[Term]"):
                num_records += 1
    return {
        "type": "text",
        "db": goOBO,
        "version": version,
        "date": version,
        "n_records": num_records,
        "md5": md5,
    }


def mibigDB(wget=False):
    db_dir = _get_db_dir()
    fasta = os.path.join(db_dir, "mibig.fa")
    database = os.path.join(db_dir, "mibig.dmnd")
    logger.info("Downloading MiBIG Secondary Metabolism database")
    for x in [fasta, database]:
        if checkfile(x):
            os.remove(x)
    # get md5 remote to store so update works properly
    md5 = calcmd5remote(DBURL.get("mibig"))
    download(DBURL.get("mibig"), fasta, wget=wget)
    version = os.path.basename(DBURL.get("mibig")).split("_")[-1].replace(".fasta", "")
    cmd = ["diamond", "makedb", "--in", "mibig.fa", "--db", "mibig"]
    logger.info(f"Building diamond database: {' '.join(cmd)}")
    subprocess.run(cmd, cwd=db_dir, check=True)
    num_records = countfasta(fasta)
    return {
        "type": "diamond",
        "db": database,
        "version": version,
        "date": today,
        "n_records": num_records,
        "md5": md5,
    }


def mitoDB(wget=False):
    db_dir = _get_db_dir()
    mitoFA = os.path.join(db_dir, "mito.refseq.fasta")
    mitoMMI = os.path.join(db_dir, "mito.mmi")
    mitoREF = os.path.join(db_dir, "mito.refseq.version")
    logger.info("Downloading NCBI RefSeq mitochondrial genomes")
    for x in [mitoFA, mitoMMI, mitoREF]:
        if checkfile(x):
            os.remove(x)
    # get md5 remote to store so update works properly
    md5 = calcmd5remote(DBURL.get("mito-release"))
    download(DBURL.get("mito"), mitoFA, wget=wget)
    download(DBURL.get("mito-release"), mitoREF, wget=wget)
    with io.open(mitoREF, encoding="utf8", errors="ignore") as infile:
        version = infile.readline().strip()
    # now create mmi database
    cmd = ["minimap2", "-x", "asm20", "-d", mitoMMI, mitoFA]
    subprocess.run(cmd, cwd=db_dir, check=True)
    num_records = countfasta(mitoFA)
    # we can delete the fasta as not needed
    if checkfile(mitoFA):
        os.remove(mitoFA)
    return {
        "type": "minimap2",
        "db": mitoMMI,
        "version": version,
        "date": today,
        "n_records": num_records,
        "md5": md5,
    }


def interproDB(wget=False):
    db_dir = _get_db_dir()
    iprXML = os.path.join(db_dir, "interpro.xml")
    iprTSV = os.path.join(db_dir, "interpro.tsv")
    logger.info("Downloading InterProScan Mapping file")
    for x in [iprXML, iprTSV, iprXML + ".gz"]:
        if checkfile(x):
            os.remove(x)
    # get md5 remote to store so update works properly
    md5 = calcmd5remote(DBURL.get("interpro-tsv"))
    download(DBURL.get("interpro"), iprXML + ".gz", wget=wget)
    download(DBURL.get("interpro-tsv"), iprTSV, wget=wget)
    subprocess.run(["gunzip", "-f", "interpro.xml.gz"], cwd=db_dir, check=True)
    num_records = ""
    version = ""
    iprdate = ""
    xml_done = False
    for _event, elem in ET.iterparse(iprXML):
        if elem.tag == "release":
            for x in list(elem):
                if x.attrib.get("dbname") == "INTERPRO":
                    num_records = int(x.attrib["entry_count"])
                    version = x.attrib["version"]
                    iprdate = x.attrib["file_date"]
                    xml_done = True
                    break
            elem.clear()
            if xml_done:
                break
        elif elem.tag != "dbinfo":
            elem.clear()
    if iprdate:
        parsed_date = None
        for fmt in ("%d-%b-%y", "%d-%b-%Y"):
            try:
                parsed_date = datetime.datetime.strptime(iprdate, fmt).strftime(
                    "%Y-%m-%d"
                )
                break
            except ValueError:
                continue
        iprdate = parsed_date or today
    else:
        iprdate = today
    return {
        "type": "xml",
        "db": iprXML,
        "version": version,
        "date": iprdate,
        "n_records": num_records,
        "md5": md5,
    }


def curatedDB(wget=False):
    db_dir = _get_db_dir()
    curatedFile = os.path.join(db_dir, "ncbi_cleaned_gene_products.txt")
    logger.info("Downloading curated gene names and product descriptions")
    for x in [curatedFile]:
        if checkfile(x):
            os.remove(x)
    # get md5 remote to store so update works properly
    md5 = calcmd5remote(DBURL.get("gene2product"))
    download(DBURL.get("gene2product"), curatedFile, wget=wget)
    num_records = 0
    curdate = ""
    version = ""
    with io.open(curatedFile, encoding="utf8", errors="ignore") as infile:
        for line in infile:
            stripped = line.strip()
            if not stripped:
                continue
            if line.startswith("#version"):
                version = line.split(" ")[-1].rstrip()
            elif line.startswith("#Date"):
                curdate = line.split(" ")[-1].rstrip()
            elif line.startswith("#"):
                continue
            else:
                num_records += 1
    if curdate:
        try:
            curdate = datetime.datetime.strptime(curdate, "%m-%d-%Y").strftime(
                "%Y-%m-%d"
            )
        except ValueError:
            curdate = today
    else:
        curdate = today
    return {
        "type": "text",
        "db": curatedFile,
        "version": version,
        "date": curdate,
        "n_records": num_records,
        "md5": md5,
    }
