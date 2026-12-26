# tools for storing and fetching training data
import json
import os
import re
import shutil
import tempfile

from natsort import natsorted

from .config import env
from .log import finishLogging, startLogging, system_info
from .utilities import checkfile, print_table

_SAFE_NAME_RE = re.compile(r"^[A-Za-z0-9._-]+$")


def _get_db_dir(logger=None):
    db_dir = env.get("FUNANNOTATE2_DB") or os.environ.get("FUNANNOTATE2_DB")
    if not db_dir:
        msg = "Backend database location $FUNANNOTATE2_DB environment variable has not been defined."
        if logger is not None:
            logger.error(msg)
            raise SystemExit(1)
        raise RuntimeError(msg)
    return db_dir


def _validate_species_name(name):
    if (
        not isinstance(name, str)
        or not name
        or name in (".", "..")
        or not _SAFE_NAME_RE.match(name)
    ):
        raise ValueError(
            f"Invalid species name '{name}'. Use only letters, digits, '.', '_', and '-'."
        )
    return name


def species(args):
    """
    Manage species data operations including loading, deleting, and displaying species information.

    This function handles various operations related to species data management in the FUNANNOTATE2_DB. It can load new species parameters into the database, delete existing species, and display the pre-trained species data. The function starts a logger, logs system information, and interacts with the database based on the provided command-line arguments.

    Parameters:
        args (argparse.Namespace): Command-line arguments parsed by argparse, containing options for loading, deleting, and formatting species data.

    Returns:
        None
    """
    # start logger
    logger = startLogging()
    system_info(logger.info)

    try:
        db_dir = _get_db_dir(logger)
        pretrained_dir = os.path.join(db_dir, "pretrained")

        if args.load:  # then load new data
            logger.info(f"Loading new params file into database: {args.load}")
            try:
                loaded = load_params(args.load)
            except ValueError as e:
                logger.error(str(e))
                raise SystemExit(1)
            if loaded is None:
                logger.error(
                    "Species is not unique and already exists, to overwrite/delete try funannotate2 species --delete <name>"
                )
                raise SystemExit(1)
        if args.delete:  # then we are deleting a params/species
            try:
                del_name = _validate_species_name(args.delete)
            except ValueError as e:
                logger.error(str(e))
                raise SystemExit(1)
            existing = fetch_pretrained_species()
            if del_name not in existing:
                logger.error(
                    f"Species {del_name} is not found in pre-trained database {pretrained_dir}"
                )
                raise SystemExit(1)
            # now delete it
            del_params = os.path.join(pretrained_dir, f"{del_name}.params.json")
            del_dir = os.path.join(pretrained_dir, del_name)
            if checkfile(del_params):
                os.remove(del_params)
            if os.path.isdir(del_dir):
                shutil.rmtree(del_dir)

        # at end always show the data in database
        db_species = show_species(layout=args.format)
        logger.info(
            f"Pre-trained species in database [format={args.format}]:\n{db_species}"
        )
        logger.info(
            'Note, use these species in funannotate2 predict with the "-p, --pretrained" argument'
        )
    finally:
        finishLogging(logger.info, __name__)


def show_species(layout="table"):
    """
    Display species information in a specified layout.

    This function retrieves pretrained species data and displays it in either a table format or as a JSON string, depending on the specified layout.

    Parameters:
        layout (str, optional): The layout in which to display the species information. Defaults to "table". If "table", the information is formatted as a table; otherwise, it is returned as a JSON string.

    Returns:
        str: A formatted table of species information if `layout` is "table"; otherwise, a JSON string of all species.
    """
    all_species = fetch_pretrained_species()
    if layout == "table":
        d = [["name", "species", "busco-lineage", "abinitio-models", "date", "user"]]
        for _k, v in natsorted(all_species.items()):
            bl = v.get("busco-lineage") or ""
            abinitio_keys = ",".join(list((v.get("abinitio") or {}).keys()))
            date_val = v.get("date") or ""
            date_str = date_val.split()[0] if date_val else ""
            d.append(
                [
                    v.get("name") or "",
                    v.get("species") or "",
                    os.path.basename(bl) if bl else "",
                    abinitio_keys,
                    date_str,
                    v.get("user") or "",
                ]
            )
        return print_table(d, return_str=True, max_col_width=40)
    else:
        return json.dumps(all_species, indent=2)


def fetch_pretrained_species():
    """
    Load existing or installed species parameters from the pretrained folder.

    This function accesses the `FUNANNOTATE2_DB` directory to retrieve species parameters stored in JSON files within the "pretrained" folder. It compiles these parameters into a dictionary, where each key is the species name.

    Returns:
        dict: A dictionary containing the loaded species parameters, with species names as keys.
    """
    db_dir = env.get("FUNANNOTATE2_DB") or os.environ.get("FUNANNOTATE2_DB")
    if not db_dir:
        return {}
    existing = {}
    folder = os.path.join(db_dir, "pretrained")
    if os.path.isdir(folder):
        for f in os.listdir(folder):
            if f.endswith(".params.json"):
                with open(os.path.join(folder, f)) as infile:
                    load = json.load(infile)
                    if load["name"] not in existing:
                        existing[load["name"]] = load
    return existing


def load_params(paramfile, existing=None):
    """
    Load parameters from a params.json file and install them in the FUNANNOTATE2_DB directory.

    This function reads a JSON file containing species parameters and checks if the species is already present in the existing parameters. If the species is new, it copies necessary files to the appropriate directory and updates the parameters.

    Parameters:
        paramfile (str): The path to the params.json file containing species parameters.
        existing (dict, optional): A dictionary containing loaded species parameters. Defaults to None.

    Returns:
        str: The path where the updated parameters are saved if the species is new, otherwise None.
    """
    db_dir = _get_db_dir()
    if existing is None:
        existing = fetch_pretrained_species()
    with open(paramfile, "r") as infile:
        params = json.load(infile)
    name = _validate_species_name(params["name"])
    if name not in existing:  # then its new
        updated = {
            "name": name,
            "species": params["species"],
            "taxonomy": params["taxonomy"],
            "busco-lineage": params["busco-lineage"],
            "date": params["date"],
            "user": params["user"],
            "abinitio": {},
        }
        pretrained_dir = os.path.join(db_dir, "pretrained")
        os.makedirs(pretrained_dir, exist_ok=True)
        sp_dir = os.path.join(pretrained_dir, name)
        staging_dir = tempfile.mkdtemp(prefix=f".{name}.", dir=pretrained_dir)
        final_place = os.path.join(pretrained_dir, f"{name}.params.json")
        tmp_json = f"{final_place}.tmp"
        try:
            for k, v in params["abinitio"].items():
                if k == "augustus":
                    stage_loc = os.path.join(staging_dir, "augustus")
                    final_loc = os.path.abspath(os.path.join(sp_dir, "augustus"))
                    shutil.copytree(v["location"], stage_loc)
                    n = v.copy()
                    n["location"] = final_loc
                    n.pop("training_set", None)
                    updated["abinitio"]["augustus"] = n
                elif k == "glimmerhmm":
                    stage_loc = os.path.join(staging_dir, "glimmerhmm")
                    final_loc = os.path.abspath(os.path.join(sp_dir, "glimmerhmm"))
                    shutil.copytree(v["location"], stage_loc)
                    n = v.copy()
                    n["location"] = final_loc
                    n.pop("training_set", None)
                    updated["abinitio"]["glimmerhmm"] = n
                elif k == "snap":
                    os.makedirs(os.path.join(staging_dir, "snap"), exist_ok=True)
                    stage_loc = os.path.join(staging_dir, "snap", "snap-trained.hmm")
                    final_loc = os.path.abspath(
                        os.path.join(sp_dir, "snap", "snap-trained.hmm")
                    )
                    shutil.copyfile(v["location"], stage_loc)
                    n = v.copy()
                    n["location"] = final_loc
                    n.pop("training_set", None)
                    updated["abinitio"]["snap"] = n
                elif k == "genemark":
                    os.makedirs(os.path.join(staging_dir, "genemark"), exist_ok=True)
                    stage_loc = os.path.join(staging_dir, "genemark", "gmhmm.mod")
                    final_loc = os.path.abspath(
                        os.path.join(sp_dir, "genemark", "gmhmm.mod")
                    )
                    shutil.copyfile(v["location"], stage_loc)
                    n = v.copy()
                    n["location"] = final_loc
                    n.pop("training_set", None)
                    updated["abinitio"]["genemark"] = n
            if os.path.exists(sp_dir):
                shutil.rmtree(sp_dir)
            os.replace(staging_dir, sp_dir)
            staging_dir = None
            with open(tmp_json, "w") as outfile:
                json.dump(updated, outfile, indent=2)
            os.replace(tmp_json, final_place)
            return final_place
        except Exception:
            if staging_dir and os.path.isdir(staging_dir):
                shutil.rmtree(staging_dir, ignore_errors=True)
            if os.path.exists(tmp_json):
                os.remove(tmp_json)
            raise
    else:
        return None
