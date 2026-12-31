import fcntl
import hashlib
import json
import multiprocessing
import os
import re
import shlex
import shutil
import socket
import subprocess
import sys
import tarfile
import tempfile
import textwrap
import threading
import time
import urllib.parse
import uuid
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from datetime import datetime
from threading import Lock
from urllib.request import urlopen

import requests
from natsort import natsorted

from .config import augustus_species, busco_taxonomy, env


def merge_coordinates(intervals):
    """
    Merge overlapping intervals from a list of intervals.

    This function takes a list of intervals, each represented as a list or tuple of two integers [start, end],
    and merges all overlapping intervals. The resulting list contains non-overlapping intervals sorted
    by their starting points.

    Parameters:
    - intervals (List[Union[List[int], Tuple[int, int]]]): A list of intervals to be merged.

    Returns:
    - List[List[int]]: A list of merged intervals.

    Example:
    merge_coordinates([[1, 3], [2, 6], [8, 10], [15, 18]]) -> [[1, 6], [8, 10], [15, 18]]
    merge_coordinates([(1, 3), (2, 6), (8, 10), (15, 18)]) -> [[1, 6], [8, 10], [15, 18]]
    """
    if not intervals:
        return []
    # Sort the intervals based on the starting points
    intervals = sorted(intervals, key=lambda x: x[0])
    # Convert first interval to a list to make it mutable
    merged_intervals = [[intervals[0][0], intervals[0][1]]]
    for current in intervals[1:]:
        last_merged = merged_intervals[-1]
        # If the current interval overlaps with the last merged interval, merge them
        if current[0] <= last_merged[1]:
            last_merged[1] = max(last_merged[1], current[1])
        else:
            # Otherwise, add the current interval to the merged list
            merged_intervals.append([current[0], current[1]])
    return merged_intervals


def execute(cmd, cwd="."):
    """
    Execute a shell command and yield its output line by line.

    This function runs a specified command in the shell within a given working directory.
    It yields each line of the command's standard output as it becomes available. If the
    command exits with a non-zero status, a `subprocess.CalledProcessError` is raised.

    Parameters:
    - cmd (str): The command to be executed.
    - cwd (str, optional): The working directory where the command will be executed (default is the current directory).

    Yields:
    - str: Each line of output from the executed command.

    Raises:
    - subprocess.CalledProcessError: If the command exits with a non-zero status.
    """
    popen = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        universal_newlines=True,
        stderr=subprocess.DEVNULL,
        cwd=cwd,
    )
    completed = False
    try:
        for stdout_line in iter(popen.stdout.readline, ""):
            yield stdout_line
        completed = True
    finally:
        if popen.stdout:
            popen.stdout.close()
        if not completed and popen.poll() is None:
            popen.terminate()
        return_code = popen.wait()
    if completed and return_code:
        raise subprocess.CalledProcessError(return_code, cmd)


def naming_slug(species, strain, lowercase=False):
    """
    Generate a slug for a species and strain combination.

    This function creates a slug by combining the species and strain names. The species name
    is formatted by replacing spaces with underscores. The slug can be converted to lowercase
    if specified. If a strain is provided, it is appended to the species with underscores.

    Parameters:
    - species (str): The name of the species.
    - strain (str): The name of the strain.
    - lowercase (bool, optional): Whether to convert the slug to lowercase (default is False).

    Returns:
    - str: The generated slug combining species and strain.
    """
    combo = species.replace(" ", "_")
    if lowercase:
        combo = combo.lower()
    else:
        combo = combo.capitalize()
    if strain:
        slug = f"{combo}_{strain.replace(' ', '')}"
    else:
        slug = combo
    return slug


def load_json(filename):
    """
    Load JSON data from a file.

    This function opens a specified JSON file, reads its contents, and returns the data
    as a dictionary.

    Parameters:
    - filename (str): The path to the JSON file.

    Returns:
    - dict: The JSON data loaded from the file.
    """
    with open(filename, "r") as f:
        data = json.load(f)
    return data


def get_odb_version(downloads_json_file):
    """
    Extract BUSCO ODB version from the downloads JSON.

    This function parses the provided downloads JSON to extract the BUSCO ODB version
    for each specified taxonomy. It returns a dictionary mapping taxonomies to their
    corresponding ODB versions.

    Parameters:
    - downloads_json_file (file): The JSON file data containing download information.

    Returns:
    - str: The latest ODB version.
    """
    odb_versions = set()
    du = load_json(downloads_json_file)
    for taxon, info in du["busco"].items():
        if "_" in info[1]:
            odb_versions.add(info[1].rsplit("_", 1)[1])
    if not odb_versions:
        return ""
    return natsorted(odb_versions, reverse=True)[0]


def ensure_busco_lineage(species, logger):
    """
    Ensure the BUSCO lineage is present under BUSCO_DOWNLOAD_PATH, falling back
    to FUNANNOTATE2_DB if not, downloading and extracting it from the URL in
    downloads_v2.json if missing. The check is a no-op when the directory
    already exists, so callers can invoke this idempotently.

    Parameters:
    - species (str): BUSCO lineage species name (e.g. "fungi", "aspergillus").
    - logger: Logger exposing .info / .critical (e.g. from startLogging).

    Returns:
    - str: Absolute path to the lineage directory.

    Raises:
    - SystemExit(1): If the lineage is unknown or could not be made present
      after the download/extract attempt.
    """
    downloads_json = os.path.join(os.path.dirname(__file__), "downloads_v2.json")
    download_urls = load_json(downloads_json)
    busco_map = download_urls.get("busco", {})
    if species not in busco_map:
        logger.critical(
            f"Unknown BUSCO lineage '{species}'. Valid lineages are listed in {downloads_json}."
        )
        raise SystemExit(1)

    busco_entry = busco_map[species]
    if len(busco_entry) > 1 and busco_entry[1]:
        lineage_name = busco_entry[1]
    else:
        odb_version = get_odb_version(downloads_json)
        lineage_name = f"{species}_{odb_version}"

    busco_dir_path = (
        env.get("BUSCO_DOWNLOAD_PATH")
        or os.environ.get("BUSCO_DOWNLOAD_PATH")
        or env.get("FUNANNOTATE2_DB")
        or os.environ.get("FUNANNOTATE2_DB")
    )
    if not busco_dir_path:
        logger.critical(
            "Neither $BUSCO_DOWNLOAD_PATH nor $FUNANNOTATE2_DB environment variable has been defined."
        )
        raise SystemExit(1)

    busco_model_path = os.path.join(busco_dir_path, lineage_name)
    if os.path.isdir(busco_model_path):
        return busco_model_path

    # Also support standard BUSCO download directory layout (<BUSCO_DOWNLOAD_PATH>/lineages/<lineage>)
    alt_lineages_path = os.path.join(busco_dir_path, "lineages", lineage_name)
    if os.path.isdir(alt_lineages_path):
        return alt_lineages_path

    os.makedirs(busco_dir_path, exist_ok=True)
    busco_url = busco_entry[0]
    busco_tgz = os.path.join(busco_dir_path, os.path.basename(busco_url))
    logger.info(f"Downloading {lineage_name} model from {busco_url}")
    download(busco_url, busco_tgz, wget=False)
    if os.path.isfile(busco_tgz):
        with tarfile.open(busco_tgz, "r:gz") as tar:
            if hasattr(tarfile, "data_filter"):
                tar.extractall(path=busco_dir_path, filter="data")
            else:
                tar.extractall(path=busco_dir_path)
        if os.path.isdir(busco_model_path):
            os.remove(busco_tgz)
    if not os.path.isdir(busco_model_path):
        logger.critical(
            f"Unable to download/extract BUSCO lineage to {busco_model_path}"
        )
        raise SystemExit(1)
    return busco_model_path


def download(url, name, wget=False, timeout=60, retries=3):
    """
    Download a file from a given URL with improved error handling and retries.

    This function tries HTTPS first, then falls back to FTP if needed. Downloads
    are written to a ``.part`` temporary file and atomically moved into place on
    completion.

    Parameters:
    - url (str): The URL of the file to download.
    - name (str): The name to save the downloaded file as.
    - wget (bool, optional): Flag to use `wget` for downloading (default is False).
    - timeout (int, optional): Timeout in seconds for the download (default is 60).
    - retries (int, optional): Number of retry attempts for failed downloads (default is 3).

    Returns:
    None
    """
    part_file = name + ".part"

    if wget:
        cmd = [
            "wget",
            "-O",
            part_file,
            "-t",
            str(retries),
            "-c",
            url,
        ]
        subprocess.run(cmd, check=True)
        os.replace(part_file, name)
        return

    file_name = name
    attempt = 0

    # Try HTTPS first
    while attempt < retries:
        try:
            headers = {}
            # Send HEAD request to check remote size and Range support
            remote_size = None
            try:
                # Use a smaller timeout for HEAD to avoid hanging
                with requests.head(
                    url, timeout=10, allow_redirects=True
                ) as head_resp:
                    if head_resp.status_code == 200:
                        remote_size = int(head_resp.headers.get("Content-Length", 0))
            except Exception:
                pass

            # If final local file matches remote size, download is complete
            if remote_size and os.path.exists(file_name):
                if os.path.getsize(file_name) == remote_size:
                    return

            existing_size = 0
            if os.path.exists(part_file):
                existing_size = os.path.getsize(part_file)
                if remote_size and existing_size > remote_size:
                    try:
                        os.remove(part_file)
                    except OSError:
                        pass
                    existing_size = 0

            # If we have a partially downloaded .part file, try range request
            if existing_size > 0:
                headers["Range"] = f"bytes={existing_size}-"

            # Use requests for HTTP/HTTPS with TLS verification enabled
            with requests.get(
                url, stream=True, timeout=timeout, headers=headers
            ) as r:
                if r.status_code == 206:
                    write_mode = "ab"
                elif r.status_code == 416:
                    # Range Not Satisfiable — restart cleanly into .part
                    try:
                        os.remove(part_file)
                    except OSError:
                        pass
                    with requests.get(url, stream=True, timeout=timeout) as r_retry:
                        r_retry.raise_for_status()
                        with open(part_file, "wb") as f:
                            for chunk in r_retry.iter_content(chunk_size=8192):
                                if chunk:
                                    f.write(chunk)
                    os.replace(part_file, file_name)
                    return
                else:
                    write_mode = "wb"

                r.raise_for_status()  # Raise an exception for HTTP errors
                with open(part_file, write_mode) as f:
                    for chunk in r.iter_content(chunk_size=8192):
                        if chunk:  # filter out keep-alive chunks
                            f.write(chunk)
            os.replace(part_file, file_name)
            return
        except requests.exceptions.RequestException as e:
            attempt += 1
            if attempt < retries:
                print(
                    f"HTTPS download attempt {attempt} failed: {str(e)}. Retrying in 5 seconds..."
                )
                time.sleep(5)  # Wait before retrying
            else:
                print(f"HTTPS download failed after {retries} attempts: {str(e)}")

                # If HTTPS fails and the URL is using HTTPS to access an FTP server, try direct FTP
                if "ftp." in url and url.startswith("https://"):
                    print(f"Trying FTP fallback for {url}")
                    ftp_url = url.replace("https://", "ftp://")
                    ftp_success = _download_ftp(ftp_url, file_name, timeout)
                    if ftp_success:
                        return

                # If we get here, both HTTPS and FTP failed
                raise Exception(
                    f"Download failed: {str(e)}. If you have unstable internet or download timeouts, "
                    "try running with the '--wget' option to use wget for robust downloads."
                )


def _download_ftp(url, file_name, timeout=60):
    """
    Helper function to download a file using FTP protocol.

    Parameters:
    - url (str): The FTP URL to download from.
    - file_name (str): The name to save the downloaded file as.
    - timeout (int, optional): Timeout in seconds for the download (default is 60).

    Returns:
    - bool: True if download was successful, False otherwise.
    """
    try:
        # Create a temporary file first to avoid partial downloads
        temp_file = file_name + ".tmp"

        u = None
        f = None
        try:
            u = urlopen(url, timeout=timeout)
            f = open(temp_file, "wb")
            block_sz = 8192
            while True:
                buffer = u.read(block_sz)
                if not buffer:
                    break
                f.write(buffer)

            # Close files before renaming
            if f:
                f.close()
                f = None
            if u:
                u.close()
                u = None

            # Atomically replace final file
            os.replace(temp_file, file_name)

            print(f"FTP download successful: {url}")
            return True

        except Exception as e:
            print(f"FTP download failed: {str(e)}")
            # Clean up temp file if it exists
            if f:
                f.close()
            if u:
                try:
                    u.close()
                except Exception:
                    pass
            if os.path.exists(temp_file):
                os.remove(temp_file)
            return False

    except Exception as e:
        print(f"FTP connection failed: {str(e)}")
        return False


def validate_augustus_species(species_name):
    """
    Validate that the provided Augustus species is available in the config.

    Parameters:
    - species_name (str): The Augustus species name to validate

    Returns:
    - bool: True if valid, False otherwise
    """
    return species_name in augustus_species


def validate_busco_lineage(lineage_name):
    """
    Validate that the provided BUSCO lineage is available in the config.

    Parameters:
    - lineage_name (str): The BUSCO lineage name to validate

    Returns:
    - bool: True if valid, False otherwise
    """
    return lineage_name in busco_taxonomy


def lookup_taxonomy(name):
    """
    Fetch taxonomy information for a given organism species name.

    This function retrieves a taxonomy dictionary for a specified organism by querying
    an external taxonomy service. If the species name is valid, it returns a dictionary
    containing taxonomic levels and names. If the name is invalid or an error occurs,
    it returns False. EDIT: JGI changed superkingdom to domain, so map it.

    Parameters:
    - name (str): The name of the organism to fetch, e.g., 'Aspergillus nidulans'.

    Returns:
    - dict: A dictionary of taxonomic levels and names, or False if the name is invalid.
    """
    if not name or not isinstance(name, str):
        return False
    if " " in name:
        name = name.replace(" ", "_")
    encoded_name = urllib.parse.quote(name, safe="")
    url = "https://taxonomy.jgi.doe.gov/stax/name/"
    try:
        resp = requests.get(url + encoded_name, timeout=30)
        if resp.status_code != 200:
            return False
        payload = resp.json()
        result = payload.get(name) if isinstance(payload, dict) else None
        if not isinstance(result, dict) or "error" in result:
            return False
        # reformat result to simpler version
        data = {}
        for i in [
            "domain",
            "kingdom",
            "phylum",
            "class",
            "order",
            "family",
            "genus",
            "species",
        ]:
            if i in result:
                if i == "domain":
                    data["superkingdom"] = result[i]["name"]
                else:
                    data[i] = result[i]["name"]
        return data
    except (requests.exceptions.RequestException, ValueError, KeyError, TypeError) as e:
        print("ERROR in taxonomy lookup: {}".format(e))
        return False


def pretty_taxonomy(obj, levels):
    """
    Extract specified taxonomy levels from a taxonomy object.

    This function traverses a taxonomy object and extracts the values for the specified
    taxonomy levels. It returns a list of these values in the order provided by the levels
    parameter.

    Parameters:
    - obj (dict): The taxonomy object to extract levels from.
    - levels (list, optional): A list of taxonomy levels to extract. Defaults to
      ["superkingdom", "kingdom", "phylum", "order", "class", "family"].

    Returns:
    - list: A list of taxonomy levels extracted from the object.
    """
    # traverse taxonomy object and return list of taxonomy
    return [obj.get(lvl) for lvl in levels]


def choose_best_augustus_species(query_tax):
    return best_taxonomy(query_tax, augustus_species)


def choose_best_busco_species(query_tax):
    return best_taxonomy(query_tax, busco_taxonomy, exact=True)


def busco_lineage_from_taxonomy(taxonomy, default="fungi", higher_level=False):
    """
    Resolve a valid BUSCO lineage key from a taxonomy dict, deterministically.

    `predict`, `annotate`, and `train` get taxonomy from `lookup_taxonomy` (which
    returns False when the JGI lookup fails) and may fall back to training/summary
    taxonomy (which may also be False for a novel organism). Passing such a value
    straight into `choose_best_busco_species` either crashed or, for a non-empty
    but unmatched taxonomy, returned a random lineage via `best_taxonomy`'s
    tie-break. This helper guards both cases and always returns a lineage that
    exists in `busco_taxonomy`.

    Parameters:
    - taxonomy (dict or None): a taxonomy dict, or a falsy value (False/None) when unavailable.
    - default (str): lineage to fall back to; must be a valid busco_taxonomy key.
    - higher_level (bool): if True, restrict query to superkingdom/kingdom only (used by predict).

    Returns:
    - str: a lineage key guaranteed to be present in busco_taxonomy.
    """
    if not isinstance(taxonomy, dict) or not taxonomy:
        return default
    if higher_level:
        query = {
            "superkingdom": taxonomy.get("superkingdom"),
            "kingdom": taxonomy.get("kingdom"),
        }
    else:
        query = taxonomy

    # best_taxonomy() falls back to a tie-break when nothing matches, and
    # that pick is always itself a valid busco_taxonomy key -- so a plain
    # "result not in busco_taxonomy" check can never catch it. Only trust the
    # matcher when the query actually overlaps the reference on superkingdom or
    # kingdom; otherwise return the default deterministically.
    def _overlaps(level):
        value = query.get(level)
        if not isinstance(value, str):
            return False
        value = value.lower()
        return any(
            isinstance(ref.get(level), str) and ref[level].lower() == value
            for ref in busco_taxonomy.values()
        )

    if not (_overlaps("superkingdom") or _overlaps("kingdom")):
        return default
    lineage = choose_best_busco_species(query)
    return lineage if lineage in busco_taxonomy else default


def augustus_species_from_taxonomy(taxonomy, default="aspergillus_fumigatus"):
    """
    Resolve a valid Augustus species from a taxonomy dict, deterministically.

    The Augustus sibling of `busco_lineage_from_taxonomy`. `annotate` and `train`
    get taxonomy from `lookup_taxonomy` (which returns False when the JGI lookup
    fails) and fall back to the training-data taxonomy (also possibly False).
    Passing such a value straight into `choose_best_augustus_species` either
    crashed (`best_taxonomy` iterates the query) or, for a non-empty but unmatched
    taxonomy, returned a random species via `best_taxonomy`'s tie-break. This
    helper guards both cases and always returns a species present in
    `augustus_species`.

    Unlike `busco_lineage_from_taxonomy(..., higher_level=True)`, Augustus
    resolution scores across all taxonomic levels, so the FULL taxonomy is
    delegated to `choose_best_augustus_species` to keep working inputs
    byte-identical; the superkingdom/kingdom overlap check is used only to decide
    whether to trust the matcher or return the default.

    Parameters:
    - taxonomy (dict or None): a taxonomy dict, or a falsy value when unavailable.
    - default (str): species to fall back to; must be a valid augustus_species key.

    Returns:
    - str: an Augustus species guaranteed to be present in augustus_species.
    """
    if not isinstance(taxonomy, dict) or not taxonomy:
        return default

    # best_taxonomy falls back to a tie-break when nothing matches, and that pick
    # is always itself a valid augustus_species key -- so a plain "result not in
    # augustus_species" check can never catch a spurious match. Only trust the
    # matcher when the taxonomy overlaps the reference on superkingdom or kingdom;
    # otherwise return the default deterministically.
    def _overlaps(level):
        value = taxonomy.get(level)
        if not isinstance(value, str):
            return False
        value = value.lower()
        return any(
            isinstance(ref.get(level), str) and ref[level].lower() == value
            for ref in augustus_species.values()
        )

    if not (_overlaps("superkingdom") or _overlaps("kingdom")):
        return default
    species = choose_best_augustus_species(taxonomy)
    return species if species in augustus_species else default


def best_taxonomy(query, reference, exact=False):
    """
    Find the best matching taxonomy in a reference dictionary based on a query taxonomy.

    This function compares the query taxonomy with reference taxonomies and returns the key
    of the taxonomy that best matches the query. It evaluates matches based on the number of
    matching taxonomy levels and selects the one with the minimal difference in remaining levels.

    Parameters:
    - query (dict): The query taxonomy object to compare.
    - ref (dict): The reference taxonomy dictionary to search for matches.
    - exact (boolean): If True, return the most specific match that fully defines a taxonomic level.

    Returns:
    - str or list: The key of the best matching taxonomy in the reference dictionary, or an empty list if no match is found.
    """
    if not query or not isinstance(query, dict):
        if "eukaryota" in reference:
            return "eukaryota"
        elif "fungi" in reference:
            return "fungi"
        elif reference:
            return sorted(reference.keys(), key=str.lower)[0]
        return None

    levels = [
        "superkingdom",
        "kingdom",
        "phylum",
        "class",
        "order",
        "family",
        "genus",
        "species",
    ]

    def normalize(value):
        return (
            value.lower() if isinstance(value, str) else value
        )  # Ensure strings are lowercase

    def similarity_score(query, ref):
        return sum(
            1
            for level in levels
            if level in query
            and level in ref
            and normalize(query[level]) == normalize(ref[level])
        )

    # Special case: If query fully defines a taxonomic level, return the matching key
    if exact:
        for level in reversed(levels):  # Start from deepest and move upward
            if level in query:
                # Find matches at this taxonomic level
                level_matches = []
                for name in reference:
                    if normalize(query[level]) == normalize(
                        reference[name].get(level, "")
                    ):
                        level_matches.append(name)

                if level_matches:
                    # Prefer matches that represent exactly this taxonomic level
                    # (i.e., don't have more specific levels defined)
                    level_index = levels.index(level)
                    more_specific_levels = levels[
                        level_index + 1 :
                    ]  # levels AFTER current level

                    # Find matches that stop at this level (most appropriate)
                    exact_level_matches = []
                    for match in level_matches:
                        ref_data = reference[match]
                        # Check if this reference defines more specific levels
                        has_more_specific = any(
                            more_specific_level in ref_data
                            for more_specific_level in more_specific_levels
                        )
                        if not has_more_specific:
                            exact_level_matches.append(match)

                    # Only return if we have exact level matches
                    # If no exact level matches, continue to more general levels
                    if exact_level_matches:
                        return exact_level_matches[0]  # Return exact level match
                    # If no exact level matches found, continue to next level

    best_matches = []
    highest_score = -1
    for name, attributes in reference.items():
        score = similarity_score(query, attributes)
        if score > highest_score:
            highest_score = score
            best_matches = [name]
        elif score == highest_score:
            best_matches.append(name)
    # Deterministic tie-break (was random.choice): when several references share the
    # top score, pick the case-insensitively-first key so species/lineage selection
    # is reproducible run-to-run. `key=str.lower` avoids a lexical bias toward the
    # few capitalized reference keys (e.g. an ASCII sort would hand every tie to
    # "Xiphophorus_maculatus"). A non-deterministic pick here is the mechanism behind
    # issue #60 (a random -- sometimes unrunnable -- Augustus species being chosen).
    return sorted(best_matches, key=str.lower)[0] if best_matches else None


def resolve_annotation_key(fa, canonical_key):
    """
    Return the key present in `fa` that maps to `canonical_key`, tolerant of the
    case/plural variants real annotation sources emit, or None if absent.

    annotate() merges functional annotations with exact-key checks, but eggNOG /
    funannotate2-addons write the EC number under `EC_number` and InterProScan
    writes GO terms under `go_term` (singular), while funannotate2's annotation
    object uses `ec_number` / `go_terms`. Exact-key matching therefore silently
    dropped those annotations (#96). A variant that actually carries data is
    preferred, so a present-but-empty canonical key never shadows a populated
    variant; the canonical key is first in each tuple, so it still wins when both
    hold data (leaving canonical-key inputs unchanged).

    Parameters:
    - fa (dict): a functional-annotation dict for one gene.
    - canonical_key (str): the funannotate2 key to resolve (e.g. "ec_number").

    Returns:
    - str or None: the matching key present in `fa`, or None if none is present.
    """
    variants = {
        "ec_number": ("ec_number", "EC_number"),
        "EC_number": ("EC_number", "ec_number"),
        "go_terms": ("go_terms", "go_term"),
        "go_term": ("go_term", "go_terms"),
    }.get(canonical_key, (canonical_key,))
    present = [key for key in variants if key in fa]
    if not present:
        return None
    # prefer a variant that actually carries data, so a present-but-empty canonical
    # key doesn't shadow a populated variant (re-dropping #96 data)
    for key in present:
        if fa[key]:
            return key
    return present[0]


def which_path(file_name):
    """
    Find the full path of a file by searching through the directories in the system's PATH environment variable.

    This function iterates over each directory listed in the system's PATH environment variable,
    checking if the specified file exists and is executable. If found, it returns the full path
    to the file; otherwise, it returns None.

    Parameters:
    - file_name (str): The name of the file to search for.

    Returns:
    - str or None: The full path of the file if found and executable, otherwise None.
    """
    return shutil.which(file_name)


def human_readable_size(size, decimal_places=2):
    """
    Convert a size in bytes to a human-readable string representation.

    This function takes a size in bytes and converts it to a more human-readable format,
    using units such as B, KiB, MiB, GiB, TiB, and PiB. The size is formatted to the specified
    number of decimal places.

    Parameters:
    - size (float): The size in bytes to convert.
    - decimal_places (int, optional): The number of decimal places to include in the output (default is 2).

    Returns:
    - str: A string representing the size in a human-readable format with the appropriate unit.
    """
    for unit in ["B", "KiB", "MiB", "GiB", "TiB", "PiB"]:
        if size < 1024.0 or unit == "PiB":
            break
        size /= 1024.0
    return f"{size:.{decimal_places}f} {unit}"


def create_tmpdir(outdir, base="predict"):
    """
    Create a unique temporary directory for storing intermediate files.

    A ``<base>_<uuid>`` subdirectory is always created inside the supplied
    volume (``outdir``). If ``outdir`` is falsy, the system temporary directory
    (``tempfile.gettempdir()``, which honors the ``$TMPDIR`` environment
    variable) is used as the parent. Using a unique subdirectory avoids
    collisions between concurrent runs sharing a scratch volume and prevents
    downstream cleanup from inadvertently removing a user-supplied directory.

    Parameters:
    - outdir (str or None): The parent directory under which the unique tmpdir
      will be created. If falsy, ``tempfile.gettempdir()`` is used.
    - base (str, optional): The base name for the temporary directory (default is "predict").

    Returns:
    - str: The absolute path of the created temporary directory.
    """
    tmpdirslug = "{}_{}".format(base, str(uuid.uuid4()))
    parent = outdir if outdir else tempfile.gettempdir()
    tmpdir = os.path.join(parent, tmpdirslug)
    os.makedirs(tmpdir, exist_ok=True)
    return os.path.abspath(tmpdir)


def create_directories(outdir, base="predict"):
    """
    Create necessary directories within the specified 'outdir' path.

    This function sets up a folder structure within the given output directory. If the 'outdir'
    does not exist, it creates the directory along with subdirectories for miscellaneous files,
    results, and log files. If 'outdir' already exists, it ensures the subdirectories are present
    and updates the 'base_results' directory if needed.

    Parameters:
    - outdir (str): The main directory path where the subdirectories will be created.
    - base (str, optional): The base name used for creating subdirectories (default is "predict").

    Returns:
    - tuple: A tuple containing the absolute paths to the created 'base_misc', 'base_results',
      and 'logfiles' directories.
    """
    # create folder structure
    if not os.path.isdir(outdir):
        os.makedirs(outdir, exist_ok=True)
        os.makedirs(os.path.join(outdir, f"{base}_misc"), exist_ok=True)
        os.makedirs(os.path.join(outdir, f"{base}_results"), exist_ok=True)
        os.makedirs(os.path.join(outdir, "logfiles"), exist_ok=True)
    else:
        results_dir = os.path.join(outdir, f"{base}_results")
        if os.path.isdir(results_dir):
            shutil.rmtree(results_dir)
        # make sure subdirectories exist
        for d in [
            os.path.join(outdir, f"{base}_misc"),
            os.path.join(outdir, "logfiles"),
            results_dir,
        ]:
            os.makedirs(d, exist_ok=True)
    return (
        os.path.abspath(os.path.join(outdir, f"{base}_misc")),
        os.path.abspath(os.path.join(outdir, f"{base}_results")),
        os.path.abspath(os.path.join(outdir, "logfiles")),
    )


def find_files(directory, suffix):
    """
    Find files with a specific suffix in the given directory.

    This function searches through the specified directory and collects all files that
    have the given suffix. It returns a list of the full paths to these files.

    Parameters:
    - directory (str): The directory path to search for files.
    - suffix (str): The file suffix to filter files by.

    Returns:
    - list: A list of file paths that match the specified suffix in the directory.
    """
    hits = []
    for f in os.listdir(directory):
        if f.endswith(suffix):
            hits.append(os.path.join(directory, f))
    return hits


def checkfile(infile):
    """
    Check if the input file exists and is not empty.

    This function verifies whether the specified file exists and is not empty. It also checks
    if the input is a symbolic link. The function returns True if the file exists and is not
    empty or if it is a symbolic link; otherwise, it returns False.

    Parameters:
    - input (str): Path to the file to be checked.

    Returns:
    - bool: True if the file exists and is not empty or is a symbolic link, False otherwise.
    """
    if infile and os.path.isfile(infile):
        filesize = os.stat(infile).st_size
        return int(filesize) >= 1
    return False


def file_sha256(path):
    """
    Compute the SHA-256 hex digest of a file, or return None if the file does not exist.
    """
    if not path or not os.path.isfile(path):
        return None
    h = hashlib.sha256()
    with open(path, "rb") as infile:
        for chunk in iter(lambda: infile.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _files_to_fingerprints(paths):
    """
    Convert a list of file paths into a {basename: sha256} dictionary for existing files.
    """
    fingerprints = {}
    for p in paths or []:
        if p and os.path.isfile(p):
            fingerprints[os.path.basename(p)] = file_sha256(p)
    return fingerprints


def _diff_fingerprints(previous, current):
    """
    Describe added, removed, or modified files between two {basename: sha256} dictionaries.
    """
    changes = []
    for name in sorted(set(previous) | set(current)):
        if name not in previous:
            changes.append(f"added {name}")
        elif name not in current:
            changes.append(f"removed {name}")
        elif previous[name] != current[name]:
            changes.append(f"modified {name}")
    return changes


def _weightings_to_dict(weightings):
    """
    Convert a list of "tool:weight" strings into a {tool: int(weight)} dictionary.
    """
    weights = {}
    for x in weightings:
        tool, weight = x.rsplit(":", 1)
        weights[tool] = int(weight)
    return weights


def consensus_needs_rebuild(
    consensus,
    record,
    weightings,
    max_intron=None,
    abinitio_preds=None,
    protein_alignments=None,
    transcript_alignments=None,
):
    """
    Decide whether existing consensus predictions can be re-used for the given inputs.

    The inputs used to build the consensus (weights, max_intron, prediction GFF3 files,
    and evidence alignment GFF3 files) are stored in a JSON record next to it
    (see write_consensus_weights). A consensus without a readable record is treated
    as stale, since the parameters it was built with are unknown.

    Parameters:
    - consensus (str): Path to the consensus predictions GFF3 file.
    - record (str): Path to the JSON record of the inputs used to build it.
    - weightings (list): Current weights as "tool:weight" strings.
    - max_intron (int, optional): Current maximum intron length.
    - abinitio_preds (list, optional): Current list of prediction GFF3 file paths.
    - protein_alignments (list, optional): Current list of protein alignment GFF3 file paths.
    - transcript_alignments (list, optional): Current list of transcript alignment GFF3 file paths.

    Returns:
    - tuple: (bool, str) whether to rebuild, and the reason for logging.
    """
    if not checkfile(consensus):
        return True, "no existing consensus predictions found"
    try:
        raw = load_json(record)
        if not isinstance(raw, dict):
            raise TypeError("record must be a JSON object")
        raw_weights = raw["weights"] if isinstance(raw.get("weights"), dict) else raw
        previous_weights = {k: int(v) for k, v in raw_weights.items()}
    except (OSError, ValueError, TypeError, AttributeError):
        return True, "no record of the weights used for existing consensus predictions"

    reasons = []
    current_weights = _weightings_to_dict(weightings)
    if previous_weights != current_weights:
        changes = []
        for tool in sorted(set(previous_weights) | set(current_weights)):
            old = previous_weights.get(tool, "none")
            new = current_weights.get(tool, "none")
            if old != new:
                changes.append(f"{tool}: {old} -> {new}")
        reasons.append(f"weights changed ({', '.join(changes)})")

    if max_intron is not None:
        prev_intron = raw.get("max_intron") if isinstance(raw.get("weights"), dict) else None
        try:
            prev_intron_val = int(prev_intron) if prev_intron is not None else None
        except (ValueError, TypeError):
            prev_intron_val = None
        if prev_intron_val != int(max_intron):
            old_label = prev_intron_val if prev_intron_val is not None else "unknown"
            reasons.append(f"max_intron changed ({old_label} -> {int(max_intron)})")

    if abinitio_preds is not None:
        prev_preds = raw.get("abinitio_preds") if isinstance(raw.get("weights"), dict) else None
        curr_preds = _files_to_fingerprints(abinitio_preds)
        if not isinstance(prev_preds, dict):
            reasons.append("prediction inputs not recorded")
        elif prev_preds != curr_preds:
            diffs = _diff_fingerprints(prev_preds, curr_preds)
            reasons.append(f"prediction inputs changed ({', '.join(diffs)})")

    if protein_alignments is not None:
        prev_prots = raw.get("protein_alignments") if isinstance(raw.get("weights"), dict) else None
        curr_prots = _files_to_fingerprints(protein_alignments)
        if not isinstance(prev_prots, dict):
            reasons.append("protein alignment inputs not recorded")
        elif prev_prots != curr_prots:
            diffs = _diff_fingerprints(prev_prots, curr_prots)
            reasons.append(f"protein alignments changed ({', '.join(diffs)})")

    if transcript_alignments is not None:
        prev_trans = raw.get("transcript_alignments") if isinstance(raw.get("weights"), dict) else None
        curr_trans = _files_to_fingerprints(transcript_alignments)
        if not isinstance(prev_trans, dict):
            reasons.append("transcript alignment inputs not recorded")
        elif prev_trans != curr_trans:
            diffs = _diff_fingerprints(prev_trans, curr_trans)
            reasons.append(f"transcript alignments changed ({', '.join(diffs)})")

    if reasons:
        return True, "; ".join(reasons)
    return False, "weights unchanged"


def write_consensus_weights(
    record,
    weightings,
    max_intron=None,
    abinitio_preds=None,
    protein_alignments=None,
    transcript_alignments=None,
):
    """
    Write the weights and consensus inputs used to build consensus predictions to a JSON record.

    When called with only (record, weightings), writes a flat {tool: weight} mapping
    for backward compatibility. When additional consensus inputs are supplied, writes
    a structured manifest containing weights, max_intron, and input file fingerprints.
    """
    weights_dict = _weightings_to_dict(weightings)
    if (
        max_intron is None
        and abinitio_preds is None
        and protein_alignments is None
        and transcript_alignments is None
    ):
        payload = weights_dict
    else:
        payload = {"weights": weights_dict}
        if max_intron is not None:
            payload["max_intron"] = int(max_intron)
        if abinitio_preds is not None:
            payload["abinitio_preds"] = _files_to_fingerprints(abinitio_preds)
        if protein_alignments is not None:
            payload["protein_alignments"] = _files_to_fingerprints(protein_alignments)
        if transcript_alignments is not None:
            payload["transcript_alignments"] = _files_to_fingerprints(transcript_alignments)
    with open(record, "w") as outfile:
        json.dump(payload, outfile, indent=2, sort_keys=True)


def utr_refinement_needs_rebuild(refined_consensus, record, consensus, bam_file, bam_library):
    """
    Decide whether an existing UTR-refined consensus GFF3 can be re-used for the given BAM inputs.
    """
    if not checkfile(refined_consensus):
        return True, "no existing UTR-refined consensus found"
    try:
        raw = load_json(record)
        if not isinstance(raw, dict):
            raise TypeError("record must be a JSON object")
    except (OSError, ValueError, TypeError, AttributeError):
        return True, "no record of the inputs used for existing UTR refinement"

    reasons = []
    curr_consensus_sha = file_sha256(consensus)
    if raw.get("consensus_sha256") != curr_consensus_sha:
        reasons.append("base consensus predictions changed")

    abs_bam = os.path.abspath(bam_file) if bam_file else None
    bam_size = os.stat(bam_file).st_size if bam_file and os.path.isfile(bam_file) else None
    if raw.get("bam_file") != abs_bam or raw.get("bam_size") != bam_size:
        reasons.append(f"bam file changed ({raw.get('bam_file', 'unknown')} -> {abs_bam})")

    if raw.get("bam_library") != bam_library:
        reasons.append(f"bam_library changed ({raw.get('bam_library', 'unknown')} -> {bam_library})")

    if reasons:
        return True, "; ".join(reasons)
    return False, "UTR refinement inputs unchanged"


def write_utr_refinement_record(record, consensus, bam_file, bam_library):
    """
    Write the inputs used for UTR refinement to a JSON record.
    """
    payload = {
        "consensus_sha256": file_sha256(consensus),
        "bam_file": os.path.abspath(bam_file) if bam_file else None,
        "bam_size": os.stat(bam_file).st_size if bam_file and os.path.isfile(bam_file) else None,
        "bam_library": bam_library,
    }
    with open(record, "w") as outfile:
        json.dump(payload, outfile, indent=2, sort_keys=True)


def denovo_predictions_needs_rebuild(
    pred_gff,
    record,
    fasta_file,
    bam_file,
    library_type,
    long_reads=False,
    min_protein_length=None,
    max_protein_length=None,
):
    """
    Decide whether cached annorefine de novo predictions can be re-used for the given inputs.
    """
    if not checkfile(pred_gff):
        return True, "no existing de novo predictions found"
    try:
        raw = load_json(record)
        if not isinstance(raw, dict):
            raise TypeError("record must be a JSON object")
    except (OSError, ValueError, TypeError, AttributeError):
        return True, "no record of the inputs used for existing de novo predictions"

    reasons = []
    curr_fasta_sha = file_sha256(fasta_file)
    if raw.get("fasta_sha256") != curr_fasta_sha:
        reasons.append("genome FASTA changed")

    abs_bam = os.path.abspath(bam_file) if bam_file else None
    bam_size = os.stat(bam_file).st_size if bam_file and os.path.isfile(bam_file) else None
    if raw.get("bam_file") != abs_bam or raw.get("bam_size") != bam_size:
        reasons.append(f"bam file changed ({raw.get('bam_file', 'unknown')} -> {abs_bam})")

    if raw.get("library_type") != library_type:
        reasons.append(
            f"library_type changed ({raw.get('library_type', 'unknown')} -> {library_type})"
        )

    if bool(raw.get("long_reads", False)) != bool(long_reads):
        reasons.append(
            f"long_reads changed ({raw.get('long_reads', False)} -> {bool(long_reads)})"
        )

    if raw.get("min_protein_length") != min_protein_length:
        reasons.append(
            f"min_protein_length changed ({raw.get('min_protein_length')} -> {min_protein_length})"
        )

    if raw.get("max_protein_length") != max_protein_length:
        reasons.append(
            f"max_protein_length changed ({raw.get('max_protein_length')} -> {max_protein_length})"
        )

    if reasons:
        return True, "; ".join(reasons)
    return False, "de novo prediction inputs unchanged"


def write_denovo_predictions_record(
    record,
    fasta_file,
    bam_file,
    library_type,
    long_reads=False,
    min_protein_length=None,
    max_protein_length=None,
):
    """
    Write the inputs used for annorefine de novo predictions to a JSON record.
    """
    payload = {
        "fasta_sha256": file_sha256(fasta_file),
        "bam_file": os.path.abspath(bam_file) if bam_file else None,
        "bam_size": os.stat(bam_file).st_size if bam_file and os.path.isfile(bam_file) else None,
        "library_type": library_type,
        "long_reads": bool(long_reads),
        "min_protein_length": min_protein_length,
        "max_protein_length": max_protein_length,
    }
    with open(record, "w") as outfile:
        json.dump(payload, outfile, indent=2, sort_keys=True)


def remove_files(paths):
    """
    Remove the files that exist from a list of paths.

    Parameters:
    - paths (list): File paths to remove; missing files are skipped.

    Returns:
    - list: The paths that were removed.
    """
    removed = []
    for f in paths:
        if os.path.isfile(f) or os.path.islink(f):
            os.remove(f)
            removed.append(f)
    return removed


@contextmanager
def process_handle(handle, mode="w"):
    """
    Context manager for handling subprocess I/O streams.

    This function provides a context manager for managing file handles or standard I/O streams
    when using `subprocess.run`. It yields and closes a file handle if a string is provided,
    otherwise it returns one of `subprocess.PIPE`, `subprocess.DEVNULL`, or `None`. If the handle
    is "STDOUT", it returns `subprocess.STDOUT` for redirecting stderr to stdout.

    Parameters:
    - handle: Determines the type of return:
      - True for `subprocess.PIPE`
      - False for `subprocess.DEVNULL`
      - None for `None`
      - str for a file handle to the specified path, or `subprocess.STDOUT` if handle is "STDOUT".
    - mode (str): The mode to open the file handle, one of "w", "r", "a".

    Returns:
    - Yields `subprocess.PIPE`, `subprocess.DEVNULL`, `subprocess.STDOUT`, `None`, or a file handle.
    """
    close_on_exit = False  # Do we need to make sure the output is closed correctly?
    if handle is True:  # send to PIPE
        output = subprocess.PIPE
    elif handle is False:  # send to /dev/null
        output = subprocess.DEVNULL
    elif handle == "STDOUT":  # special case for piping stderr to stdout
        output = subprocess.STDOUT
    elif (
        handle is None
    ):  # use None (default for input/stdout/stderr) - generally, will write to stdout/stderr
        output = None
    else:
        mode_list = ["a", "r", "w"]
        if mode not in mode_list:
            raise ValueError(f"Mode must be one of {mode_list}, not {mode}")
        output = open(handle, mode)
        close_on_exit = True

    try:
        yield output
    finally:
        if close_on_exit:
            output.close()


def runSubprocess(
    cmd,
    logfile,
    cwd=".",
    stdout=True,
    stderr=True,
    stdin=None,
    only_failed=False,
    raise_not_exit=False,
    env=False,
    monitor_memory=False,
    process_name=None,
    output_filter=None,
):
    """
    Run a command using subprocess and direct output and stderr.

    This function executes a command using `subprocess.run` or `subprocess.Popen`, directing
    the standard output and error streams based on the provided parameters. If output or error
    streams are captured, they are logged to `logfile.debug` if the command succeeds, or
    `logfile.error` if it fails.

    Parameters:
    - cmd (list[str] or str): The command to run.
    - logfile: Logger for debug and error messages.
    - cwd (str, optional): Directory to run the command in (default is ".").
    - stdout (bool, str, or None, optional): Determines where to direct stdout:
      - True: Capture stdout.
      - False: Send to /dev/null.
      - None: Write to stdout.
      - str: Write to a file.
    - stderr (bool, str, or None, optional): Determines where to direct stderr:
      - True: Capture stderr.
      - False: Send to /dev/null.
      - None: Write to stderr.
      - str: Write to a file, or if "STDOUT", redirect to stdout.
    - stdin (str or None, optional): If provided, reads input from the specified file.
    - only_failed (bool, optional): Only write stdout/stderr to the logfile if the command fails (default is False).
    - raise_not_exit (bool, optional): Raise a `subprocess.CalledProcessError` if the subprocess fails, rather than exiting (default is False).
    - env (dict or None, optional): Environment variables to pass to the subprocess.

    Raises:
    - subprocess.CalledProcessError: If the command fails and `raise_not_exit` is True.
    - SystemExit: If the command fails and `raise_not_exit` is False.
    """

    def logoutput(logname, process_result):
        # stdout/stderr can be None or '', both evaluate to False, but '' != None
        if process_result.stdout:
            logname(process_result.stdout)
        if process_result.stderr:
            logname(process_result.stderr)

    if isinstance(cmd, str):
        cmd = shlex.split(cmd)

    # Log the command being executed
    try:
        if hasattr(logfile, "debug"):
            logfile.debug(" ".join(cmd))
        elif callable(logfile):
            pass
    except AttributeError:
        pass

    proc_env = env if isinstance(env, dict) else None
    memory_stats = None
    with process_handle(stdout) as p_out, process_handle(
        stderr
    ) as p_error, process_handle(stdin, mode="r") as p_in:
        if monitor_memory:
            process = subprocess.Popen(
                cmd,
                cwd=cwd,
                stdin=p_in,
                stdout=p_out,
                stderr=p_error,
                universal_newlines=True,
                env=proc_env,
            )
            monitor_thread = None
            try:
                try:
                    from .memory import MemoryMonitor

                    monitor = MemoryMonitor()

                    def monitor_target():
                        nonlocal memory_stats
                        memory_stats = monitor.monitor_process(
                            process, process_name or " ".join(cmd[:2])
                        )

                    monitor_thread = threading.Thread(
                        target=monitor_target, daemon=True
                    )
                    monitor_thread.start()
                except ImportError:
                    pass
                out, err = process.communicate()
                process.stdout = out
                process.stderr = err
            except BaseException:
                if process.poll() is None:
                    process.kill()
                    process.wait()
                raise
            finally:
                if monitor_thread is not None:
                    monitor_thread.join(timeout=2.0)
        else:
            process = subprocess.run(
                cmd,
                cwd=cwd,
                stdin=p_in,
                stdout=p_out,
                stderr=p_error,
                universal_newlines=True,
                env=proc_env,
            )
    try:
        # Handle return code checking for both subprocess.run and subprocess.Popen
        if hasattr(process, "check_returncode"):
            process.check_returncode()  # subprocess.run case
        else:
            if process.returncode != 0:
                raise subprocess.CalledProcessError(process.returncode, cmd)

        if not only_failed:
            if output_filter is not None:
                output_filter(logfile, process.stdout, process.stderr)
            elif hasattr(logfile, "debug"):
                logoutput(logfile.debug, process)
            elif callable(logfile):
                pass
        # Keep detailed memory stats out of the normal logger path.
        # Structured records are still written to the dedicated JSONL file below.
        if memory_stats:
            try:
                output_dir = os.environ.get("FUNANNOTATE2_OUTPUT_DIR", os.getcwd())
                logs_dir = os.path.join(output_dir, "logfiles")
                if not os.path.exists(logs_dir):
                    try:
                        os.makedirs(logs_dir, exist_ok=True)
                    except OSError:
                        logs_dir = output_dir

                memory_log_file = os.path.join(
                    logs_dir, "predict-abinitio-memory-monitoring.jsonl"
                )

                tool_name = None
                contig_length = None
                contig_name = None

                if cmd:
                    cmd_str = " ".join(cmd).lower()
                    if "snap" in cmd_str:
                        tool_name = "snap"
                    elif "augustus" in cmd_str:
                        tool_name = "augustus"
                    elif "glimmerhmm" in cmd_str:
                        tool_name = "glimmerhmm"
                    elif "gmhmme3" in cmd_str or "genemark" in cmd_str:
                        tool_name = "genemark"

                if process_name and "-" in process_name and ".fasta" in process_name:
                    parts = process_name.split("-", 1)
                    if len(parts) > 1:
                        contig_name = parts[1].replace(".fasta", "")
                        for arg in cmd:
                            if arg.endswith(".fasta") and contig_name in arg:
                                if os.path.exists(arg):
                                    try:
                                        from .memory import get_contig_length

                                        contig_length = get_contig_length(arg)
                                    except ImportError:
                                        file_size = os.path.getsize(arg)
                                        contig_length = int(file_size / 1.1)

                memory_record = {
                    "timestamp": datetime.now().isoformat(),
                    "process_name": process_name or "subprocess",
                    "command": " ".join(cmd[:3]) if len(cmd) > 3 else " ".join(cmd),
                    "full_command": " ".join(cmd),
                    "tool_name": tool_name,
                    "contig_name": contig_name,
                    "contig_length_estimate": contig_length,
                    "memory_stats": memory_stats,
                }

                line_to_write = json.dumps(memory_record) + "\n"
                with open(memory_log_file, "a") as f:
                    try:
                        fcntl.flock(f.fileno(), fcntl.LOCK_EX)
                        f.write(line_to_write)
                        f.flush()
                    finally:
                        fcntl.flock(f.fileno(), fcntl.LOCK_UN)

            except Exception:
                pass
    except subprocess.CalledProcessError as e:
        if hasattr(logfile, "error"):
            logfile.error(f"CMD ERROR: {' '.join(cmd)}")
            logoutput(logfile.error, process)
        elif callable(logfile):
            logfile(f"CMD ERROR: {' '.join(cmd)}\n")
        if raise_not_exit:
            raise e
        else:
            raise SystemExit(1)

    return memory_stats


def runThreadJob(func, argList, cpus=2, progress=True):
    """
    Run multiple instances of a function concurrently using a thread pool.

    This function utilizes a thread pool to execute a given function concurrently with
    multiple sets of arguments. It provides an optional progress indicator to track the
    completion status of the tasks. All tasks complete and the executor is cleanly shut
    down before returning.

    Parameters:
    - func (callable): The function to run concurrently.
    - argList (list): A list of argument tuples/lists to pass to the function.
    - cpus (int, optional): Number of worker threads to use (default is 2).
    - progress (bool, optional): Flag to show a progress indicator (default is True).

    Returns:
    - list: A list of completed Future objects representing the result of each function call.
    """
    lock = Lock()
    tasks_total = len(argList)
    tasks_completed = 0
    tasks_failed = 0

    def _progress_indicator(future):
        nonlocal tasks_failed, tasks_completed
        with lock:
            if future.cancelled() or future.exception() is not None:
                tasks_failed += 1
            else:
                tasks_completed += 1
            remaining = tasks_total - tasks_completed - tasks_failed
            sys.stdout.write(
                f"  Progress: {tasks_completed}/{tasks_total} complete, {tasks_failed} failed, {remaining} remaining        \r"
            )
            if remaining == 0:
                sys.stdout.write("\r")

    results = []
    with ThreadPoolExecutor(max_workers=max(1, cpus)) as executor:
        for a in argList:
            future = executor.submit(func, *a)
            if progress:
                future.add_done_callback(_progress_indicator)
            results.append(future)

    return results


def runProcessJob(
    function, inputList, cpus=2, monitor_memory=False, memory_limit_gb=None
):
    """
    Run multiple instances of a function in parallel using multiprocessing.

    Results are returned in submission order and worker exceptions are propagated.

    Parameters:
    - function (function): The function to be executed in parallel.
    - inputList (list): A list of argument lists/tuples (or single values).
    - cpus (int, optional): The number of CPUs to be used for parallel processing (default is 2).
    - monitor_memory (bool, optional): Whether to enable memory monitoring (default is False).
    - memory_limit_gb (float, optional): Memory limit in GB to adjust CPU count (default is None).

    Returns:
    - list: A list containing the results of each function execution in input order.
    """
    if not inputList:
        return []

    if memory_limit_gb and monitor_memory:
        try:
            from .memory import get_system_memory_info, suggest_cpu_allocation

            memory_info = get_system_memory_info()
            if "error" not in memory_info:
                estimated_memory_per_process = 500  # MB default estimate
                suggestion = suggest_cpu_allocation(
                    estimated_memory_per_process, memory_limit_gb, cpus
                )
                if suggestion["memory_limited"]:
                    original_cpus = cpus
                    cpus = suggestion["suggested_cpus"]
                    print(
                        f"Memory constraint detected: reducing CPUs from {original_cpus} to {cpus}"
                    )
                    print(f"Available memory: {memory_info['available_gb']:.1f} GB")
                    print(
                        f"Memory utilization: {suggestion['memory_utilization_percent']:.1f}%"
                    )
        except ImportError:
            pass

    with multiprocessing.Pool(max(1, cpus)) as p:
        async_results = []
        for i in inputList:
            if isinstance(i, (list, tuple)):
                async_results.append(p.apply_async(function, args=i))
            else:
                async_results.append(p.apply_async(function, args=(i,)))
        return [r.get() for r in async_results]


def len_without_format(text):
    try:
        return len(remove_formatting(text))
    except TypeError:
        return len(str(text))


def remove_formatting(text):
    return re.sub("\033.*?m", "", text)


def colour(text, text_colour):
    bold_text = "bold" in text_colour
    text_colour = text_colour.replace("bold", "")
    underline_text = "underline" in text_colour
    text_colour = text_colour.replace("underline", "")
    text_colour = text_colour.replace("_", "")
    text_colour = text_colour.replace(" ", "")
    text_colour = text_colour.lower()
    if "red" in text_colour:
        coloured_text = RED
    elif "green" in text_colour:
        coloured_text = GREEN
    elif "yellow" in text_colour:
        coloured_text = YELLOW
    elif "dim" in text_colour:
        coloured_text = DIM
    else:
        coloured_text = ""
    if bold_text:
        coloured_text += BOLD
    if underline_text:
        coloured_text += UNDERLINE
    if not coloured_text:
        return text
    coloured_text += text + END_FORMATTING
    return coloured_text


END_FORMATTING = "\033[0m"
BOLD = "\033[1m"
UNDERLINE = "\033[4m"
RED = "\033[31m"
GREEN = "\033[32m"
MAGENTA = "\033[35m"
YELLOW = "\033[93m"
DIM = "\033[2m"


def green(text):
    return GREEN + text + END_FORMATTING


def bold_green(text):
    return GREEN + BOLD + text + END_FORMATTING


def red(text):
    return RED + text + END_FORMATTING


def magenta(text):
    return MAGENTA + text + END_FORMATTING


def bold_red(text):
    return RED + BOLD + text + END_FORMATTING


def bold(text):
    return BOLD + text + END_FORMATTING


def bold_underline(text):
    return BOLD + UNDERLINE + text + END_FORMATTING


def underline(text):
    return UNDERLINE + text + END_FORMATTING


def dim(text):
    return DIM + text + END_FORMATTING


def dim_underline(text):
    return DIM + UNDERLINE + text + END_FORMATTING


def bold_yellow(text):
    return YELLOW + BOLD + text + END_FORMATTING


def bold_yellow_underline(text):
    return YELLOW + BOLD + UNDERLINE + text + END_FORMATTING


def bold_red_underline(text):
    return RED + BOLD + UNDERLINE + text + END_FORMATTING


def print_table(
    table,
    alignments="",
    max_col_width=30,
    col_separation=3,
    indent=2,
    row_colour=None,
    sub_colour=None,
    row_extra_text=None,
    leading_newline=False,
    subsequent_indent="",
    return_str=False,
    header_format="underline",
    hide_header=False,
    fixed_col_widths=None,
    left_align_header=True,
    bottom_align_header=True,
):
    """
    Print a formatted table with customizable options.

    This function formats and prints a table based on the provided data and options. It supports
    alignment, column width customization, color formatting, and more. The table can be printed
    directly or returned as a string.

    Parameters:
    - table (list of list of str): A list of lists of strings, where each inner list represents a row.
    - alignments (str, optional): A string of 'L', 'R', or 'C' indicating the alignment for each column.
    - max_col_width (int, optional): Maximum width for each column; values longer than this will be wrapped (default is 30).
    - col_separation (int, optional): Number of spaces between columns (default is 3).
    - indent (int, optional): Number of spaces between the table and the left side of the terminal (default is 2).
    - row_colour (dict, optional): A dictionary of row indices and their color names.
    - sub_colour (dict, optional): A dictionary of values to color names for which the text color will be set.
    - row_extra_text (dict, optional): A dictionary of row indices and extra text to display after the row.
    - leading_newline (bool, optional): If True, the function will print a blank line above the table (default is False).
    - subsequent_indent (str, optional): String added to the start of wrapped text lines (default is "").
    - return_str (bool, optional): If True, the function will return a string of the table instead of printing it (default is False).
    - header_format (str, optional): The formatting (color, underline, etc.) of the header line (default is "underline").
    - hide_header (bool, optional): If True, the header is not printed (default is False).
    - fixed_col_widths (list, optional): A list to specify exact column widths (automatic if not used).
    - left_align_header (bool, optional): If False, the header will follow the column alignments (default is True).
    - bottom_align_header (bool, optional): If False, the header will align to the top, like other rows (default is True).
    - verbosity (int, optional): The table will only be logged if the logger verbosity is >= this value (default is 1).

    Returns:
    - str or None: Returns the formatted table as a string if `return_str` is True; otherwise, prints the table.
    """
    # this function is written by Ryan Wick in Unicycler code
    # modified to not support colors
    column_count = len(table[0])
    table = [x[:column_count] for x in table]
    table = [x + [""] * (column_count - len(x)) for x in table]
    if row_colour is None:
        row_colour = {}
    if sub_colour is None:
        sub_colour = {}
    if row_extra_text is None:
        row_extra_text = {}
    if leading_newline:
        print("")

    # Ensure the alignments string is the same length as the column count
    alignments += "L" * (column_count - len(alignments))
    alignments = alignments[:column_count]

    if fixed_col_widths is not None:
        col_widths = fixed_col_widths
    else:
        col_widths = [0] * column_count
        for row in table:
            col_widths = [
                min(max(col_widths[i], len_without_format(x)), max_col_width)
                for i, x in enumerate(row)
            ]
    separator = " " * col_separation
    indenter = " " * indent
    full_table_str = ""
    for i, row in enumerate(table):
        row = [str(x) for x in row]
        if hide_header and i == 0:
            continue

        if fixed_col_widths is not None:
            wrapped_row = []
            for col, fixed_width in zip(row, fixed_col_widths):
                wrapper = textwrap.TextWrapper(
                    subsequent_indent=subsequent_indent, width=fixed_width
                )
                wrapped_row.append(wrapper.wrap(col))
        else:
            wrapper = textwrap.TextWrapper(
                subsequent_indent=subsequent_indent, width=max_col_width
            )
            wrapped_row = [wrapper.wrap(x) for x in row]

        row_rows = max(len(x) for x in wrapped_row)
        if i == 0 and bottom_align_header:
            wrapped_row = [[""] * (row_rows - len(x)) + x for x in wrapped_row]

        for j in range(row_rows):
            row_line = [x[j] if j < len(x) else "" for x in wrapped_row]
            aligned_row = []
            for value, col_width, alignment in zip(row_line, col_widths, alignments):
                if alignment == "L" or (i == 0 and left_align_header):
                    aligned_row.append(value.ljust(col_width))
                elif alignment == "C":
                    aligned_row.append(value.center(col_width))
                else:
                    aligned_row.append(value.rjust(col_width))
            row_str = separator.join(aligned_row)
            if i in row_extra_text:
                row_str += row_extra_text[i]
            if i == 0 and header_format:
                row_str = colour(row_str, header_format)
            if i in row_colour:
                row_str = colour(row_str, row_colour[i])
            for text, colour_name in list(sub_colour.items()):
                row_str = row_str.replace(text, colour(text, colour_name))
            if j < row_rows - 1 and UNDERLINE in row_str:
                row_str = re.sub(r"\033\[4m", "", row_str)
            if return_str:
                full_table_str += indenter + row_str + "\n"
            else:
                print((indenter + row_str))
    if return_str:
        return full_table_str


def readBlocks(source, pattern):
    """
    Read lines from a source and yield blocks of lines that start with a specific pattern.

    This function processes a source line by line, grouping lines into blocks. A new block
    starts when a line begins with the specified `pattern`. Each block is yielded as a list
    of lines.

    Parameters:
    - source (iterable): The source to read lines from.
    - pattern (str): The pattern that the lines should start with to be considered as a new block.

    Yields:
    - list: A block of lines that start with the specified pattern.
    """
    buffer = []
    for line in source:
        try:
            line = line.decode("utf-8")
        except AttributeError:
            line = line
        if line.startswith(pattern):
            if buffer:
                yield buffer
            buffer = [line]
        else:
            buffer.append(line)
    yield buffer


def readBlocks2(source, startpattern, endpattern):
    """
    Read lines from a source and yield blocks of lines based on start and end patterns.

    This function processes a source line by line, grouping lines into blocks. A new block
    starts when a line begins with the specified `startpattern` or ends with the `endpattern`.
    Each block is yielded as a list of lines.

    Parameters:
    - source (iterable): The source to read line by line.
    - startpattern (str): The pattern that marks the start of a block.
    - endpattern (str): The pattern that marks the end of a block.

    Yields:
    - list: A block of lines that start with the `startpattern` or end with the `endpattern`.
    """
    buffer = []
    for line in source:
        try:
            line = line.decode("utf-8")
        except AttributeError:
            line = line
        if line.startswith(startpattern) or line.endswith(endpattern):
            if buffer:
                yield buffer
            buffer = [line]
        else:
            buffer.append(line)
    yield buffer


def rename_gff_contigs(gff, output, contigHeaderMap):
    """
    Rename contigs in a GFF3 file based on a provided mapping.

    This function reads a GFF3 file line by line and renames the contigs based on a provided
    mapping. The mapping is a dictionary where the keys are the original contig names and
    the values are the new names. The renamed GFF3 content is written to the specified output file.

    Parameters:
    - gff (str): The path to the input GFF3 file.
    - output (str): The path to the output GFF3 file.
    - contigHeaderMap (dict): A dictionary mapping original contig names to new names.

    Returns:
    - None
    """
    in_fasta = False
    with open(output, "w") as outfile:
        with open(gff, "r") as infile:
            for line in infile:
                if in_fasta:
                    if line.startswith(">"):
                        header = line[1:].rstrip("\r\n")
                        parts = header.split(None, 1)
                        if parts and parts[0] in contigHeaderMap:
                            new_id = contigHeaderMap[parts[0]]
                            rest = f" {parts[1]}" if len(parts) > 1 else ""
                            outfile.write(f">{new_id}{rest}\n")
                        else:
                            outfile.write(line)
                    else:
                        outfile.write(line)
                elif line.startswith("##FASTA"):
                    in_fasta = True
                    outfile.write(line)
                elif line.startswith("##sequence-region"):
                    parts = line.rstrip("\r\n").split()
                    if len(parts) >= 2 and parts[1] in contigHeaderMap:
                        parts[1] = contigHeaderMap[parts[1]]
                        outfile.write(" ".join(parts) + "\n")
                    else:
                        outfile.write(line)
                elif line.startswith("#"):
                    outfile.write(line)
                elif line.startswith(">"):
                    continue
                else:
                    cols = line.split("\t")
                    if cols[0] in contigHeaderMap:
                        cols[0] = contigHeaderMap[cols[0]]
                    outfile.write("\t".join(cols))


def filter_and_write_gff3(
    input_gff,
    output_gff,
    min_protein_length=30,
    max_protein_length=30000,
    sort_features=False,
    source=None,
):
    """
    Filter gene models by per-transcript protein length while writing GFF3 file.

    Reads a GFF3 file gene-by-gene, computes protein length from 1-based inclusive
    CDS coordinates per transcript (never summing across isoforms), keeps non-coding
    genes intact, and preserves/sorts child features per transcript independently.

    Parameters:
    - input_gff (str): Path to the input GFF3 file.
    - output_gff (str): Path to the output GFF3 file.
    - min_protein_length (int): Minimum protein length in amino acids (default: 30).
    - max_protein_length (int): Maximum protein length in amino acids (default: 30000).
    - sort_features (bool): If True, sort CDS/exon features within each transcript for gfftk compatibility (default: False).
    - source (str, optional): If provided, replace GFF3 column 2 (source) on every written feature line.

    Returns:
    - dict: Dictionary with keys 'kept' and 'filtered' containing counts of genes.
    """

    def calculate_protein_length(cds_coords):
        """Calculate protein length from 1-based inclusive CDS coordinates."""
        if not cds_coords:
            return 0
        total_cds_length = sum(end - start + 1 for start, end in cds_coords)
        return total_cds_length // 3

    def sort_child_features(feature_lines, strand):
        """Sort child features of a single transcript by type and genomic order."""
        if not sort_features:
            return feature_lines
        exon_lines = []
        cds_lines = []
        utr_lines = []
        other_lines = []
        for start, ftype, line in feature_lines:
            if ftype == "exon":
                exon_lines.append((start, line))
            elif ftype == "CDS":
                cds_lines.append((start, line))
            elif ftype in ("five_prime_UTR", "three_prime_UTR"):
                utr_lines.append((start, line))
            else:
                other_lines.append((start, line))
        reverse_sort = strand == "-"
        exon_lines.sort(key=lambda x: x[0], reverse=reverse_sort)
        cds_lines.sort(key=lambda x: x[0], reverse=reverse_sort)
        utr_lines.sort(key=lambda x: x[0], reverse=reverse_sort)
        other_lines.sort(key=lambda x: x[0], reverse=reverse_sort)
        return (
            exon_lines
            + cds_lines
            + utr_lines
            + other_lines
        )

    genes_kept = 0
    genes_filtered = 0

    def flush_gene(outfile, gene_line, gene_strand, transcripts, gene_direct_children):
        nonlocal genes_kept, genes_filtered
        if gene_line is None:
            return

        if not transcripts:
            # Non-coding or transcript-less gene (e.g., tRNA/rRNA/ncRNA): preserve intact
            outfile.write(gene_line)
            for _, _, child_line in gene_direct_children:
                outfile.write(child_line)
            genes_kept += 1
            return

        kept_transcripts = []
        for tid, tinfo in transcripts.items():
            if tinfo["type"] in ("mRNA", "transcript") and tinfo["cds_coords"]:
                prot_len = calculate_protein_length(tinfo["cds_coords"])
                if min_protein_length <= prot_len <= max_protein_length:
                    kept_transcripts.append(tinfo)
            else:
                # Non-coding transcript (no CDS, e.g., tRNA/rRNA/ncRNA)
                kept_transcripts.append(tinfo)

        if not kept_transcripts:
            genes_filtered += 1
            return

        outfile.write(gene_line)
        for _, _, child_line in gene_direct_children:
            outfile.write(child_line)
        for tinfo in kept_transcripts:
            outfile.write(tinfo["line"])
            children = sort_child_features(tinfo["children"], tinfo["strand"] or gene_strand)
            if sort_features:
                for _, child_line in children:
                    outfile.write(child_line)
            else:
                for _, _, child_line in children:
                    outfile.write(child_line)
        genes_kept += 1

    current_gene_line = None
    current_gene_strand = None
    current_transcripts = {}
    current_direct_children = []
    last_transcript_id = None
    gene_counter = 0

    with open(output_gff, "w") as outfile:
        outfile.write("##gff-version 3\n")

        with open(input_gff, "r") as infile:
            for line in infile:
                if line.startswith("#"):
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 9:
                    continue

                if source is not None:
                    cols[1] = source
                    line = "\t".join(cols) + "\n"

                feature_type = cols[2]
                start = int(cols[3])
                end = int(cols[4])
                strand = cols[6]

                attr_dict = {}
                for attr in cols[8].split(";"):
                    if "=" in attr:
                        key, val = attr.split("=", 1)
                        attr_dict[key] = val

                if feature_type == "gene":
                    flush_gene(
                        outfile,
                        current_gene_line,
                        current_gene_strand,
                        current_transcripts,
                        current_direct_children,
                    )
                    gene_counter += 1
                    current_gene_line = line
                    current_gene_strand = strand
                    current_transcripts = {}
                    current_direct_children = []
                    last_transcript_id = None

                elif feature_type in ("mRNA", "transcript", "tRNA", "rRNA", "ncRNA", "lnc_RNA", "snRNA", "snoRNA"):
                    if current_gene_line is not None:
                        tid = attr_dict.get("ID") or f"_tx_{gene_counter}_{len(current_transcripts) + 1}"
                        current_transcripts[tid] = {
                            "type": feature_type,
                            "line": line,
                            "strand": strand,
                            "cds_coords": [],
                            "children": [],
                        }
                        last_transcript_id = tid

                else:
                    if current_gene_line is None:
                        continue
                    parent_raw = attr_dict.get("Parent", "")
                    parents = [p.strip() for p in parent_raw.split(",") if p.strip()]
                    matched = [p for p in parents if p in current_transcripts]
                    if not matched and last_transcript_id and not parents:
                        matched = [last_transcript_id]
                    if matched:
                        for pid in matched:
                            tinfo = current_transcripts[pid]
                            tinfo["children"].append((start, feature_type, line))
                            if feature_type == "CDS":
                                tinfo["cds_coords"].append((start, end))
                    else:
                        current_direct_children.append((start, feature_type, line))

        flush_gene(
            outfile,
            current_gene_line,
            current_gene_strand,
            current_transcripts,
            current_direct_children,
        )

    return {"kept": genes_kept, "filtered": genes_filtered}
