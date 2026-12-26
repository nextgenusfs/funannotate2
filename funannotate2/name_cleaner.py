#!/usr/bin/env python3

import logging
import os
import re

# Set up logger
logger = logging.getLogger(__name__)


_EC_PREFIX_RE = re.compile(r"\bEC\s+\d+(?:\.\d+){0,3}\b", re.IGNORECASE)
_VALID_GENE_NAME_RE = re.compile(r"[A-Za-z][A-Za-z0-9_-]{2,}")


# Helper functions
def number_present(s):
    """Check if a string contains any digits."""
    return any(i.isdigit() for i in s)


def morethanXnumbers(s, num):
    """Check if a string contains strictly more than X numeric characters."""
    count = sum(1 for i in s if i.isdigit())
    return count > num


def capfirst(x):
    """Capitalize the first letter of a string."""
    return x[0].upper() + x[1:] if x else x


class NameCleaner:
    """
    Class for cleaning and validating gene names and product descriptions
    according to NCBI submission rules.
    """

    def __init__(self, db_path=None, custom_file=None):
        """
        Initialize the NameCleaner with the path to the curated gene products database.

        Args:
            db_path (str, optional): Path to the database directory. If None, uses FUNANNOTATE2_DB env variable.
            custom_file (str, optional): Path to a custom file with gene-specific annotations.
        """
        if db_path is None:
            db_path = os.environ.get("FUNANNOTATE2_DB")
            if not db_path:
                raise ValueError("FUNANNOTATE2_DB environment variable not set")

        self.curated_file = os.path.join(db_path, "ncbi_cleaned_gene_products.txt")
        self.curated_names = self._load_curated_names()

        # Initialize custom annotations dictionary
        self.custom_annotations = {}

        # Load custom file if provided
        if custom_file and os.path.exists(custom_file):
            logger.info(f"Loading custom annotations from {custom_file}")
            self.custom_annotations = self._load_custom_annotations(custom_file)
            logger.info(f"Loaded custom annotations for {len(self.custom_annotations)} genes")
        self.bad_words = ["(Fragment)", "homolog", "homolog,", "AltName:"]

        # Word replacements for product descriptions (applied with word boundaries, longest-first)
        self.replacements = {
            "potential": "putative",
            "possible": "putative",
            "probable": "putative",
            "conserved hypothetical protein": "hypothetical protein",
            "conserved protein": "hypothetical protein",
            "unnamed protein product": "hypothetical protein",
            "unknown protein": "hypothetical protein",
            "hypothetical conserved protein": "hypothetical protein",
            "match to protein": "hypothetical protein",
            "similar to protein": "hypothetical protein",
            "domain-containing protein": "domain protein",
            "ortholog of": "",
            "ortholog to": "",
            "homolog of": "",
            "homolog to": "",
            "homologue of": "",
            "homologue to": "",
            "similar to": "",
            "fragment": "",
            "homolog": "",
            "homologue": "",
            "domain-containing": "domain",
            "like protein": "protein",
            "protein family": "family",
            "family domain": "domain",
            "related protein": "protein",
            "containing protein": "protein",
            "domain containing": "domain",
            "interacting protein": "protein",
            "induced protein": "protein",
            "regulated protein": "protein",
            "expressed protein": "protein",
            "specific protein": "protein",
            "sensitive protein": "protein",
            "responsive protein": "protein",
            "modulated protein": "protein",
            "enhanced protein": "protein",
            "precursor": "",
        }

        # Compile regex pattern for replacements
        self.rep_pattern = self._compile_replacements()

    def _load_curated_names(self):
        """
        Load the curated gene names and product descriptions from the database file.

        Returns:
            dict: Dictionary mapping gene names to product descriptions.
        """
        curated = {}
        entry_count = 0
        try:
            with open(self.curated_file, "r") as f:
                for line in f:
                    if line.startswith("#"):
                        continue
                    try:
                        name, product = line.strip().split("\t", 1)
                        curated[name] = product
                        # Also add lowercase version for case-insensitive matching
                        curated[name.lower()] = product
                        entry_count += 1
                    except ValueError:
                        continue
            logger.info(f"Loaded {entry_count} curated gene names and products")
            return curated
        except (FileNotFoundError, IOError) as e:
            logger.error(f"Error loading curated gene names: {e}")
            return {}

    def _load_custom_annotations(self, file_path):
        """
        Load custom annotations from a file.

        The file should be a tab-delimited file with three columns:
        1. gene_id: The gene or transcript ID
        2. annotation_type: The type of annotation (e.g., "name", "product", "note")
        3. annotation_value: The annotation value

        Args:
            file_path (str): Path to the custom annotations file.

        Returns:
            dict: Dictionary mapping gene IDs to annotation dictionaries.
        """
        custom = {}
        try:
            with open(file_path, "r") as f:
                for line_num, line in enumerate(f, 1):
                    if line.startswith("#") or not line.strip():
                        continue
                    try:
                        raw = line.rstrip("\r\n")
                        parts = raw.split("\t", 2)
                        if len(parts) < 3:
                            logger.warning(
                                f"Line {line_num} in {file_path} does not have 3 columns, skipping"
                            )
                            continue

                        gene_id = parts[0].strip()
                        annot_type = parts[1].strip()
                        annot_value = parts[2].strip()
                        if not gene_id or not annot_type or not annot_value:
                            continue

                        # Initialize the gene entry if it doesn't exist
                        if gene_id not in custom:
                            custom[gene_id] = {}

                        # Add the annotation to the gene
                        if annot_type not in custom[gene_id]:
                            custom[gene_id][annot_type] = []

                        # Add the annotation value
                        custom[gene_id][annot_type].append(annot_value)
                    except ValueError as e:
                        logger.warning(f"Error parsing line {line_num} in {file_path}: {e}")
                        continue
            return custom
        except (FileNotFoundError, IOError) as e:
            logger.error(f"Error loading custom annotations: {e}")
            return {}

    def _compile_replacements(self):
        """
        Compile a case-insensitive, word-boundary, longest-first regex for replacements.

        Returns:
            re.Pattern: Compiled regex pattern.
        """
        sorted_keys = sorted(self.replacements.keys(), key=len, reverse=True)
        self.rep_dict = {k.lower(): v for k, v in self.replacements.items()}
        pattern = "|".join(rf"\b{re.escape(k)}\b" for k in sorted_keys)
        return re.compile(pattern, re.IGNORECASE)

    def clean_name(self, name):
        """
        Clean and validate a gene name.

        Args:
            name (str): The gene name to clean.

        Returns:
            str or None: The cleaned gene name, or None if invalid.
        """
        if not name or not isinstance(name, str):
            return None

        if (
            _VALID_GENE_NAME_RE.fullmatch(name)
            and not name.lower().startswith("orf")
            and not morethanXnumbers(name, 3)
        ):
            return name

        return None

    def clean_product(self, product, gene_name=None):
        """
        Clean a product description.

        Args:
            product (str): The product description to clean.
            gene_name (str, optional): The gene name, used to check for presence in product.

        Returns:
            str: The cleaned product description.
        """
        if not product:
            return "hypothetical protein"

        # Remove bad words (case-insensitive exact tokens)
        bad_lower = {w.lower() for w in self.bad_words}
        filtered_words = [
            w for w in product.split(" ") if w.lower() not in bad_lower
        ]
        product = " ".join(filtered_words)

        # Strip standalone EC numbers safely without affecting words like "SEC"
        product = _EC_PREFIX_RE.sub("", product)

        # Apply word-boundary, longest-first, case-insensitive replacements
        product = self.rep_pattern.sub(
            lambda m: self.rep_dict[m.group(0).lower()], product
        )

        # Check for problematic descriptions and convert to Gene1p format
        if gene_name:
            if (
                "By similarity" in product
                or "Required for" in product
                or "nvolved in" in product
                or f"protein {gene_name}" == product
                or f"{gene_name} protein" == product
                or "nherit from" in product
                or len(product) > 100
            ):
                return capfirst(gene_name.lower() + "p")

        # Clean up formatting
        product = " ".join(product.split())
        product = product.replace("()", "")
        if "(" in product and ")" not in product:
            product = product.split("(")[0].rstrip()
        product = product.replace(" ,", ",").strip(" ,;:")

        return product if product else "hypothetical protein"

    def get_curated_product(self, gene_name):
        """
        Get the curated product description for a gene name.

        Args:
            gene_name (str): The gene name to look up.

        Returns:
            str or None: The curated product description, or None if not found.
        """
        if gene_name in self.curated_names:
            return self.curated_names[gene_name]
        elif gene_name.lower() in self.curated_names:
            return self.curated_names[gene_name.lower()]
        return None

    def process_annotation(self, annotation, gene_id=None):
        """
        Process an annotation dictionary to clean gene names and product descriptions.

        Args:
            annotation (dict): The annotation dictionary to process.
            gene_id (str, optional): The gene ID for custom annotations.

        Returns:
            dict: The processed annotation dictionary.
        """
        result = {
            k: list(v) if isinstance(v, list) else v for k, v in annotation.items()
        }
        has_custom_name = False
        has_custom_product = False

        # Apply custom annotations if gene_id is provided and exists in custom annotations
        if gene_id and gene_id in self.custom_annotations:
            custom = self.custom_annotations[gene_id]
            logger.info(f"Applying custom annotations for {gene_id}")

            single_value_types = {"name", "product"}
            for annot_type, values in custom.items():
                if not values:
                    continue

                if annot_type in single_value_types:
                    result[annot_type] = list(values)
                    if annot_type == "name":
                        has_custom_name = True
                    elif annot_type == "product":
                        has_custom_product = True
                    logger.debug(f"Replaced {annot_type} for {gene_id}: {values}")
                else:
                    if annot_type not in result:
                        result[annot_type] = []
                    for value in values:
                        if value not in result[annot_type]:
                            result[annot_type].append(value)
                    logger.debug(f"Added {annot_type} for {gene_id}: {values}")

        resolved_curated_product = False
        # Process name if present and not overridden by custom annotation
        if not has_custom_name and "name" in result:
            names = result["name"]
            if isinstance(names, list) and names:
                curated_name = None
                curated_product = None

                for name in names:
                    product = self.get_curated_product(name)
                    if product:
                        curated_name = name
                        curated_product = product
                        break

                if curated_name:
                    result["name"] = [curated_name]
                    if not has_custom_product:
                        result["product"] = [curated_product]
                        resolved_curated_product = True
                else:
                    valid_names = []
                    for n in names:
                        cleaned_n = self.clean_name(n)
                        if cleaned_n and cleaned_n not in valid_names:
                            valid_names.append(cleaned_n)
                    if valid_names:
                        result["name"] = valid_names
                    else:
                        del result["name"]

        # Process product if present and not overridden by custom or curated product
        if not has_custom_product and not resolved_curated_product and "product" in result:
            products = result["product"]
            names = result.get("name", [])
            name = names[0] if (isinstance(names, list) and names) else None

            if isinstance(products, list) and products:
                cleaned_product = self.clean_product(products[0], name)
                result["product"] = [cleaned_product]

        return result


def clean_annotations(annotations, custom_file=None):
    """
    Clean gene names and product descriptions in a collection of annotations.

    Args:
        annotations (dict): Dictionary of annotations keyed by gene ID.
        custom_file (str, optional): Path to a custom file with gene-specific annotations.

    Returns:
        dict: Dictionary of cleaned annotations.
    """
    cleaner = NameCleaner(custom_file=custom_file)
    cleaned = {}

    for gene_id, annot in annotations.items():
        cleaned[gene_id] = cleaner.process_annotation(annot, gene_id=gene_id)

    return cleaned


def write_problematic_annotations(annotations, output_file, cleaner=None):
    """
    Write problematic gene names and products to a file for manual curation.

    Args:
        annotations (dict): Dictionary of annotations keyed by gene ID.
        output_file (str): Path to output file.
        cleaner (NameCleaner, optional): Existing NameCleaner instance to reuse.

    Returns:
        int: Number of problematic annotations written.
    """
    cleaner = cleaner or NameCleaner()
    problematic = []

    for gene_id, annot in annotations.items():
        if gene_id in cleaner.custom_annotations:
            continue
        if "name" in annot and "product" in annot:
            names = annot["name"]
            products = annot["product"]

            if isinstance(names, list) and names and isinstance(products, list) and products:
                name = names[0]
                product = products[0]

                if cleaner.get_curated_product(name) is None:
                    if (
                        "By similarity" in product
                        or "Required for" in product
                        or "nvolved in" in product
                        or f"protein {name}" == product
                        or f"{name} protein" == product
                        or "nherit from" in product
                        or len(product) > 100
                    ):
                        problematic.append((gene_id, name, product))

    if problematic:
        with open(output_file, "w") as f:
            f.write("#gene_id\tname\tproduct\n")
            for gene_id, name, product in problematic:
                f.write(f"{gene_id}\t{name}\t{product}\n")

    return len(problematic)


def write_new_valid_annotations(annotations, output_file, cleaner=None):
    """
    Write new gene names and products that pass validation but aren't in the curated database.

    Args:
        annotations (dict): Dictionary of annotations keyed by gene ID.
        output_file (str): Path to output file.
        cleaner (NameCleaner, optional): Existing NameCleaner instance to reuse.

    Returns:
        int: Number of new valid annotations written.
    """
    cleaner = cleaner or NameCleaner()
    new_valid = set()

    for gene_id, annot in annotations.items():
        if gene_id in cleaner.custom_annotations:
            continue
        if "name" in annot and "product" in annot:
            names = annot["name"]
            products = annot["product"]

            if isinstance(names, list) and names and isinstance(products, list) and products:
                name = names[0]
                product = products[0]

                if (
                    cleaner.get_curated_product(name) is None
                    and cleaner.clean_name(name) is not None
                ):
                    cleaned_product = cleaner.clean_product(product, name)
                    if (
                        cleaned_product.strip()
                        and cleaned_product != "hypothetical protein"
                        and cleaned_product.lower() != name.lower() + "p"
                    ):
                        new_valid.add((name, cleaned_product))

    if new_valid:
        with open(output_file, "w") as f:
            f.write("#Name\tDescription\n")
            for name, product in sorted(new_valid):
                f.write(f"{name}\t{product}\n")

    return len(new_valid)
