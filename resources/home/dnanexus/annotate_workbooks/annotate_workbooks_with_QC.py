from __future__ import annotations

import pandas as pd
import argparse
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import os
import logging

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(process)d] %(levelname)s: %(message)s"
)

# one row of the QC TSV: (label, value)
Row = Tuple[str, str]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Annotate sample workbooks with QC metrics")
    parser.add_argument("--multiqc_folder", required=True,
                        help="Path to directory containing MultiQC txt files")
    parser.add_argument("--reports_folder", required=True,
                        help="Path to directory containing sample workbooks")
    parser.add_argument("--intersect_folder", required=True,
                        help="Path to directory containing intersected bed files")
    parser.add_argument("--config", required=True,
                        help="Path to config file with cell name and location")
    parser.add_argument("--file_suffix", required=True,
                        help="string for customisable file suffix")
    parser.add_argument("--intersect_suffix", default=".intersect.bed",
                        help="suffix used to find intersected bed files")
    return parser.parse_args()


def create_combined_qc(multiqc_path):
    """
    Create one large table of all relevant QC metrics
    Args:
        multiqc_path (Path): path to multiqc folder
    Returns:
        combined_qc (df): dataframe of relevant QC metrics
    """
    # get general statistics, picard hs metrics and somalier

    general_stats_path = multiqc_path / config_file.get(
        "multiqc_file_names", {}).get("general_stats_file")
    hsmetrics_path = multiqc_path / config_file.get(
        "multiqc_file_names", {}).get("hsmetrics_file")
    sexcheck_path = multiqc_path / config_file.get(
        "multiqc_file_names", {}).get("sexcheck_file")
    somalier_path = multiqc_path / config_file.get(
        "multiqc_file_names", {}).get("somalier_file")

    # try finding sex check data, if not produced try somalier
    try:
        sexcheck = pd.read_csv(sexcheck_path, sep="\t")
    except FileNotFoundError as e:
        logging.info(f"Sexcheck not found: {e.filename}, looking for somalier")
        try:
            # if sex check file does not exist, find somalier check
            sexcheck = pd.read_csv(somalier_path, sep="\t")
        except FileNotFoundError as e:
            logging.error(f"Required MultiQC file missing: {e.filename}")
            raise
    except pd.errors.ParserError as e:
        logging.error(f"Failed to parse MultiQC file: {e}")
        raise

    try:
        general_stats = pd.read_csv(general_stats_path, sep="\t")
        hsmetrics = pd.read_csv(hsmetrics_path, sep="\t")
    except FileNotFoundError as e:
        logging.error(f"Required MultiQC file missing: {e.filename}")
        raise
    except pd.errors.ParserError as e:
        logging.error(f"Failed to parse MultiQC file: {e}")
        raise

    # combine into one qc table
    hs_sexcheck = pd.merge(hsmetrics, sexcheck, on="Sample")
    combined_qc = pd.merge(general_stats, hs_sexcheck, on="Sample")

    return combined_qc


def create_variant_key(gene, variant):
    """
    Create a key for a gene and variant combination to match config

    Args:
        gene (str): gene name
        variant (str): variant name
    Returns:
        key (str): unique key for gene and variant
    """
    if not variant or variant == ".":
        return gene
    return f"{gene}-{variant}"


def get_min_depth_per_gene(intersect_path):
    """
    Parse intersected bed file to {gene: min_depth}, {gene: start, end}

    Args:
        intersect_path (Path): path to intersected bed file
    Returns:
        gene_depths (dict): {gene: min_depth}
        gene_pos (dict): {gene: start, end}
    """
    gene_depths = {}
    gene_pos = {}

    with open(intersect_path) as f:
        for line in f:
            fields = line.strip().split("\t")
            if len(fields) < 9:
                continue
            # this assumes output from bedtools intersect run with
            # -wa -wb mosdepth per base bed + target bed
            depth = int(fields[3])
            start = fields[5]
            end = fields[6]
            gene = fields[7]
            variant = fields[8]

            key = create_variant_key(gene, variant)

            if key not in gene_depths or depth < gene_depths[key]:
                gene_depths[key] = depth
                gene_pos[key] = (start, end)

    return gene_depths, gene_pos


def format_metric(func: Callable[[], str], sample: str, name: str) -> str:
    """
    Return a formatted metric, or NA if its value is missing

    Args:
        func (callable): returns the formatted value from the sample's row
        sample (str): sample name, for the log
        name (str): metric name from the config, for the log
    Returns:
        value (str): formatted value, or "NA"
    """
    try:
        value = func()
    except KeyError as err:
        logging.warning(f"{err}: column missing for {sample}; {name} set to NA")
        return "NA"
    except ValueError:
        # int() of an empty (NaN) value, e.g. insert size
        logging.warning(f"{name} empty for {sample}; set to NA")
        return "NA"
    if "nan" in value:
        logging.warning(f"{name} empty for {sample}; set to NA")
        return "NA"
    return value


def get_sex_check(sample_row: pd.Series) -> str:
    """
    Get the sex check result, falling back to somalier, as v1.1.0 did

    Args:
        sample_row (pd.Series): the sample's row of the combined QC table
    Returns:
        sex_check (str): sex check result, or "NA" if neither is present
    """
    if "matched" in sample_row:
        return f"{sample_row['matched']}"
    if "Match_Sexes" in sample_row:
        return f"Somalier used. Sex match: {sample_row['Match_Sexes']}"
    logging.warning(f"No sex check or somalier result for {sample_row['Sample']}; set to NA")
    return "NA"


def main():
    global config_file, file_suffix, intersect_suffix
    args = parse_args()

    multiqc_folder = args.multiqc_folder
    reports_folder = args.reports_folder
    intersect_folder = args.intersect_folder
    config = args.config
    file_suffix = args.file_suffix
    intersect_suffix = args.intersect_suffix

    # read config string into dict
    with open(config, "r") as f:
        config_file = json.load(f)

    logging.info(f"Config: {config_file}")

    # validate config
    cell_locations = config_file.get("cell_locations", {})
    multiqc_file_names = config_file.get("multiqc_file_names", {})

    required_cells = {
        "250_coverage", "freemix", "M_reads", "fold_80",
        "insert_size", "somalier", "somalier_text", "gene_depths"
    }
    required_multiqc_files = {
        "general_stats_file", "hsmetrics_file",
        "sexcheck_file", "somalier_file"
    }

    missing_cell_locations = [
        f"cell_locations.{key}" for key in required_cells
        if not cell_locations.get(key)]
    missing_file_names = [
        f"multiqc_file_names.{key}" for key in required_multiqc_files
        if not multiqc_file_names.get(key)]
    if missing_cell_locations or missing_file_names:
        missing = ', '.join(missing_cell_locations + missing_file_names)
        raise ValueError(f"Missing required config values: {missing}")

    # set paths
    multiqc_path = Path(multiqc_folder)
    reports_path = Path(reports_folder)
    intersect_path = Path(intersect_folder)

    logging.info(f"MultiQC path: {multiqc_path}")
    logging.info(f"Reports path: {reports_path}")
    logging.info(f"Intersected beds path: {intersect_path}")

    logging.info("Beginning python")
    qc_table = create_combined_qc(multiqc_path)

    with ProcessPoolExecutor(max_workers=os.cpu_count()) as executor:
        logging.info(f"Using {os.cpu_count()} CPU cores")
        futures = [
            executor.submit(annotate_workbook, row, reports_path)
            for _, row in qc_table.iterrows()
        ]
        for f in futures:
            f.result()

    logging.info("Reports annotated with run QC")

    annotate_gene_depths(intersect_path, file_suffix)

    logging.info("Reports annotated with gene depths")


if __name__ == "__main__":
    main()
