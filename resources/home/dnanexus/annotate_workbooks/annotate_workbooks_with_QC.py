from __future__ import annotations

import pandas as pd
import argparse
import json
import csv
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import os
import logging
from typing import Callable, Tuple

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(process)d] %(levelname)s: %(message)s"
)

# one row of the QC TSV: (label, value)
Row = Tuple[str, str]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Write a per-sample QC TSV from MultiQC and mosdepth outputs")
    parser.add_argument("--multiqc_folder", required=True,
                        help="Path to directory containing MultiQC txt files")
    parser.add_argument("--intersect_folder", required=True,
                        help="Path to directory containing intersected bed files")
    parser.add_argument("--config", required=True,
                        help="Path to config file setting the QC table rows")
    parser.add_argument("--sample", required=True,
                        help="Sample name, from the mosdepth per-base filename")
    parser.add_argument("--output", required=True, type=Path,
                        help="Path to write the QC TSV to")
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


def build_qc_rows(sample_row: pd.Series, config: dict) -> list[Row]:
    """
    Build the (label, value) rows for one sample, in config["tsv_rows"] order.
    Only the metrics named in the config are computed, so an assay whose
    config leaves a row out (e.g. no sex check for Atlas/CGP) gets no
    warning and no NA row for it.

    Args:
        sample_row (pd.Series): the sample's row of the combined QC table
        config (dict): the QC config
    Returns:
        rows (list): (label, value) tuples
    """
    sample = sample_row["Sample"]
    formatters: dict[str, Callable[[], str]] = {
        # general stats, already a percentage; 2 dp, always showing both
        # decimals (100.00%, not 100.0%), so a format spec, not round()
        "100_coverage": lambda: f"{sample_row['picard_hsmetrics-picard_target_bases_100X']:.2f}%",
        "250_coverage": lambda: f"{round(sample_row['custom_content_custom_coverage-250x'], 1)}%",
        "freemix": lambda: f"{round(sample_row['verifybamid-FREEMIX'], 3)}%",
        "M_reads": lambda: f"{round(sample_row['samtools_flagstat-mapped_passed'], 1)}",
        "fold_80": lambda: f"{round(sample_row['FOLD_80_BASE_PENALTY'], 1)}",
        "insert_size": lambda: f"{int(sample_row['picard_insertsizemetrics-summed_median'])} bp",
    }
    rows = []
    for row in config["tsv_rows"]:
        metric = row["metric"]
        if metric == "sex_check":
            value = get_sex_check(sample_row)
        elif metric in formatters:
            value = format_metric(formatters[metric], sample, metric)
        else:
            raise ValueError(f"Unknown metric in config tsv_rows: {metric}")
        rows.append((row["label"], value))
    return rows


def build_depth_rows(
        gene_depths: dict[str, int],
        gene_pos: dict[str, tuple[str, str]],
        config: dict) -> list[Row]:
    """
    Build a row for each config["gene_depths"] key, as 'pos: depthx',
    or NA if no reads cover it. Replaces write_gene_depth_to_cell().

    Args:
        gene_depths (dict): {key: min_depth}, from get_min_depth_per_gene()
        gene_pos (dict): {key: (start, end)}, from get_min_depth_per_gene()
        config (dict): the QC config
    Returns:
        rows (list): (key, value) tuples
    """
    rows = []
    for key in config.get("gene_depths", []):
        if key not in gene_depths:
            logging.warning(f"No depth found for {key}; set to NA")
            rows.append((key, "NA"))
            continue
        start, end = gene_pos[key]
        one_based_start = int(start) + 1
        if int(end) - int(start) > 1:
            pos = f"{one_based_start}-{end}"
        else:
            pos = f"{one_based_start}"
        rows.append((key, f"{pos}: {gene_depths[key]}x"))
    return rows


def write_tsv(path: Path, header: list[str], rows: list[Row]) -> None:
    """
    Write a tab-separated QC table. Always writes the header row, as
    generate_workbook crashes on a 0-byte file.

    Args:
        path (Path): file to write
        header (list): column names, from config["tsv_header"]
        rows (list): (label, value) tuples
    """
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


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
