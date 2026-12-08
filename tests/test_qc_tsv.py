"""Unit tests for the per-sample QC TSV functions in annotate_workbooks_with_QC.py"""
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.append(str(
    Path(__file__).resolve().parents[1] / "resources/home/dnanexus/annotate_workbooks"))
import annotate_workbooks_with_QC as qc  # noqa: E402

# the rows in the MYE config v3.0.0
MYE_ROWS = [
    {"label": "100x", "metric": "100_coverage"},
    {"label": "250x", "metric": "250_coverage"},
    {"label": "Contamination", "metric": "freemix"},
    {"label": "Total reads M", "metric": "M_reads"},
    {"label": "Fold 80", "metric": "fold_80"},
    {"label": "Insert size", "metric": "insert_size"},
    {"label": "Sex check", "metric": "sex_check"},
]
DEPTH_CONFIG = {"gene_depths": ["JAK2-V617F"]}


def sample_row(**overrides) -> pd.Series:
    """A sample's row of the combined QC table, with made-up values."""
    values = {
        "Sample": "S1",
        "picard_hsmetrics-picard_target_bases_100X": 99.612,
        "custom_content_custom_coverage-250x": 98.67,
        "verifybamid-FREEMIX": 0.0123,
        "samtools_flagstat-mapped_passed": 45.31,
        "FOLD_80_BASE_PENALTY": 1.42,
        "picard_insertsizemetrics-summed_median": 182.0,
        "matched": True,
    }
    values.update(overrides)
    return pd.Series(values)


# build_qc_rows

def test_mye_rows_formatted_as_v1_1_0() -> None:
    """Every MYE row, in config order, formatted as on the v1.1.0 summary sheet."""
    assert qc.build_qc_rows(sample_row(), {"tsv_rows": MYE_ROWS}) == [
        ("100x", "99.61%"),
        ("250x", "98.7%"),
        ("Contamination", "0.012%"),
        ("Total reads M", "45.3"),
        ("Fold 80", "1.4"),
        ("Insert size", "182 bp"),
        ("Sex check", "True"),
    ]


def test_100x_keeps_trailing_zeros() -> None:
    """100x always shows 2 decimals: 100.00%, not 100.0%."""
    config = {"tsv_rows": [{"label": "100x", "metric": "100_coverage"}]}
    row = sample_row(**{"picard_hsmetrics-picard_target_bases_100X": 100.0})
    assert qc.build_qc_rows(row, config) == [("100x", "100.00%")]


def test_missing_column_is_na() -> None:
    """A missing MultiQC column gives NA, not a crash."""
    config = {"tsv_rows": [{"label": "250x", "metric": "250_coverage"}]}
    row = sample_row().drop("custom_content_custom_coverage-250x")
    assert qc.build_qc_rows(row, config) == [("250x", "NA")]


def test_empty_value_is_na() -> None:
    """An empty (NaN) MultiQC value gives NA, not 'nan%'."""
    config = {"tsv_rows": [{"label": "250x", "metric": "250_coverage"}]}
    row = sample_row(**{"custom_content_custom_coverage-250x": float("nan")})
    assert qc.build_qc_rows(row, config) == [("250x", "NA")]


def test_empty_insert_size_is_na() -> None:
    """An empty insert size gives NA (int() of NaN raises ValueError)."""
    config = {"tsv_rows": [{"label": "Insert size", "metric": "insert_size"}]}
    row = sample_row(**{"picard_insertsizemetrics-summed_median": float("nan")})
    assert qc.build_qc_rows(row, config) == [("Insert size", "NA")]


def test_only_configured_rows_are_written() -> None:
    """A config without sex check (as for Atlas/CGP) gives no sex check row."""
    config = {"tsv_rows": [{"label": "250x", "metric": "250_coverage"}]}
    assert qc.build_qc_rows(sample_row(), config) == [("250x", "98.7%")]


def test_unknown_metric_raises() -> None:
    """A typo in the config's metric names fails loudly."""
    config = {"tsv_rows": [{"label": "250x", "metric": "250_coverge"}]}
    with pytest.raises(ValueError, match="Unknown metric"):
        qc.build_qc_rows(sample_row(), config)


# get_sex_check

def test_sex_check_falls_back_to_somalier() -> None:
    """Somalier is used when the sex check table is absent."""
    row = pd.Series({"Sample": "S1", "Match_Sexes": True})
    assert qc.get_sex_check(row) == "Somalier used. Sex match: True"


def test_sex_check_missing_is_na() -> None:
    """Neither sex check nor somalier gives NA."""
    assert qc.get_sex_check(pd.Series({"Sample": "S1"})) == "NA"


def test_sex_check_false_is_kept() -> None:
    """A sex mismatch (False) is a real result, not a missing one."""
    assert qc.get_sex_check(sample_row(matched=False)) == "False"


def test_empty_sex_check_is_na() -> None:
    """An empty sex check value gives NA, not 'nan'."""
    assert qc.get_sex_check(sample_row(matched=float("nan"))) == "NA"


def test_empty_somalier_is_na() -> None:
    """An empty somalier value gives NA, not 'Somalier used. Sex match: nan'."""
    row = pd.Series({"Sample": "S1", "Match_Sexes": float("nan")})
    assert qc.get_sex_check(row) == "NA"


# build_depth_rows

def test_depth_rows_single_position() -> None:
    """A one-base region is shown as one 1-based position (v1.1.0 BED sign-off value)."""
    rows = qc.build_depth_rows(
        {"JAK2-V617F": 1891}, {"JAK2-V617F": ("5073769", "5073770")}, DEPTH_CONFIG)
    assert rows == [("JAK2-V617F", "5073770: 1891x")]


def test_depth_rows_range() -> None:
    """A longer region is shown as a 1-based start-end range."""
    rows = qc.build_depth_rows(
        {"JAK2-V617F": 50}, {"JAK2-V617F": ("100", "105")}, DEPTH_CONFIG)
    assert rows == [("JAK2-V617F", "101-105: 50x")]


def test_depth_rows_not_covered_is_na() -> None:
    """No reads over the position gives NA."""
    assert qc.build_depth_rows({}, {}, DEPTH_CONFIG) == [("JAK2-V617F", "NA")]


def test_depth_rows_none_configured() -> None:
    """A config without gene_depths gives no depth rows."""
    assert qc.build_depth_rows({"JAK2-V617F": 1891}, {"JAK2-V617F": ("1", "2")}, {}) == []


# get_min_depth_per_gene

def test_min_depth_per_gene(tmp_path: Path) -> None:
    """The lowest depth over a region is kept, with that region's position."""
    intersect = tmp_path / "S1.intersect.bed"
    intersect.write_text(
        "9\t5073769\t5073770\t1900\t9\t5073769\t5073770\tJAK2\tV617F\n"
        "9\t5073769\t5073770\t1891\t9\t5073769\t5073770\tJAK2\tV617F\n")
    depths, pos = qc.get_min_depth_per_gene(intersect)
    assert depths == {"JAK2-V617F": 1891}
    assert pos == {"JAK2-V617F": ("5073769", "5073770")}


# write_tsv

def test_write_tsv_header_only(tmp_path: Path) -> None:
    """An empty table still writes the header (generate_workbook crashes on 0-byte files)."""
    out = tmp_path / "S1_qc.tsv"
    qc.write_tsv(out, ["Metric", "Value"], [])
    assert out.read_text() == "Metric\tValue\n"


def test_write_tsv_tabs_and_line_endings(tmp_path: Path) -> None:
    """Tabs between fields, \\n line endings, no quoting of values with spaces."""
    out = tmp_path / "S1_qc.tsv"
    qc.write_tsv(out, ["Metric", "Value"], [("Insert size", "182 bp"), ("JAK2-V617F", "5073770: 1891x")])
    assert out.read_text() == "Metric\tValue\nInsert size\t182 bp\nJAK2-V617F\t5073770: 1891x\n"