"""Tests for the region table (``ecoli.tsv``) and the ``--regions`` option.

The HV regions are no longer hard-coded: ``ecoli.tsv`` names them and gives
their boundaries in reference coordinates, and ``load_regions()`` parses it.
These tests pin the shipped numbers, exercise the parser and check that a
custom table reaches the output through the ``fasta`` mode (which needs no
external tools).
"""

import os

import pytest

import hvrlocator
from conftest import REFERENCE_FA, EXPECTED_COLUMNS, REGIONS_TSV, read_table

#: The boundaries HVRLocator has always used, in reference coordinates.
SHIPPED_REGIONS = [
    ("V1", 0, 96),
    ("V2", 97, 299),
    ("V3", 300, 479),
    ("V4", 480, 811),
    ("V5", 812, 885),
    ("V6", 886, 1065),
    ("V7", 1066, 1180),
    ("V8", 1181, 1372),
    ("V9", 1373, 1600),
]

CUSTOM_TABLE = "region\tstart\tend\nleft\t480\t645\nright\t646\t811\n"


def write_table(path, text):
    path.write_text(text)
    return str(path)


# --------------------------------------------------------------------------
# The shipped table
# --------------------------------------------------------------------------

def test_shipped_table_is_found_next_to_the_module():
    assert hvrlocator.DEFAULT_REGIONS_PATH is not None
    assert os.path.samefile(hvrlocator.DEFAULT_REGIONS_PATH, REGIONS_TSV)


def test_shipped_table_has_the_historical_boundaries():
    assert hvrlocator.regions == SHIPPED_REGIONS
    assert hvrlocator.load_regions(str(REGIONS_TSV)) == SHIPPED_REGIONS


def test_shipped_region_names_drive_the_coverage_columns():
    assert EXPECTED_COLUMNS[-9:] == [f"Cov_{name}" for name, _, _ in SHIPPED_REGIONS]


def test_regions_do_not_overlap():
    for (_, _, end), (_, next_start, _) in zip(SHIPPED_REGIONS, SHIPPED_REGIONS[1:]):
        assert next_start > end


# --------------------------------------------------------------------------
# Parsing
# --------------------------------------------------------------------------

def test_comments_and_blank_lines_are_ignored(tmp_path):
    path = write_table(
        tmp_path / "regions.tsv",
        "# a comment\n\nregion\tstart\tend\n\nV1\t0\t10\n# another one\nV2\t11\t20\n",
    )
    assert hvrlocator.load_regions(path) == [("V1", 0, 10), ("V2", 11, 20)]


def test_column_order_and_extra_columns_are_allowed(tmp_path):
    path = write_table(
        tmp_path / "regions.tsv",
        "note\tstart\tRegion\tend\nx\t0\tV1\t10\n",
    )
    assert hvrlocator.load_regions(path) == [("V1", 0, 10)]


def test_header_may_use_different_case(tmp_path):
    path = write_table(tmp_path / "regions.tsv", "Region\tSTART\tEnd\nV1\t0\t10\n")
    assert hvrlocator.load_regions(path) == [("V1", 0, 10)]


@pytest.mark.parametrize(
    "text, message",
    [
        ("start\tend\n0\t10\n", "missing the column"),
        ("region\tstart\tend\nV1\t0\n", "expected a region name"),
        ("region\tstart\tend\nV1\tzero\t10\n", "expected a region name"),
        ("region\tstart\tend\nV1\t-5\t10\n", "invalid interval"),
        ("region\tstart\tend\nV1\t10\t5\n", "invalid interval"),
        ("region\tstart\tend\n\t0\t10\n", "empty region name"),
        ("region\tstart\tend\nV1\t0\t10\nV1\t11\t20\n", "duplicate region name"),
        ("region\tstart\tend\n", "no regions defined"),
        ("# only comments\n\n", "no regions defined"),
    ],
)
def test_invalid_tables_are_rejected(tmp_path, text, message):
    path = write_table(tmp_path / "regions.tsv", text)
    with pytest.raises(ValueError, match=message):
        hvrlocator.load_regions(path)


def test_missing_file_raises_oserror(tmp_path):
    with pytest.raises(OSError):
        hvrlocator.load_regions(str(tmp_path / "nope.tsv"))


# --------------------------------------------------------------------------
# A custom table reaches the output
# --------------------------------------------------------------------------

def test_custom_table_drives_the_output_columns(aligned_fasta, tmp_path):
    """The aligned fixture spans 480-811, split into 'left' and 'right' here."""
    path = write_table(tmp_path / "custom.tsv", CUSTOM_TABLE)
    region_table = hvrlocator.load_regions(path)

    line = hvrlocator.process_fasta(
        str(aligned_fasta), 0.6, "asv", region_table=region_table
    )
    header, *rest = line.strip().split("\n")
    assert header.split("\t")[-2:] == ["Cov_left", "Cov_right"]

    row = dict(zip(header.split("\t"), rest[0].split("\t")))
    assert row["Cov_left"] == "1.00"
    assert row["Cov_right"] == "1.00"
    assert row["Predicted_HV_region_start"] == "left"
    assert row["Predicted_HV_region_end"] == "right"
    assert row["Coverage_based_HV_region_start"] == "left"
    assert row["Coverage_based_HV_region_end"] == "right"
    assert row["Warnings"] == ""


def test_custom_table_with_uncovered_region(aligned_fasta, tmp_path):
    """Regions outside the aligned span are reported but not covered."""
    path = write_table(
        tmp_path / "custom.tsv",
        "region\tstart\tend\nleft\t0\t479\nv4\t480\t811\nright\t812\t1540\n",
    )
    line = hvrlocator.process_fasta(
        str(aligned_fasta), 0.6, "asv", region_table=hvrlocator.load_regions(path)
    )
    header, *rest = line.strip().split("\n")
    row = dict(zip(header.split("\t"), rest[0].split("\t")))
    assert row["Cov_left"] == "0.00"
    assert row["Cov_v4"] == "1.00"
    assert row["Cov_right"] == "0.00"
    assert row["Coverage_based_HV_region_start"] == "v4"


# --------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------

def test_cli_fasta_with_custom_regions(run_cli, aligned_fasta, tmp_path):
    table = write_table(tmp_path / "custom.tsv", CUSTOM_TABLE)
    out = tmp_path / "out"
    result = run_cli("fasta", "-f", aligned_fasta, "-o", out, "--regions", table)
    assert result.returncode == 0, result.stderr

    header, rows = read_table(out / "hvrlocator_output.txt")
    assert header[-2:] == ["Cov_left", "Cov_right"]
    assert rows[0]["Coverage_based_HV_region_start"] == "left"


def test_cli_fasta_without_regions_uses_the_shipped_table(run_cli, aligned_fasta, tmp_path):
    out = tmp_path / "out"
    result = run_cli("fasta", "-f", aligned_fasta, "-o", out)
    assert result.returncode == 0, result.stderr

    header, rows = read_table(out / "hvrlocator_output.txt")
    assert header == EXPECTED_COLUMNS
    assert rows[0]["Cov_V4"] == "1.00"


@pytest.mark.parametrize("flag", ["-e", "--ecoli", "--reference"])
def test_cli_accepts_all_reference_spellings(run_cli, aligned_fasta, flag, tmp_path):
    out = tmp_path / "out"
    result = run_cli("fasta", "-f", aligned_fasta, "-o", out, flag, REFERENCE_FA)
    assert result.returncode == 0, result.stderr
    assert "Output saved" in result.stdout


def test_cli_rejects_a_missing_region_table(run_cli, aligned_fasta, tmp_path):
    out = tmp_path / "out"
    result = run_cli("fasta", "-f", aligned_fasta, "-o", out, "--regions", tmp_path / "nope.tsv")
    assert result.returncode == 2
    assert "nope.tsv" in result.stderr


def test_cli_rejects_an_invalid_region_table(run_cli, aligned_fasta, tmp_path):
    table = write_table(tmp_path / "broken.tsv", "region\tstart\tend\nV1\tx\t10\n")
    out = tmp_path / "out"
    result = run_cli("fasta", "-f", aligned_fasta, "-o", out, "--regions", table)
    assert result.returncode == 2
    assert "broken.tsv:2" in result.stderr
