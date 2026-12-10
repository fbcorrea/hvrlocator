"""Unit tests for the coordinate/coverage logic in process_fasta()."""

import pytest

import hvrlocator
from conftest import EXPECTED_COLUMNS, REGIONS_TSV, read_table


def test_header_and_columns(aligned_fasta, tmp_path):
    line = hvrlocator.process_fasta(str(aligned_fasta), 0.6, "asv_sample")
    header, *rest = line.strip().split("\n")
    assert header.split("\t") == EXPECTED_COLUMNS
    assert len(rest) == 1
    row = dict(zip(EXPECTED_COLUMNS, rest[0].split("\t")))
    assert row["Sample_ID"] == "asv_sample"
    assert row["Primer_Presence"] == "NA"
    assert row["Score_Primer_Presence"] == "NA"


def test_median_positions_and_coverage(aligned_fasta):
    line = hvrlocator.process_fasta(str(aligned_fasta), 0.6, "asv")
    row = dict(zip(EXPECTED_COLUMNS, line.strip().split("\n")[1].split("\t")))
    # medians of the three sequences (starts 480/480/481, ends 811/811/812)
    assert row["Median_Alignment_start"] == "480"
    assert row["Median_Alignment_end"] == "811"
    assert row["Min_Alignment_start"] == "480"
    assert row["Max_Alignment_end"] == "812"
    # V4 is fully covered, all other regions are untouched
    assert row["Cov_V4"] == "1.00"
    for region in (1, 2, 3, 5, 6, 7, 8, 9):
        assert row[f"Cov_V{region}"] == "0.00"
    assert row["Coverage_based_HV_region_start"] == "V4"
    assert row["Coverage_based_HV_region_end"] == "V4"
    assert row["Predicted_HV_region_start"] == "V4"
    assert row["Predicted_HV_region_end"] == "V4"
    assert row["Coverage_HV_region_start"] == "1.00"
    assert row["Warnings"] == ""


def test_include_header_false(aligned_fasta):
    line = hvrlocator.process_fasta(str(aligned_fasta), 0.6, "asv", include_header=False)
    assert line.count("\n") == 1
    assert not line.startswith("Sample_ID")
    assert line.startswith("asv\t")


def test_partial_coverage_falls_back_to_best_region(tmp_path, ecoli_seq):
    """If no region passes the threshold, the best-covered one is reported."""
    length = len(ecoli_seq)
    # cover only the first half of V4 (480-645)
    start, end = 480, 645
    gapped = "-" * start + ecoli_seq[start : end + 1] + "-" * (length - end - 1)
    fasta = tmp_path / "half_v4.fasta"
    fasta.write_text(f">s1\n{gapped}\n>s2\n{gapped}\n")

    line = hvrlocator.process_fasta(str(fasta), 0.9, "half")
    row = dict(zip(EXPECTED_COLUMNS, line.strip().split("\n")[1].split("\t")))
    assert row["Cov_V4"] == "0.50"
    # nothing reaches 0.9, so V4 (the highest coverage) is still reported
    assert row["Coverage_based_HV_region_start"] == "V4"
    assert row["Coverage_based_HV_region_end"] == "V4"
    assert "V4 below threshold of 0.9" in row["Warnings"]


def test_partial_coverage_warning(tmp_path, ecoli_seq):
    """A region covered below the threshold produces a warning entry."""
    length = len(ecoli_seq)
    # cover V4 completely and V5 only partially (up to position 849)
    start, end = 480, 849
    gapped = "-" * start + ecoli_seq[start : end + 1] + "-" * (length - end - 1)
    fasta = tmp_path / "partial.fasta"
    fasta.write_text(f">s1\n{gapped}\n>s2\n{gapped}\n")

    line = hvrlocator.process_fasta(str(fasta), 0.6, "partial")
    row = dict(zip(EXPECTED_COLUMNS, line.strip().split("\n")[1].split("\t")))
    assert row["Cov_V4"] == "1.00"
    assert row["Cov_V5"] == "0.51"
    assert row["Coverage_based_HV_region_start"] == "V4"
    assert row["Coverage_based_HV_region_end"] == "V4"
    # V5 is the only region partially covered, so it is named in the warning
    assert "V5" in row["Warnings"]
    assert "below threshold of 0.6" in row["Warnings"]


def test_too_few_sequences(tmp_path, ecoli_seq):
    fasta = tmp_path / "single.fasta"
    fasta.write_text(f">only\n{ecoli_seq}\n")
    assert hvrlocator.process_fasta(str(fasta), 0.6, "x") == "Error\tInsufficient sequences\n"


def test_no_alignment_positions(tmp_path):
    fasta = tmp_path / "gaps.fasta"
    fasta.write_text(">s1\n" + "-" * 50 + "\n>s2\n" + "-" * 50 + "\n")
    assert hvrlocator.process_fasta(str(fasta), 0.6, "x") == (
        "Error\tNo valid alignment positions found\n"
    )


def test_model_note_does_not_crash(capsys, aligned_fasta):
    """process_fasta warns that a model cannot be used but still succeeds."""
    line = hvrlocator.process_fasta(
        str(aligned_fasta), 0.6, "asv", model_path=str(hvrlocator.__file__)
    )
    assert line.startswith("Sample_ID") or line.count("\n") == 1
    assert "cannot be used with FASTA" in capsys.readouterr().out


def test_regions_are_contiguous():
    """The shipped region table covers consecutive coordinates."""
    region_table = hvrlocator.load_regions(str(REGIONS_TSV))
    assert region_table[0][1] == 0
    for (_, _, end), (_, next_start, _) in zip(region_table, region_table[1:]):
        assert next_start == end + 1


@pytest.mark.parametrize("threshold", [0.0, 0.4, 0.6, 0.9, 1.0])
def test_thresholds_in_range_are_handled(aligned_fasta, threshold):
    line = hvrlocator.process_fasta(str(aligned_fasta), threshold, "asv")
    row = dict(zip(EXPECTED_COLUMNS, line.strip().split("\n")[1].split("\t")))
    assert row["Coverage_based_HV_region_start"].startswith("V")


def test_read_table_helper(tmp_path):
    path = tmp_path / "table.tsv"
    path.write_text("a\tb\n1\t2\n")
    header, rows = read_table(path)
    assert header == ["a", "b"]
    assert rows == [{"a": "1", "b": "2"}]
