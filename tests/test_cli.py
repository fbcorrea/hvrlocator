"""End-to-end tests of the command line interface.

Covers the ``fastq``, ``fasta`` and ``table`` modes. The ``sra`` mode is not
tested because it downloads data from NCBI.
"""

import pytest

from conftest import EXPECTED_COLUMNS, QUERY_FA, RF_MODEL, read_table, requires_tools


@requires_tools
def test_fastq_single_end(run_cli, fastq_files, tmp_path):
    out = tmp_path / "out"
    result = run_cli("fastq", "-1", fastq_files["single"], "-o", out, "--threads", 2)
    assert result.returncode == 0, result.stderr
    output = out / "sample_se_hvrlocator_output.txt"
    assert output.is_file()
    assert f"Output saved: {output}" in result.stdout
    header, rows = read_table(output)
    assert header == EXPECTED_COLUMNS
    assert len(rows) == 1
    assert rows[0]["Sample_ID"] == "sample_se"
    assert rows[0]["Cov_V4"] == "1.00"


@requires_tools
def test_fastq_paired_end_with_model_and_sample_id(run_cli, fastq_files, tmp_path, model_loadable):
    out = tmp_path / "out"
    result = run_cli(
        "fastq", "-1", fastq_files["forward"], "-2", fastq_files["reverse"],
        "-o", out, "-s", "my_sample", "-m", RF_MODEL, "--threads", 2,
    )
    assert result.returncode == 0, result.stderr
    output = out / "my_sample_hvrlocator_output.txt"
    header, rows = read_table(output)
    assert header == EXPECTED_COLUMNS
    assert rows[0]["Sample_ID"] == "my_sample"
    assert rows[0]["Primer_Presence"] in {"TRUE", "FALSE"}
    assert (out / "my_sample" / "my_sample_merged.fasta").is_file()


def test_fastq_missing_input_exits_with_usage(run_cli, tmp_path):
    result = run_cli("fastq", "-1", tmp_path / "nope.fastq", "-o", tmp_path / "out")
    assert result.returncode == 2
    assert "FASTQ file not found" in result.stderr


def test_fastq_missing_mate_exits_with_usage(run_cli, fastq_files, tmp_path):
    result = run_cli(
        "fastq", "-1", fastq_files["single"], "-2", tmp_path / "nope_2.fastq",
        "-o", tmp_path / "out",
    )
    assert result.returncode == 2
    assert "FASTQ file not found" in result.stderr


def test_fastq_low_read_count_exits_nonzero(run_cli, fastq_files, tmp_path):
    result = run_cli("fastq", "-1", fastq_files["small"], "-o", tmp_path / "out")
    assert result.returncode == 1
    assert "less than 500 reads" in result.stdout
    assert not (tmp_path / "out" / "small_hvrlocator_output.txt").exists()


def test_fastq_rejects_invalid_threshold(run_cli, fastq_files, tmp_path):
    result = run_cli(
        "fastq", "-1", fastq_files["single"], "-o", tmp_path / "out", "-t", "1.5"
    )
    assert result.returncode == 2
    assert "Threshold must be between 0 and 1" in result.stderr


def test_fasta_mode(run_cli, aligned_fasta, tmp_path):
    out = tmp_path / "out"
    result = run_cli("fasta", "-f", aligned_fasta, "-o", out)
    assert result.returncode == 0, result.stderr
    output = out / "hvrlocator_output.txt"
    header, rows = read_table(output)
    assert header == EXPECTED_COLUMNS
    assert len(rows) == 1
    assert rows[0]["Sample_ID"] == "asvs"
    assert rows[0]["Cov_V4"] == "1.00"
    assert rows[0]["Coverage_based_HV_region_start"] == "V4"


def test_fasta_mode_with_shipped_query_fasta(run_cli, tmp_path):
    """The ASV FASTA file documented in the README is accepted."""
    out = tmp_path / "out"
    result = run_cli("fasta", "-f", QUERY_FA, "-o", out)
    assert result.returncode == 0, result.stderr
    header, rows = read_table(out / "hvrlocator_output.txt")
    assert header == EXPECTED_COLUMNS
    assert len(rows) == 1


def test_fasta_threshold_flag(run_cli, aligned_fasta, tmp_path):
    out = tmp_path / "out"
    result = run_cli("fasta", "-f", aligned_fasta, "-o", out, "-t", "0.9")
    assert result.returncode == 0, result.stderr
    _, rows = read_table(out / "hvrlocator_output.txt")
    assert rows[0]["Coverage_based_HV_region_start"] == "V4"


def test_table_mode_roundtrip(run_cli, aligned_fasta, tmp_path):
    """`table` re-emits an existing result table unchanged."""
    source_dir = tmp_path / "source"
    assert run_cli("fasta", "-f", aligned_fasta, "-o", source_dir).returncode == 0
    source = source_dir / "hvrlocator_output.txt"

    out = tmp_path / "out"
    result = run_cli("table", "-i", source, "-o", out)
    assert result.returncode == 0, result.stderr
    recalced = out / "hvrlocator_recalculated_output.txt"
    assert recalced.is_file()
    assert recalced.read_text() == source.read_text()


def test_table_mode_missing_input(run_cli, tmp_path):
    result = run_cli("table", "-i", tmp_path / "absent.tsv", "-o", tmp_path / "out")
    assert result.returncode == 1
    assert "not found" in result.stdout


@pytest.mark.parametrize("subcommand", ["sra", "fastq", "fasta", "table"])
def test_help_is_available(run_cli, subcommand):
    result = run_cli(subcommand, "--help")
    assert result.returncode == 0
    assert "usage:" in result.stdout
