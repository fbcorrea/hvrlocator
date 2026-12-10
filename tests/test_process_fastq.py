"""Tests for process_fastq(): the shared single-end/paired-end FASTQ pipeline.

The SRA mode is deliberately not covered here: it downloads from NCBI. Everything
after the download (fastp, merge/convert, MAFFT, HV assignment) is what these
tests exercise, via the same process_fastq() entry point process_sra uses.
"""

import hvrlocator
from conftest import EXPECTED_COLUMNS, RF_MODEL, requires_tools

pytestmark = requires_tools


def _row(line):
    header, *rest = line.strip().split("\n")
    assert header.split("\t") == EXPECTED_COLUMNS
    assert len(rest) == 1
    return dict(zip(EXPECTED_COLUMNS, rest[0].split("\t")))


def test_single_end_plain(fastq_files, reference_fa, tmp_path):
    ok, line = hvrlocator.process_fastq(
        str(fastq_files["single"]), None, "se_sample", str(tmp_path), reference_fa, 0.6, threads=2
    )
    assert ok, line
    row = _row(line)
    assert row["Sample_ID"] == "se_sample"
    assert row["Primer_Presence"] == "NA"
    # reads span V4/V5 completely, so both are covered and V4 is the start
    assert row["Cov_V4"] == "1.00"
    assert row["Cov_V5"] == "1.00"
    assert row["Coverage_based_HV_region_start"] == "V4"
    assert row["Coverage_based_HV_region_end"] == "V5"
    assert "below threshold of 0.6" in row["Warnings"]
    # fastp intermediate products are kept in <output>/<sample>/
    work = tmp_path / "se_sample"
    for name in (
        "se_sample_fastp_1.fastq",
        "se_sample_processed.fasta",
        "se_sample_aligned.fasta",
        "se_sample_fastp.html",
    ):
        assert (work / name).is_file()


def test_single_end_gzip_with_model(fastq_files, reference_fa, tmp_path, model_loadable):
    ok, line = hvrlocator.process_fastq(
        str(fastq_files["single_gz"]),
        None,
        "se_gz",
        str(tmp_path),
        reference_fa,
        0.6,
        model_path=str(RF_MODEL),
        threads=2,
    )
    assert ok, line
    row = _row(line)
    assert row["Primer_Presence"] in {"TRUE", "FALSE"}
    score = float(row["Score_Primer_Presence"])
    assert 0.0 <= score <= 1.0
    assert row["Cov_V4"] == "1.00"


def test_paired_end_with_report_dir(fastq_files, reference_fa, tmp_path):
    report_dir = tmp_path / "reports"
    ok, line = hvrlocator.process_fastq(
        str(fastq_files["forward"]),
        str(fastq_files["reverse"]),
        "pe_sample",
        str(tmp_path),
        reference_fa,
        0.6,
        report_dir=str(report_dir),
        threads=2,
    )
    assert ok, line
    row = _row(line)
    assert row["Sample_ID"] == "pe_sample"
    assert row["Cov_V4"] == "1.00"
    work = tmp_path / "pe_sample"
    assert (work / "pe_sample_merged.fasta").is_file()
    assert (work / "pe_sample_fastp_2.fastq").is_file()
    # fastp reports are redirected to --report-dir
    assert (report_dir / "pe_sample_fastp.html").is_file()
    assert (report_dir / "pe_sample_fastp.json").is_file()
    assert not (work / "pe_sample_fastp.html").exists()


def test_sample_id_is_used_for_output_naming(fastq_files, reference_fa, tmp_path):
    ok, line = hvrlocator.process_fastq(
        str(fastq_files["single"]), None, "custom_id", str(tmp_path), reference_fa, 0.6, threads=2
    )
    assert ok, line
    assert _row(line)["Sample_ID"] == "custom_id"
    assert (tmp_path / "custom_id" / "custom_id_aligned.fasta").is_file()


def test_missing_inputs_are_reported(tmp_path, fastq_files, reference_fa):
    ok, message = hvrlocator.process_fastq(
        str(tmp_path / "absent.fastq"), None, "missing", str(tmp_path), reference_fa, 0.6
    )
    assert ok is False
    assert "FASTQ file not found" in message

    ok, message = hvrlocator.process_fastq(
        str(fastq_files["single"]),
        str(tmp_path / "absent_2.fastq"),
        "missing",
        str(tmp_path),
        reference_fa,
        0.6,
    )
    assert ok is False
    assert "FASTQ file not found" in message


def test_low_read_count_is_skipped(fastq_files, reference_fa, tmp_path):
    """The read-count guard runs before any tool is invoked."""
    ok, message = hvrlocator.process_fastq(
        str(fastq_files["small"]), None, "small", str(tmp_path), reference_fa, 0.6
    )
    assert ok is False
    assert "less than 500 reads" in message


def test_min_reads_can_be_lowered(fastq_files, reference_fa, tmp_path):
    ok, line = hvrlocator.process_fastq(
        str(fastq_files["small"]),
        None,
        "small",
        str(tmp_path),
        reference_fa,
        0.6,
        threads=2,
        min_reads=0,
    )
    assert ok, line
    assert _row(line)["Sample_ID"] == "small"
