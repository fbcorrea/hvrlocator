"""Shared fixtures for the HVRLocator test suite.

Test data is generated from the E. coli reference shipped in the repository, so
the suite needs neither network access nor large binary fixtures. Tests that
need the external tools (fastp, vsearch, mafft) are marked with
``@requires_tools`` and skipped when those are not on PATH.
"""

import gzip
import random
import shutil
import subprocess
import sys
from pathlib import Path

import joblib
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import hvrlocator  # noqa: E402

REFERENCE_FA = REPO_ROOT / "ecoli.fa"
REGIONS_TSV = REPO_ROOT / "ecoli.tsv"
RF_MODEL = REPO_ROOT / "ecoli_rf_model.pkl"
QUERY_FA = REPO_ROOT / "query.fa"

REQUIRED_TOOLS = ("fastp", "vsearch", "mafft")

#: Illumina TruSeq adapter, appended to the synthetic reads so fastp has
#: something to trim.
ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
READ_LENGTH = 500
READ_START_RANGE = (400, 450)
N_READS = 600

EXPECTED_COLUMNS = [
    "Sample_ID", "Primer_Presence", "Score_Primer_Presence",
    "Min_Alignment_start", "Max_Alignment_end",
    "Average_Alignment_start", "Average_Alignment_end",
    "Median_Alignment_start", "Median_Alignment_end",
    "Predicted_HV_region_start", "Predicted_HV_region_end",
    "Coverage_based_HV_region_start", "Coverage_based_HV_region_end",
    "Coverage_HV_region_start", "Coverage_HV_region_end",
    "Warnings",
] + [f"Cov_V{n}" for n in range(1, 10)]


def _missing_tools():
    return [tool for tool in REQUIRED_TOOLS if shutil.which(tool) is None]


requires_tools = pytest.mark.skipif(
    _missing_tools() != [],
    reason=f"external tools not available: {', '.join(_missing_tools())}",
)


@pytest.fixture(scope="session")
def reference_fa():
    """Path to the bundled reference, as passed to the pipeline functions."""
    return str(REFERENCE_FA)


@pytest.fixture(scope="session")
def ecoli_seq():
    """The reference 16S sequence reads are generated from."""
    return str(next(SeqIO.parse(str(REFERENCE_FA), "fasta")).seq).upper()


def make_reads(ecoli_seq, n=N_READS, seed=42, reverse=False):
    """Synthetic amplicon reads spanning the V4/V5 region of the reference."""
    rng = random.Random(seed)
    records = []
    for i in range(n):
        start = rng.randint(*READ_START_RANGE)
        seq = ecoli_seq[start:start + READ_LENGTH] + ADAPTER
        if reverse:
            seq = str(Seq(seq).reverse_complement())
        records.append(SeqRecord(
            Seq(seq),
            id=f"read{i}",
            description="",
            letter_annotations={"phred_quality": [rng.randint(28, 40)] * len(seq)},
        ))
    return records


@pytest.fixture(scope="session")
def fastq_files(tmp_path_factory, ecoli_seq):
    """Single-end, gzipped single-end, paired-end and low-coverage FASTQ files."""
    directory = tmp_path_factory.mktemp("fastq")

    single = directory / "sample_se.fastq"
    SeqIO.write(make_reads(ecoli_seq), str(single), "fastq")

    single_gz = directory / "sample_se.fastq.gz"
    with gzip.open(single_gz, "wt") as handle:
        SeqIO.write(make_reads(ecoli_seq, seed=7), handle, "fastq")

    forward = directory / "sample_pe_1.fastq"
    reverse = directory / "sample_pe_2.fastq"
    SeqIO.write(make_reads(ecoli_seq), str(forward), "fastq")
    SeqIO.write(make_reads(ecoli_seq, reverse=True), str(reverse), "fastq")

    small = directory / "small.fastq"
    SeqIO.write(make_reads(ecoli_seq, n=40), str(small), "fastq")

    return {
        "single": single,
        "single_gz": single_gz,
        "forward": forward,
        "reverse": reverse,
        "small": small,
    }


@pytest.fixture(scope="session")
def aligned_fasta(tmp_path_factory, ecoli_seq):
    """Three sequences in reference coordinates, together spanning V4 exactly.

    The two identical sequences plus one shifted copy make the median start/end
    land exactly on the V4 boundaries (480/811), so coverage assertions are
    deterministic.
    """
    length = len(ecoli_seq)
    v4_start, v4_end = 480, 811
    records = []
    for index, shift in enumerate((0, 0, 1)):
        start, end = v4_start + shift, v4_end + shift
        gapped = "-" * start + ecoli_seq[start:end + 1] + "-" * (length - end - 1)
        records.append(SeqRecord(Seq(gapped), id=f"asv{index + 1}", description=""))

    path = tmp_path_factory.mktemp("fasta") / "asvs.fasta"
    SeqIO.write(records, str(path), "fasta")
    return path


@pytest.fixture(scope="session")
def model_loadable():
    """Skip model-dependent tests when the pickled model is unreadable.

    ``ecoli_rf_model.pkl`` was pickled with scikit-learn 1.1.3; newer releases may
    refuse to unpickle it, in which case hvrlocator falls back to ``NA``.
    """
    try:
        joblib.load(str(RF_MODEL))
    except Exception as exc:  # pragma: no cover - depends on installed sklearn
        pytest.skip(f"ecoli_rf_model.pkl cannot be loaded by this scikit-learn: {exc}")


@pytest.fixture(scope="session")
def run_cli():
    """Invoke ``hvrlocator.py`` in a subprocess and return the CompletedProcess."""
    def _run(*args, cwd=None, timeout=900):
        return subprocess.run(
            [sys.executable, str(REPO_ROOT / "hvrlocator.py"), *[str(arg) for arg in args]],
            capture_output=True,
            text=True,
            cwd=cwd,
            timeout=timeout,
        )

    return _run


def read_table(path):
    """Parse a hvrlocator TSV into a list of dicts."""
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in handle if line.strip()]
    return header, rows
