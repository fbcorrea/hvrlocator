import argparse
import csv
import functools
import gzip
import os
import statistics
import subprocess
import sys
import time

import numpy as np
from Bio import SeqIO

# Names of the data files distributed with HVRLocator and the columns the
# region table needs
REGION_TABLE = "ecoli.tsv"
REFERENCE_FILE = "ecoli.fa"
MODEL_FILE = "ecoli_rf_model.npz"
REGION_COLUMNS = ("region", "start", "end")

# Version of the npz model format; see tools/export_model.py for the layout
MODEL_FORMAT_VERSION = 1
MODEL_KEYS = (
    "format_version",
    "n_features",
    "feature_columns",
    "classes",
    "tree_offsets",
    "left",
    "right",
    "feature",
    "threshold",
    "proba",
)


def data_file_path(name):
    """Locate a data file shipped with HVRLocator.

    Looks next to this module first (source checkout, `pip install -e`), then in
    the shared data directory of the active environment, which is where conda
    installs it. Returns None when the file cannot be found.
    """
    candidates = [
        os.path.join(os.path.dirname(os.path.abspath(__file__)), name),
        os.path.join(sys.prefix, "share", "hvrlocator", name),
    ]
    for candidate in candidates:
        if os.path.exists(candidate):
            return candidate
    return None


def load_regions(path):
    """Read a region table and return a list of (name, start, end) tuples.

    The file is tab separated with a header line naming the columns `region`,
    `start` and `end`; blank lines and lines starting with '#' are ignored.
    Positions are 0-based and inclusive in the coordinate system of the
    reference, i.e. one alignment column per reference position as produced by
    `mafft --keeplength --addfragments`. Raises ValueError on invalid content.
    """
    rows = []
    index = None
    with open(path) as handle:
        for lineno, line in enumerate(handle, 1):
            line = line.rstrip()
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = [f.strip() for f in line.split("\t")]
            if index is None:
                header = [f.lower() for f in fields]
                missing = [c for c in REGION_COLUMNS if c not in header]
                if missing:
                    raise ValueError(
                        f"{path}: header is missing the column(s) {', '.join(missing)}; "
                        f"expected the tab separated columns {' '.join(REGION_COLUMNS)}"
                    )
                index = {c: header.index(c) for c in REGION_COLUMNS}
                continue
            try:
                name = fields[index["region"]]
                start = int(fields[index["start"]])
                end = int(fields[index["end"]])
            except (IndexError, ValueError) as exc:
                raise ValueError(
                    f"{path}:{lineno}: expected a region name, an integer start and an integer end"
                ) from exc
            if not name:
                raise ValueError(f"{path}:{lineno}: empty region name")
            if start < 0 or end < start:
                raise ValueError(f"{path}:{lineno}: invalid interval {start}-{end}")
            rows.append((name, start, end))
    if not rows:
        raise ValueError(f"{path}: no regions defined")
    names = [n for n, _, _ in rows]
    duplicates = sorted({n for n in names if names.count(n) > 1})
    if duplicates:
        raise ValueError(f"{path}: duplicate region name(s): {', '.join(duplicates)}")
    return rows


# Random Forest model shipped with HVRLocator, used for primer prediction when
# neither --model nor --no-model was given.
DEFAULT_MODEL_PATH = data_file_path(MODEL_FILE)


@functools.lru_cache(maxsize=8)
def load_rf_model(path):
    """Load a Random Forest model for primer prediction.

    `ecoli_rf_model.npz` holds the trees as plain numpy arrays, so reading it needs
    nothing but numpy and the file cannot depend on (or break with) scikit-learn.
    `tools/export_model.py` describes the format.

    Raises ValueError if the file is not a model this version can read.
    """
    if os.path.splitext(path)[1].lower() != ".npz":
        raise ValueError(
            f"{os.path.basename(path)} is not a model: expected the .npz format HVRLocator ships"
        )

    with np.load(path, allow_pickle=False) as data:
        model = {key: data[key] for key in data.files}
    missing = [key for key in MODEL_KEYS if key not in model]
    if missing:
        raise ValueError(
            f"{os.path.basename(path)} is not an HVRLocator model, it lacks {', '.join(missing)}"
        )
    version = int(model["format_version"])
    if version != MODEL_FORMAT_VERSION:
        raise ValueError(
            f"{os.path.basename(path)} uses model format version {version}, "
            f"this HVRLocator reads version {MODEL_FORMAT_VERSION}"
        )
    columns = [str(c) for c in model["feature_columns"]]
    if columns != list(FEATURE_COLUMNS):
        raise ValueError(
            f"{os.path.basename(path)} was trained on other features: {', '.join(columns)}"
        )
    return model


def predict_rf_proba(model, features):
    """Return the predicted probability of the positive class for one sample.

    The forest is evaluated by walking the flat node arrays: plain indexing, no
    scikit-learn, and no way for a malformed file to do more than raise.
    """
    x = np.asarray(features, dtype=np.float64)
    if x.size != int(model["n_features"]):
        raise ValueError(f"expected {int(model['n_features'])} features, got {x.size}")
    left, right = model["left"], model["right"]
    feature, threshold, proba = model["feature"], model["threshold"], model["proba"]
    total = 0.0
    offsets = model["tree_offsets"]
    for base in offsets[:-1]:
        node = int(base)
        while left[node] != -1:
            node = int(left[node]) if x[feature[node]] <= threshold[node] else int(right[node])
        total += proba[node]
    return total / (len(offsets) - 1)


def resolve_model_path(model=None, no_model=False, use_default=True):
    """Decide which Random Forest model to use for primer prediction.

    Returns the path of the model to use, or None when primer presence should
    not be predicted: --no-model was given, no model was given and the mode
    cannot use one (`use_default=False`, i.e. fasta input), or the model cannot
    be loaded. Whichever model is chosen is loaded once here, so that a broken
    file is reported once instead of once per sample.
    """
    if no_model:
        print("Primer prediction disabled (--no-model).")
        return None
    if model:
        try:
            load_rf_model(model)
        except Exception as e:
            print(
                f"Warning: primer prediction disabled, {os.path.basename(model)} cannot be loaded: {e}"
            )
            return None
        return model
    if not use_default:
        return None
    if not DEFAULT_MODEL_PATH:
        print(
            f"Warning: primer prediction disabled, the model shipped with HVRLocator ({MODEL_FILE}) was not found."
        )
        return None
    try:
        load_rf_model(DEFAULT_MODEL_PATH)
    except Exception as e:
        print(f"Warning: primer prediction disabled, {MODEL_FILE} cannot be loaded: {e}")
        print("         Pass --no-model to silence this warning, or reinstall HVRLocator.")
        return None
    return DEFAULT_MODEL_PATH


# Region table shipped with HVRLocator, used whenever no --regions was given.
# The eagerly loaded `regions` list is kept for backwards compatibility.
DEFAULT_REGIONS_PATH = data_file_path(REGION_TABLE)
try:
    regions = load_regions(DEFAULT_REGIONS_PATH) if DEFAULT_REGIONS_PATH else []
except ValueError:
    regions = []

# Feature order of the primer model: statistics per quality group, and the
# order in which predict_primer_presence() builds the feature vector.
FEATURE_STATS = ("count", "mean", "median", "std", "min", "max", "25th", "75th")
FEATURE_COLUMNS = [f"{group}_{stat}" for group in ("1_5", "6_10") for stat in FEATURE_STATS]

# Minimum number of input reads required to process a sample
MIN_READS = 500


def get_stats(vals, prefix):
    if len(vals) == 0:
        return {
            f"{prefix}_{key}": np.nan
            for key in ["count", "mean", "median", "std", "min", "max", "25th", "75th"]
        }
    return {
        f"{prefix}_count": len(vals),
        f"{prefix}_mean": np.mean(vals),
        f"{prefix}_median": np.median(vals),
        f"{prefix}_std": np.std(vals),
        f"{prefix}_min": np.min(vals),
        f"{prefix}_max": np.max(vals),
        f"{prefix}_25th": np.percentile(vals, 25),
        f"{prefix}_75th": np.percentile(vals, 75),
    }


def run_command(command, working_directory=None):
    print(f"Executing command: {command}")
    try:
        process = subprocess.Popen(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            shell=True,
            cwd=working_directory,
        )
        stdout, stderr = process.communicate()
        if process.returncode != 0:
            print(f"Error executing command. Return code: {process.returncode}")
            print(f"Error message: {stderr.decode('utf-8')}")
            return False
        print("Command executed successfully.")
        return True
    except Exception as e:
        print(f"Exception occurred: {str(e)}")
        return False


def run_command_with_retry(command, working_directory=None, max_retries=3):
    error = "Unknown error"
    for attempt in range(max_retries):
        print(f"Attempt {attempt + 1} of {max_retries}: Executing command: {command}")
        try:
            process = subprocess.Popen(
                command,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                shell=True,
                cwd=working_directory,
            )
            stdout, stderr = process.communicate()
            if process.returncode == 0:
                print("Command executed successfully.")
                return True, None
            error = stderr.decode("utf-8")
            print(f"Error executing command. Return code: {process.returncode}")
            print(f"Error message: {error}")
        except Exception as e:
            error = str(e)
            print(f"Exception occurred: {error}")

        if attempt < max_retries - 1:
            print("Retrying in 3 seconds...")
            time.sleep(3)

    return False, error


def count_fastq_reads(fastq_path):
    opener = gzip.open if fastq_path.endswith(".gz") else open
    with opener(fastq_path, "rt") as fh:
        return sum(1 for _ in fh) // 4


def fastq_to_fasta(input_fastq, output_fasta):
    with open(output_fasta, "w") as out:
        for rec in SeqIO.parse(input_fastq, "fastq"):
            out.write(f">{rec.id}\n{rec.seq}\n")


def predict_primer_presence(fastq_path, model_path):
    """Predict primer presence from the first bases of fastp-processed reads.

    Returns a (primer_flag, primer_score) tuple; ('NA', 'NA') if unavailable.
    """
    try:
        rf_model = load_rf_model(model_path)
        s1, s2 = [], []
        with open(fastq_path) as fh:
            for rec in SeqIO.parse(fh, "fastq"):
                q = rec.letter_annotations["phred_quality"]
                if len(q) >= 10:
                    s1.extend(q[:5])
                    s2.extend(q[5:10])
        a1, a2 = np.array(s1), np.array(s2)
        m1 = get_stats(a1, prefix="1_5")
        m2 = get_stats(a2, prefix="6_10")
        feat = [m1[c] for c in FEATURE_COLUMNS[:8]] + [m2[c] for c in FEATURE_COLUMNS[8:]]
        proba = predict_rf_proba(rf_model, feat)
        return ("TRUE" if proba > 0.5 else "FALSE"), f"{proba:.3f}"
    except Exception as e:
        print(f"Model error: {e}")
        return "NA", "NA"


def process_fastq(
    fastq1,
    fastq2,
    sample_id,
    output_dir,
    reference_fa,
    threshold,
    model_path=None,
    include_header=True,
    report_dir=None,
    threads=16,
    min_reads=MIN_READS,
    region_table=None,
):
    """Process a single-end (fastq2=None) or paired-end FASTQ sample.

    Reads are quality-filtered with fastp, merged (paired-end) or converted to
    FASTA (single-end), aligned to the reference with MAFFT and finally
    summarised by process_fasta. Intermediate files are kept in
    <output_dir>/<sample_id>/. Returns (success, output_line_or_error).
    """
    print(f"Processing FASTQ data for sample: {sample_id}")
    working_directory = os.path.join(output_dir, sample_id)
    os.makedirs(working_directory, exist_ok=True)

    fastp1 = os.path.join(working_directory, f"{sample_id}_fastp_1.fastq")
    fastp2 = os.path.join(working_directory, f"{sample_id}_fastp_2.fastq")
    merged = os.path.join(working_directory, f"{sample_id}_merged.fasta")
    processed = os.path.join(working_directory, f"{sample_id}_processed.fasta")
    aligned = os.path.join(working_directory, f"{sample_id}_aligned.fasta")

    if report_dir:
        os.makedirs(report_dir, exist_ok=True)
        fastp_html = os.path.join(report_dir, f"{sample_id}_fastp.html")
        fastp_json = os.path.join(report_dir, f"{sample_id}_fastp.json")
    else:
        fastp_html = os.path.join(working_directory, f"{sample_id}_fastp.html")
        fastp_json = os.path.join(working_directory, f"{sample_id}_fastp.json")

    if not fastq1 or not os.path.exists(fastq1):
        return False, f"FASTQ file not found: {fastq1}"
    paired = bool(fastq2)
    if paired and not os.path.exists(fastq2):
        return False, f"FASTQ file not found: {fastq2}"
    if not paired:
        print(f"No reverse reads given, running {sample_id} in single-end mode.")

    read_count = count_fastq_reads(fastq1)
    if read_count < min_reads:
        return False, f"Sample {sample_id} has less than {min_reads} reads. Skipped."

    if paired:
        cmd = (
            f"fastp --in1 {fastq1} --in2 {fastq2} "
            f"--out1 {fastp1} --out2 {fastp2} "
            f"--detect_adapter_for_pe --html {fastp_html} --json {fastp_json}"
        )
    else:
        cmd = f"fastp --in1 {fastq1} --out1 {fastp1} --html {fastp_html} --json {fastp_json}"
    if not run_command(cmd):
        return False, f"Error in fastp for {sample_id}"

    primer_flag = "NA"
    primer_score = "NA"
    if model_path and os.path.exists(model_path):
        primer_flag, primer_score = predict_primer_presence(fastp1, model_path)

    if paired:
        cmd = f"vsearch --fastq_mergepairs {fastp1} --reverse {fastp2} --fastaout {merged}"
        if not run_command(cmd):
            return False, f"Error in vsearch for {sample_id}"
        seq_input = merged
    else:
        try:
            fastq_to_fasta(fastp1, processed)
        except Exception as e:
            return False, f"Error converting FASTQ to FASTA for {sample_id}: {e}"
        seq_input = processed

    cmd = (
        f"mafft --thread {threads} --6merpair --nuc --keeplength "
        f"--addfragments {seq_input} {reference_fa} > {aligned}"
    )
    if not run_command(cmd):
        return False, f"Error in alignment for {sample_id}"

    output_line = process_fasta(
        aligned,
        threshold,
        sample_id,
        include_header,
        primer_flag=primer_flag,
        primer_score=primer_score,
        region_table=region_table,
    )
    return True, output_line


def process_sra(
    input_id,
    output_dir,
    reference_fa,
    threshold,
    model_path=None,
    include_header=True,
    report_dir=None,
    threads=16,
    max_reads=1000,
    min_reads=MIN_READS,
    region_table=None,
):
    """Download an SRA run and hand the FASTQ files to process_fastq."""
    print(f"Processing SRA data for ID: {input_id}")
    working_directory = os.path.join(output_dir, input_id)
    os.makedirs(working_directory, exist_ok=True)

    cmd = f"fastq-dump --skip-technical --split-files -X {max_reads} {input_id}"
    success, err = run_command_with_retry(cmd, working_directory)
    if not success:
        return False, f"Error in fastq-dump: {err}"

    fastq1 = os.path.join(working_directory, f"{input_id}_1.fastq")
    fastq2 = os.path.join(working_directory, f"{input_id}_2.fastq")
    single = os.path.join(working_directory, f"{input_id}.fastq")

    if os.path.exists(fastq1) and os.path.exists(fastq2):
        return process_fastq(
            fastq1,
            fastq2,
            input_id,
            output_dir,
            reference_fa,
            threshold,
            model_path=model_path,
            include_header=include_header,
            report_dir=report_dir,
            threads=threads,
            min_reads=min_reads,
            region_table=region_table,
        )
    if os.path.exists(fastq1):
        return process_fastq(
            fastq1,
            None,
            input_id,
            output_dir,
            reference_fa,
            threshold,
            model_path=model_path,
            include_header=include_header,
            report_dir=report_dir,
            threads=threads,
            min_reads=min_reads,
            region_table=region_table,
        )
    if os.path.exists(fastq2):
        return process_fastq(
            fastq2,
            None,
            input_id,
            output_dir,
            reference_fa,
            threshold,
            model_path=model_path,
            include_header=include_header,
            report_dir=report_dir,
            threads=threads,
            min_reads=min_reads,
            region_table=region_table,
        )
    if os.path.exists(single):
        return process_fastq(
            single,
            None,
            input_id,
            output_dir,
            reference_fa,
            threshold,
            model_path=model_path,
            include_header=include_header,
            report_dir=report_dir,
            threads=threads,
            min_reads=min_reads,
            region_table=region_table,
        )

    files = sorted(
        f
        for f in os.listdir(working_directory)
        if f.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz"))
    )
    if not files:
        return False, f"No FASTQ files found for {input_id}"
    paths = [os.path.join(working_directory, f) for f in files]
    if len(paths) > 1:
        print(
            f"Warning: no '{input_id}_1.fastq'/'{input_id}_2.fastq' pair found; pairing the first two FASTQ files: {files[0]}, {files[1]}"
        )
    return process_fastq(
        paths[0],
        paths[1] if len(paths) > 1 else None,
        input_id,
        output_dir,
        reference_fa,
        threshold,
        model_path=model_path,
        include_header=include_header,
        report_dir=report_dir,
        threads=threads,
        min_reads=min_reads,
        region_table=region_table,
    )


def process_fasta(
    input_fasta,
    threshold,
    sample_id,
    include_header=True,
    primer_flag="NA",
    primer_score="NA",
    model_path=None,
    region_table=None,
):
    region_table = regions if region_table is None else region_table
    if not region_table:
        return "Error\tNo region table available\n"
    seqs = list(SeqIO.parse(input_fasta, "fasta"))
    if len(seqs) < 2:
        return "Error\tInsufficient sequences\n"

    # Handle model for primer detection
    if model_path and os.path.exists(model_path):
        print(f"Note: Model provided ({model_path}) but cannot be used with FASTA files.")
        print("Primer detection requires quality scores which are only available in FASTQ files.")
        print("Primer presence will be set to 'NA' for FASTA input.")

    starts, ends = [], []
    for rec in seqs:
        s = str(rec.seq)
        start = next((i for i, c in enumerate(s) if c != "-"), None)
        last = next((i for i, c in enumerate(reversed(s)) if c != "-"), None)
        end = len(s) - last - 1 if last is not None else None
        if start is not None and end is not None:
            starts.append(start)
            ends.append(end)

    if not starts or not ends:
        return "Error\tNo valid alignment positions found\n"

    med_s = int(statistics.median(starts))
    med_e = int(statistics.median(ends))
    avg_s = round(statistics.mean(starts))
    avg_e = round(statistics.mean(ends))
    min_s = min(starts)
    max_e = max(ends)

    region_names = [name for name, _, _ in region_table]
    covs = {}
    for name, r0, r1 in region_table:
        length = r1 - r0 + 1
        overlap = max(0, min(med_e, r1) - max(med_s, r0) + 1)
        covs[name] = overlap / length

    covered = [n for n in region_names if covs[n] >= threshold]
    if covered:
        hv_s, hv_e = covered[0], covered[-1]
    else:
        best = max(region_names, key=lambda n: covs[n])
        hv_s = hv_e = best

    below = [n for n in region_names if 0 < covs[n] < threshold]
    if below:
        if len(below) == 1:
            warn = f"{below[0]} below threshold of {threshold}"
        elif len(below) == 2:
            warn = f"{below[0]} and {below[1]} below threshold of {threshold}"
        else:
            lst = ", ".join(below[:-1])
            warn = f"{lst}, and {below[-1]} below threshold of {threshold}"
    else:
        warn = ""

    ps = next((n for n, r0, r1 in region_table if r0 <= med_s <= r1), None)
    pe = next((n for n, r0, r1 in region_table if r0 <= med_e <= r1), None)
    ps = ps or ""
    pe = pe or ""
    cov_ps = covs.get(ps, 0.0)
    cov_pe = covs.get(pe, 0.0)

    headers = [
        "Sample_ID",
        "Primer_Presence",
        "Score_Primer_Presence",
        "Min_Alignment_start",
        "Max_Alignment_end",
        "Average_Alignment_start",
        "Average_Alignment_end",
        "Median_Alignment_start",
        "Median_Alignment_end",
        "Predicted_HV_region_start",
        "Predicted_HV_region_end",
        "Coverage_based_HV_region_start",
        "Coverage_based_HV_region_end",
        "Coverage_HV_region_start",
        "Coverage_HV_region_end",
        "Warnings",
    ] + [f"Cov_{n}" for n in region_names]
    values = [
        sample_id,
        primer_flag,
        primer_score,
        min_s,
        max_e,
        avg_s,
        avg_e,
        med_s,
        med_e,
        ps,
        pe,
        hv_s,
        hv_e,
        f"{cov_ps:.2f}",
        f"{cov_pe:.2f}",
        warn,
    ] + [f"{covs[n]:.2f}" for n in region_names]

    if include_header:
        return "\t".join(headers) + "\n" + "\t".join(map(str, values)) + "\n"
    else:
        return "\t".join(map(str, values)) + "\n"


def process_table(input_tsv, output_dir, threshold, combined_output_file):
    print(f"Processing existing TSV file: {input_tsv}")
    if not os.path.exists(input_tsv):
        print(f"Error: Input TSV {input_tsv} not found.")
        sys.exit(1)
    with open(input_tsv) as infile:
        reader = csv.DictReader(infile, delimiter="\t")
        # already includes predicted and coverage columns
        headers = reader.fieldnames if reader.fieldnames else []
        with open(combined_output_file, "w", newline="") as outfile:
            writer = csv.DictWriter(outfile, fieldnames=headers, delimiter="\t")
            writer.writeheader()
            for row in reader:
                writer.writerow(row)

    print(f"Recalculation complete. Saved: {combined_output_file}")


def process_id_list(
    id_list_file,
    output_dir,
    reference_fa,
    threshold,
    model_path=None,
    report_dir=None,
    threads=16,
    max_reads=1000,
    min_reads=MIN_READS,
    region_table=None,
):
    region_table = regions if region_table is None else region_table
    if not os.path.exists(id_list_file):
        raise FileNotFoundError(f"ID list file not found: {id_list_file}")

    runs = [r.strip() for r in open(id_list_file) if r.strip()]
    if not runs:
        raise ValueError(f"No valid IDs found in file: {id_list_file}")
    combined = os.path.join(output_dir, "hvrlocator_combined_output.txt")
    errors = os.path.join(output_dir, "hvrlocator_error_report.txt")
    os.makedirs(output_dir, exist_ok=True)
    header = [
        "Sample_ID",
        "Primer_Presence",
        "Score_Primer_Presence",
        "Min_Alignment_start",
        "Max_Alignment_end",
        "Average_Alignment_start",
        "Average_Alignment_end",
        "Median_Alignment_start",
        "Median_Alignment_end",
        "Predicted_HV_region_start",
        "Predicted_HV_region_end",
        "Coverage_based_HV_region_start",
        "Coverage_based_HV_region_end",
        "Coverage_HV_region_start",
        "Coverage_HV_region_end",
        "Warnings",
    ] + [f"Cov_{n}" for n in [name for name, _, _ in region_table]]
    with open(combined, "w") as co, open(errors, "w") as er:
        co.write("\t".join(header) + "\n")
        er.write("Sample_ID\tError\n")
    retries = []
    print(f"Processing {len(runs)} SRA IDs...")
    for i, rid in enumerate(runs, 1):
        print(f"[{i}/{len(runs)}] Processing {rid}")
        ok, res = process_sra(
            rid,
            output_dir,
            reference_fa,
            threshold,
            model_path=model_path,
            include_header=False,
            report_dir=report_dir,
            threads=threads,
            max_reads=max_reads,
            min_reads=min_reads,
            region_table=region_table,
        )
        if ok:
            with open(combined, "a") as co:
                co.write(res)
        else:
            retries.append((rid, res))
    for rid, _res in retries:  # the message of the first attempt is not reused
        ok, res2 = process_sra(
            rid,
            output_dir,
            reference_fa,
            threshold,
            model_path=model_path,
            include_header=False,
            report_dir=report_dir,
            threads=threads,
            max_reads=max_reads,
            min_reads=min_reads,
            region_table=region_table,
        )
        if ok:
            with open(combined, "a") as co:
                co.write(res2)
        else:
            with open(errors, "a") as er:
                er.write(f"{rid}\t{res2}\n")
    print(f"All combined: {combined}")
    print(f"Errors: {errors}")


def add_reference_options(p):
    """Add --reference, --regions and the primer model options to a parser.

    They are added together so that they show up next to each other in the help
    output. -e and --ecoli are kept as hidden aliases of --reference.
    """
    p.add_argument(
        "--reference",
        dest="reference",
        metavar="FASTA",
        default=None,
        help=f"Full-length 16S rRNA reference to align against (default: the {REFERENCE_FILE} shipped with HVRLocator)",
    )
    p.add_argument("-e", "--ecoli", dest="reference", help=argparse.SUPPRESS)
    p.add_argument(
        "--regions",
        metavar="TSV",
        default=None,
        help=f"Table with the name and position of each HV region (default: the {REGION_TABLE} shipped with HVRLocator)",
    )
    model = p.add_mutually_exclusive_group()
    model.add_argument(
        "-m",
        "--model",
        metavar="NPZ",
        help=f"Random Forest model (npz) for primer prediction (default: the {MODEL_FILE} shipped with HVRLocator)",
    )
    model.add_argument(
        "--no-model",
        action="store_true",
        help="Do not predict primer presence (Primer_Presence is set to NA)",
    )
    return model


def main():
    parser = argparse.ArgumentParser(description="HVRLocator: locate hypervariable regions")
    sub = parser.add_subparsers(dest="command", required=True)

    sra_p = sub.add_parser("sra")
    sra_p.add_argument("-r", "--run-id")
    sra_p.add_argument("-l", "--list-file")
    add_reference_options(sra_p)
    sra_p.add_argument("-o", "--output-dir", required=True)
    sra_p.add_argument("-t", "--threshold", type=float, default=0.6)
    sra_p.add_argument("--report-dir")
    sra_p.add_argument(
        "--threads",
        type=int,
        default=16,
        help="Number of threads for MAFFT alignment (default: 16)",
    )
    sra_p.add_argument(
        "--max-reads",
        type=int,
        default=1000,
        help="Maximum number of reads to download from SRA (default: 1000)",
    )
    sra_p.add_argument(
        "--min-reads",
        type=int,
        default=MIN_READS,
        help=f"Minimum number of reads required (default: {MIN_READS})",
    )

    fastq_p = sub.add_parser("fastq", help="Process single-end or paired-end FASTQ files")
    fastq_p.add_argument(
        "-1",
        "--fastq1",
        required=True,
        dest="fastq1",
        help="Forward (or single-end) FASTQ file (plain or gzipped)",
    )
    fastq_p.add_argument(
        "-2",
        "--fastq2",
        dest="fastq2",
        default=None,
        help="Reverse FASTQ file (omit for single-end data)",
    )
    fastq_p.add_argument(
        "-s",
        "--sample-id",
        dest="sample_id",
        default=None,
        help="Sample ID used for output naming (default: derived from --fastq1)",
    )
    add_reference_options(fastq_p)
    fastq_p.add_argument("-o", "--output-dir", required=True)
    fastq_p.add_argument("-t", "--threshold", type=float, default=0.6)
    fastq_p.add_argument("--report-dir")
    fastq_p.add_argument(
        "--threads",
        type=int,
        default=16,
        help="Number of threads for MAFFT alignment (default: 16)",
    )
    fastq_p.add_argument(
        "--min-reads",
        type=int,
        default=MIN_READS,
        help=f"Minimum number of reads required (default: {MIN_READS})",
    )

    fasta_p = sub.add_parser("fasta")
    fasta_p.add_argument("-f", "--fasta-file", required=True)
    add_reference_options(fasta_p)
    fasta_p.add_argument("-o", "--output-dir", required=True)
    fasta_p.add_argument("-t", "--threshold", type=float, default=0.6)

    table_p = sub.add_parser("table")
    table_p.add_argument("-i", "--input-tsv", required=True)
    table_p.add_argument("-o", "--output-dir", required=True)
    table_p.add_argument("-t", "--threshold", type=float, default=0.6)

    args = parser.parse_args()

    # Input validation
    if hasattr(args, "threshold") and (args.threshold < 0 or args.threshold > 1):
        parser.error(f"Threshold must be between 0 and 1, got {args.threshold}")

    if getattr(args, "model", None) and not os.path.exists(args.model):
        parser.error(f"Model file not found: {args.model}")

    if getattr(args, "model", None) and not args.model.endswith(".npz"):
        print(f"Warning: Model file should be a .npz file, got: {args.model}")

    model_path = None
    if args.command in ["sra", "fastq", "fasta"]:
        model_path = resolve_model_path(
            model=args.model,
            no_model=args.no_model,
            use_default=args.command in ["sra", "fastq"],
        )

    if hasattr(args, "max_reads") and args.max_reads <= 0:
        parser.error(f"Max reads must be positive, got {args.max_reads}")

    if hasattr(args, "min_reads") and args.min_reads < 0:
        parser.error(f"Min reads must not be negative, got {args.min_reads}")

    if args.command == "fastq":
        if not os.path.exists(args.fastq1):
            parser.error(f"FASTQ file not found: {args.fastq1}")
        if args.fastq2 and not os.path.exists(args.fastq2):
            parser.error(f"FASTQ file not found: {args.fastq2}")

    if hasattr(args, "threads") and args.threads <= 0:
        parser.error(f"Number of threads must be positive, got {args.threads}")

    if args.command in ["sra", "fasta", "fastq"]:
        reference_fa = (
            args.reference
            or data_file_path(REFERENCE_FILE)
            or os.path.join(os.path.dirname(__file__), REFERENCE_FILE)
        )
        if not os.path.exists(reference_fa):
            print(f"Reference FASTA not found: {reference_fa}")
            sys.exit(1)
        regions_path = args.regions or DEFAULT_REGIONS_PATH
        if not regions_path:
            print(f"Region table not found: {REGION_TABLE}")
            sys.exit(1)
        try:
            region_table = load_regions(regions_path)
        except (OSError, ValueError) as e:
            parser.error(str(e))
        os.makedirs(args.output_dir, exist_ok=True)

    if args.command == "sra":
        if args.list_file:
            process_id_list(
                args.list_file,
                args.output_dir,
                reference_fa,
                args.threshold,
                model_path=model_path,
                report_dir=args.report_dir,
                threads=args.threads,
                max_reads=args.max_reads,
                min_reads=args.min_reads,
                region_table=region_table,
            )
        elif args.run_id:
            ok, res = process_sra(
                args.run_id,
                args.output_dir,
                reference_fa,
                args.threshold,
                model_path=model_path,
                include_header=True,
                report_dir=args.report_dir,
                threads=args.threads,
                max_reads=args.max_reads,
                min_reads=args.min_reads,
                region_table=region_table,
            )
            if ok:
                outf = os.path.join(args.output_dir, f"{args.run_id}_hvrlocator_output.txt")
                with open(outf, "w") as f:
                    f.write(res)
                print(f"Output saved: {outf}")
            else:
                print(res)
        else:
            parser.error("sra requires --run-id or --list-file")

    elif args.command == "fastq":
        if args.sample_id:
            sid = args.sample_id
        else:
            sid = os.path.basename(args.fastq1)
            for suffix in (".gz", ".fastq", ".fq"):
                if sid.endswith(suffix):
                    sid = sid[: -len(suffix)]
        ok, res = process_fastq(
            args.fastq1,
            args.fastq2,
            sid,
            args.output_dir,
            reference_fa,
            args.threshold,
            model_path=model_path,
            include_header=True,
            report_dir=args.report_dir,
            threads=args.threads,
            min_reads=args.min_reads,
            region_table=region_table,
        )
        if ok:
            outf = os.path.join(args.output_dir, f"{sid}_hvrlocator_output.txt")
            with open(outf, "w") as f:
                f.write(res)
            print(f"Output saved: {outf}")
        else:
            print(res)
            sys.exit(1)

    elif args.command == "fasta":
        sid = os.path.splitext(os.path.basename(args.fasta_file))[0]
        res = process_fasta(
            args.fasta_file,
            args.threshold,
            sid,
            include_header=True,
            model_path=model_path,
            region_table=region_table,
        )
        outf = os.path.join(args.output_dir, "hvrlocator_output.txt")
        with open(outf, "w") as f:
            f.write(res)
        print(f"Output saved: {outf}")

    elif args.command == "table":
        os.makedirs(args.output_dir, exist_ok=True)
        try:
            inp = os.path.abspath(args.input_tsv)
            outp = os.path.join(args.output_dir, "hvrlocator_recalculated_output.txt")
            process_table(inp, args.output_dir, args.threshold, outp)
        except FileNotFoundError as e:
            print(f"Error: {e}")
            sys.exit(1)
        except Exception as e:
            print(f"Unexpected error during table processing: {e}")
            sys.exit(1)


if __name__ == "__main__":
    main()
