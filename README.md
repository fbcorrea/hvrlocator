# HVRLocator

HVRLocator is a workflow to identify spanning hypervariable region(s) from amplicon sequencing variants or SRA public runs (SRR). It aligns query sequences to a reference E. coli full-length 16S rRNA gene and identifies the spanning region through alignment. 
DOI: https://doi.org/10.1093/gigascience/giag040 

## Installation

HVRLocator is distributed as a BioContainers image and as a Bioconda package, and can
also be installed from source. The examples in the
[Usage of HVRLocator](#usage-of-hvrlocator) section call `hvrlocator` directly; when
using the container image, prefix the subcommand with the container runtime, for
example:

```bash
singularity exec hvrlocator.sif hvrlocator fastq -1 reads.fastq.gz -o /path/to/output/folder
```

### Using the container image (recommended)

The image is built by [BioContainers](https://biocontainers.pro/) from the Bioconda
package and is published as
[`quay.io/biocontainers/hvrlocator`](https://quay.io/repository/biocontainers/hvrlocator?tab=tags),
tagged with the version and build string (`<version>--<build>`, e.g.
`0.1--pyhdfd78af_0`). The examples below use that tag; check the tags page for the
version you want. The images are `linux/amd64`.

**Singularity / Apptainer** — pull the image once, then run it like a local executable:

```bash
singularity pull hvrlocator.sif docker://quay.io/biocontainers/hvrlocator:0.1--pyhdfd78af_0
singularity exec hvrlocator.sif hvrlocator --help
```

**Docker / Podman** — mount the directory that holds your inputs so that the container
can read them and write the output folder into it:

```bash
docker pull quay.io/biocontainers/hvrlocator:0.1--pyhdfd78af_0
docker run --rm \
    -v "$PWD":/data -w /data \
    quay.io/biocontainers/hvrlocator:0.1--pyhdfd78af_0 \
    hvrlocator fastq -1 reads.fastq.gz -o /data/output
```

On an Apple silicon or other non-x86_64 host add `--platform linux/amd64` to `docker
run`.

### Using conda (bioconda)

HVRLocator is available from [Bioconda](https://anaconda.org/bioconda/hvrlocator). One
command installs the tool together with all its dependencies:

```bash
conda create -n hvrlocator -y -c conda-forge -c bioconda hvrlocator
conda activate hvrlocator
hvrlocator --help
```

***Note***: Replace **hvrlocator** in `-n hvrlocator` with the environment name of your
choosing.

To add HVRLocator to an existing environment:

```bash
conda install -y -c conda-forge -c bioconda hvrlocator
```

### From source (development)

1. Create an environment with the external tools:

```bash
conda create -n hvrlocator-dev -y -c conda-forge -c bioconda \
    python=3.9 sra-tools fastp vsearch mafft scikit-learn
```

`scikit-learn` is not needed to run HVRLocator: it only trains the model (see
`rf_model_hvrlocator.py`) and lets the test suite check that the npz HVRLocator ships
reproduces the forest scikit-learn builds and the pickle it replaced.

2. Activate the environment, clone the repository and install the package in editable
mode:

```bash
conda activate hvrlocator-dev
cd <PATH to FOLDER WHERE YOU WANT THE GITHUB REPO TO BE LOCATED>
git clone https://github.com/fbcorrea/hvrlocator
cd hvrlocator
pip install -e ".[test]"
```

Run the test suite with `pytest` (see [Testing](#testing)).

## Usage of HVRLocator

HVRLocator processes SRA accession numbers, single-end or paired-end FASTQ files and
FASTA files containing ASV sequences. For the options of each mode:

```bash
hvrlocator sra --help
hvrlocator fastq --help
hvrlocator fasta --help
hvrlocator table --help
```

All examples below call `hvrlocator` directly. With the container image, put the
command in front of the subcommand, e.g.
`singularity exec hvrlocator.sif hvrlocator sra …` or
`docker run --rm -v "$PWD":/data -w /data quay.io/biocontainers/hvrlocator:<tag> hvrlocator sra …`
(see [Installation](#installation)).

Every mode writes a tab-separated table to `<output folder>` (see [Output](#output));
`-o/--output-dir` is the only required argument besides the input.

### Processing SRA Accession Numbers

To process an SRA run:

```bash
hvrlocator sra -r SRR1585194 -o /path/to/output/folder
```

To process a list of SRA runs:

```bash
hvrlocator sra -l /path/to/SRA_list.txt -o /path/to/output/folder
```

**Note**: The list of SRA runs should be 1 per line.

### Processing FASTQ Files

HVRLocator also accepts local FASTQ files (plain or gzipped), either as a single
file (single-end) or as a pair of files (paired-end):

```bash
# single-end
hvrlocator fastq -1 /path/to/reads.fastq.gz -o /path/to/output/folder

# paired-end
hvrlocator fastq -1 /path/to/reads_1.fastq.gz -2 /path/to/reads_2.fastq.gz -o /path/to/output/folder
```

The sample ID used in the output table is derived from the name of the first FASTQ
file; use `-s/--sample-id` to set it explicitly. Samples with fewer than 500 reads
are skipped by default; change that with `--min-reads`.

The FASTQ mode performs exactly the same steps as the SRA mode once the reads are
downloaded: fastp quality filtering, merging of paired reads (vsearch), MAFFT
alignment against the E. coli reference and HV-region assignment.

### Processing ASV FASTA Files

To process a FASTA file containing ASV sequences:

```bash
hvrlocator fasta -f /path/to/your/asv_sequences.fasta -o /path/to/output/folder
```

### Recalculating regions for a new coverage threshold

To recompute the HV regions of an existing output table without running the alignment
again:

```bash
hvrlocator table -i /path/to/hvrlocator_output.txt -o /path/to/output/folder
```

### Reference sequence, HV regions and Random Forest model

The E. coli reference (`ecoli.fa`) shipped with HVRLocator is used by default; point
`--reference` to a different full-length 16S rRNA reference to override it:

```bash
hvrlocator sra -r SRR1585194 -o /path/to/output/folder --reference /path/to/reference.fa
```

The old spelling `-e/--ecoli` still works but is no longer shown in `--help`.

Which region is called *V1*, *V2*, ... and where it starts and ends is defined in the
region table `ecoli.tsv` shipped with HVRLocator, which is used by default. It is a
tab separated file with one row per region and the columns `region`, `start` and
`end`; `#` comment lines and blank lines are ignored:

```
region	start	end
V1	0	96
V2	97	299
...
V9	1373	1600
```

Positions are 0-based and inclusive in the coordinates of the reference, i.e. one
alignment column per reference position, the way `mafft --keeplength --addfragments`
aligns reads to `ecoli.fa`. The region names are used verbatim in the output, both as
the HV region labels and in the per-region coverage columns (`Cov_V1` ... `Cov_V9`
for the shipped table). Pass `--regions` to use another definition, e.g. for a
different reference or a finer split of the gene:

```bash
hvrlocator fastq -1 /path/to/reads.fastq.gz -o /path/to/output/folder \
    --reference /path/to/other_reference.fa --regions /path/to/other_regions.tsv
```

The region table must list the columns `region`, `start` and `end` (in any order and
case, extra columns are ignored). The regions may be named and split as you like, but
they should be sorted by position so that the reported start and end of a spanning
region make sense.

Note that in the shipped table V9 ends at 1600, i.e. beyond the last position of the
1541 bp reference, so the coverage of V9 cannot exceed 0.74; shorten the interval in
`ecoli.tsv` (or in your own table) if the denominator should match the real span.

Primer presence is predicted with the Random Forest model `ecoli_rf_model.npz` shipped
with HVRLocator, which is used by default in the `sra` and `fastq` modes. `-m/--model`
selects a different model, and `--no-model` switches primer prediction off, in which
case `Primer_Presence` is reported as `NA`:

```bash
hvrlocator sra -r SRR1585194 -o /path/to/output/folder                    # shipped model
hvrlocator sra -r SRR1585194 -o /path/to/output/folder --no-model         # no prediction
hvrlocator sra -r SRR1585194 -o /path/to/output/folder -m my_model.npz    # custom model
```

The model is a numpy archive holding the trees of the forest as plain arrays
(`tree_offsets`, `left`, `right`, `feature`, `threshold` and the class probability of
every node), so it is read with numpy alone — no scikit-learn, no joblib, and nothing to
break when scikit-learn changes its internal node layout. The format is described in
`tools/export_model.py`, whose `export_arrays()` is what `rf_model_hvrlocator.py` uses to
write it.

`-m/--model` takes an npz model in the same format. If a model cannot be loaded,
HVRLocator prints a single warning, carries on and reports `Primer_Presence` as `NA`
instead of failing. The `fasta` mode cannot predict primer presence (ASV sequences have
no quality scores) and only uses a model that is passed explicitly.

### Adjusting the coverage threshold

All modes accept the `-t/--threshold` flag to change the coverage threshold
(default = 0.6), e.g. `-t 0.7`:

```bash
hvrlocator fastq -1 /path/to/reads.fastq.gz -o /path/to/output/folder -t 0.7
```

## Output
The following columns are shown in the output table:

**•	Sample_ID:** Identifier of the processed sample.<br/>
**•	Primer_Presence:** "Yes", "No", or "NA" depending on model output and input quality.<br/>
**•	Score_Primer_Presence:** Probability output from the Random Forest model.<br/>
**•	Median/Avg/Min/Max Alignment Start/End:** Various statistics on read alignment positions.<br/>
**•	Predicted HV Region:** Based on alignment range irrespective of threshold.<br/>
**•	Coverage-based HV Region:** Based on which V-regions passed the specified coverage threshold.<br/>
**•	Coverage_HV_region:** Coverage value of V-regions.<br/>
**•	Warnings:** Alerts about low coverage regions.<br/>
**•	Cov_V1 to Cov_V9:** Coverage values (0-1) for each HV region (named after the region table, so a custom `--regions` file yields e.g. `Cov_left`).<br/>

## Random Forest Model

A detailed description of the Random Forest model generation is available [here](https://github.com/fbcorrea/hvrlocator/blob/main/Random%20Forest%20Model%20for%20Primer%20Presence%20Prediction.docx).

## Project Structure

- `hvrlocator.py`: The main script that handles SRA, FASTQ and FASTA processing.
  - `process_fastq()`: shared FASTQ pipeline (fastp → merge/convert → MAFFT → `process_fasta()`), used by the `fastq` mode and by `process_sra()`.
  - `process_sra()`: downloads an SRA run with fastq-dump and delegates to `process_fastq()`.
  - `load_regions()`: reads the region table (`ecoli.tsv`) that names the HV regions and gives their boundaries.
  - `load_rf_model()` / `predict_rf_proba()`: read the npz model and walk its trees (numpy only).
- `ecoli.tsv`: The region table defining the names and positions of the HV regions (default for `--regions`).
- `ecoli.fa`, `ecoli_rf_model.npz`: The default reference sequence and the Random Forest model (trees as numpy arrays).
- `tools/export_model.py`: describes the npz layout and turns the trees of a scikit-learn forest into those arrays.
- `tests/`: pytest suite for the `fastq`, `fasta` and `table` modes.
  - `tests/data/ecoli_rf_model_sklearn_1.1.3.pkl`: the pickle `ecoli_rf_model.npz` was
    exported from, kept as the reference the model format is checked against (readable
    only with the scikit-learn that wrote it).
- `.github/workflows/tests.yml`: CI that installs the tools with conda and runs the suite.
- `setup.py`: used for installing the package; it installs `ecoli.fa`, `ecoli.tsv` and `ecoli_rf_model.npz` next to the module and into `share/hvrlocator`.

## Testing

The test suite covers the `fastq`, `fasta` and `table` modes; the `sra` mode is not
tested because it downloads data from NCBI. Test data is generated from the bundled
`ecoli.fa`, so no network access and no extra fixtures are needed:

```bash
pip install -e ".[test]"
pytest
```

`tests/data/ecoli_rf_model_sklearn_1.1.3.pkl` is the pickle the shipped npz replaced;
`test_model_format.py` compares the two, and skips that comparison unless scikit-learn
1.1.3 (the version that wrote the pickle) is available.

Tests that need `fastp`, `vsearch` and `mafft` are skipped automatically when those
tools are not on `PATH`, so the unit tests still run on a bare environment. CI runs
the full suite on Python 3.9 and 3.10 with the tools installed from bioconda.

### Formatting and linting

The Python code is formatted and linted with [ruff](https://docs.astral.sh/ruff/)
using the settings in `pyproject.toml` (100 columns). A separate CI job fails if either
check drifts:

```bash
pip install "ruff==0.17.6"
ruff check --fix .   # imports (I), pyflakes (F), pycodestyle E4/E7/E9, pyupgrade (UP)
ruff format .        # or: ruff check . and ruff format --check --diff .  to only report
```

`ruff format` does not sort imports, so import order is enforced by the `I` rules of
`ruff check` instead.

## Possible Errors and Troubleshooting
**1. FastQ Files Not Found** <br/>
***Error Message:** Error: No FASTQ files found after fastq-dump*<br/>
&nbsp;&nbsp;&nbsp;&nbsp;•	Ensure that the SRA Run ID is valid.<br/>
&nbsp;&nbsp;&nbsp;&nbsp;•	Check your internet connection for downloading SRA data.<br/>
**2. Low Read Count**<br/>
***Error Message:** Sample ``<ID>`` has less than 500 reads. Skipped.*<br/>
&nbsp;&nbsp;&nbsp;&nbsp;•	Some SRA runs may have low-quality reads or failed sequencing runs.<br/>
&nbsp;&nbsp;&nbsp;&nbsp;•	Consider increasing the read limit in fastq-dump.<br/>
**3. Alignment Issues**<br/>
***Error Message:*** *Error in alignment for ``<ID>``*<br/>
&nbsp;&nbsp;&nbsp;&nbsp;•	Ensure mafft is installed and available in the system path.<br/>
&nbsp;&nbsp;&nbsp;&nbsp;•	Check if the reference FASTA file (ecoli.fa) is correctly formatted.<br/>
**4. Coverage Too Low for HV Region Assignment**<br/>
***Error Message:** No valid alignment positions*<br/>
&nbsp;&nbsp;&nbsp;&nbsp;•	Reads may not align properly due to sequencing quality or reference differences.<br/>
&nbsp;&nbsp;&nbsp;&nbsp;•	Check whether trimming parameters in fastp are too strict.<br/>
**5. Missing Columns in TSV Processing**<br/>
***Error Message:** Error: Input TSV file is missing required columns*<br/>
&nbsp;&nbsp;&nbsp;&nbsp;•	Ensure the input TSV file matches the expected column structure.<br/>
&nbsp;&nbsp;&nbsp;&nbsp;•	Check if the file was manually edited and lost required fields.<br/>
**6. Model Prediction Issues**<br/>
***Error Message:** Warning: primer prediction disabled, ecoli_rf_model.npz cannot be loaded: ...*<br/>
&nbsp;&nbsp;&nbsp;&nbsp;•	Reinstall HVRLocator, or pass `--no-model` if primer prediction is not needed.<br/>
&nbsp;&nbsp;&nbsp;&nbsp;•	Verify that the model given with `-m/--model` is an npz file written by `tools/export_model.py`. <br/>



## Contributing

Contributions to HVRLocator are welcome. Please feel free to submit a Pull Request.

## License

This repository is licensed under the terms of the MIT License. 
The files "ecoli_rf_model.npz", "tests/data/ecoli_rf_model_sklearn_1.1.3.pkl", "ecoli.fa", "ecoli.tsv", "mafft.fa" and "query.fa" are released under the Creative Commons CC0 1.0 Universal Public Domain Dedication (CC0 1.0 Universal).
