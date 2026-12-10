from setuptools import setup

# Data files HVRLocator needs at runtime: the E. coli reference, the region
# table defining the HV regions and the random forest model for primer
# detection. They are installed next to the module (found by data_file_path)
# and into share/hvrlocator, where conda packages are expected to put them.
# The model is a plain numpy archive: reading it needs no scikit-learn.
DATA_FILES = ["ecoli.fa", "ecoli.tsv", "ecoli_rf_model.npz"]

setup(
    name="hvrlocator",
    version="0.2",
    description="Locate the hypervariable regions of the 16S rRNA gene in sequencing reads",
    py_modules=["hvrlocator"],
    data_files=[
        ("share/hvrlocator", DATA_FILES),
        ("", DATA_FILES),
    ],
    entry_points={
        "console_scripts": [
            "hvrlocator=hvrlocator:main",
        ],
    },
    install_requires=["biopython", "numpy", "scipy", "matplotlib"],
    python_requires=">=3.7",
    extras_require={
        # scikit-learn and joblib are not needed to run HVRLocator (the shipped
        # model is an npz read with numpy): the test suite reads the pickle the
        # npz replaced with them to check that the two agree and that the arrays
        # written by tools/export_model.py reproduce the forest scikit-learn
        # builds, and rf_model_hvrlocator.py needs scikit-learn to train one. ruff
        # is what the "ruff" CI job runs, pinned to the same version there.
        "test": ["joblib", "pytest", "ruff==0.17.6", "scikit-learn"],
    },
)
