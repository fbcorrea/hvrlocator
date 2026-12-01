from setuptools import setup

# Data files HVRLocator needs at runtime: the E. coli reference, the region
# table defining the HV regions and the random forest model for primer
# detection. They are installed next to the module (found by data_file_path)
# and into share/hvrlocator, where conda packages are expected to put them.
DATA_FILES = ["ecoli.fa", "ecoli.tsv", "ecoli_rf_model.pkl"]

setup(
    name="hvrlocator",
    version="0.2",
    description="Locate the hypervariable regions of the 16S rRNA gene in sequencing reads",
    py_modules=['hvrlocator'],
    data_files=[
        ("share/hvrlocator", DATA_FILES),
        ("", DATA_FILES),
    ],
    entry_points={
        "console_scripts": [
            "hvrlocator=hvrlocator:main",
        ],
    },
    install_requires=[
        "biopython",
        "joblib",
        "numpy",
        "scipy",
        "matplotlib"
    ],
    python_requires=">=3.7",
    extras_require={
        "test": ["pytest"],
        # The shipped ecoli_rf_model.pkl was pickled with scikit-learn 1.1.3;
        # without it primer presence is reported as NA.
        "model": ["scikit-learn==1.1.3"],
    },
)
