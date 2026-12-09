"""One-shot setup of the full mKmer runtime environment.

Creates a conda environment (named mKmer) that contains Python 3.8,
R 4.3.2, all required R/Bioconductor packages and every external
bioinformatics tool (umi_tools, jellyfish, seqkit, kraken2, bracken,
meme), driven by the environment.yml manifest in this repository.

Usage (inside the cloned repository):
    python setup_conda.py
    conda activate mKmer
    pip install .
"""

import os
import subprocess
import sys

ENV_NAME = "mKmer"
ENV_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "environment.yml")


def main():
    if not os.path.exists(ENV_FILE):
        sys.exit("ERROR: environment.yml not found - run this script from the repository root.")
    print("Creating the full mKmer conda environment from environment.yml ...")
    print("(this can take 10-30 minutes; conda is resolving many bioinformatics tools)")
    try:
        subprocess.check_call(["conda", "env", "create", "-f", ENV_FILE])
    except subprocess.CalledProcessError:
        sys.exit(
            "conda env create failed. Common causes:\n"
            "  1. Network: conda.anaconda.org unreachable - try TUNA mirrors (see environment.yml header)\n"
            "  2. The environment 'mKmer' already exists - remove it first: conda env remove -n mKmer\n"
            "  3. A single package version conflict - relax the pinned version in environment.yml"
        )
    print()
    print("All done! Activate the environment and install mKmer itself:")
    print("    conda activate mKmer")
    print("    pip install .")


if __name__ == "__&#8203;main__":
    main()
