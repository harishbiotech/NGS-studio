# NGS Studio

A point-and-click desktop IDE for NGS analysis: quality control, variant calling,
bulk RNA-seq and (planned) single-cell RNA-seq. Pick your reads, reference and
tools from forms; the app builds and runs the pipeline and shows live output,
errors and FastQC results.

## Setup (Windows 11 + WSL2 Ubuntu)
    conda env create -f environment.yml
    conda activate ngs
    python ngs_ide.py
