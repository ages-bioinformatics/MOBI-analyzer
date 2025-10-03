# MOBI-Analyzer

## Table of Contents

- [Overview](#overview)
- [Features](#features)
- [Prerequisites](#prerequisites)
- [Usage](#usage)
- [References](#references)
- [License](#license)
- [Contact](#contact--support)



## Overview

**MOBI-Analyzer** is a Nextflow workflow for DNA metabarcoding was designed to identify mammalian, poultry and fish species in food products. It is based on the method described by Dobrovolny et al. (2019) (DOI: 10.1016/j.foodchem.2018.08.032). 

The pipeline supports Illumina sequencing data and includes experimental support for Nanopore reads. It also offers optional integration of the DADA2 algorithm for denoising and merging reads, adapted from the FoodMe pipeline.

---

## Features

- Supports Illumina and (experimental) Nanopore data
- Optional DADA2-based denoising and merging
- Included workflow for meat analysis
- Local BLAST database support
- Modular configuration via JSON
- Modes for non-overlapping read processing (process separately or force-join with spacer)
- Testdataset for meat in data/testdata

---


## Prerequisites

- Nextflow
- Mamba

### Installation Steps

#### 1. Install Nextflow

```bash
curl -s https://get.nextflow.io | bash
mv nextflow ~/bin/
```

#### 2. Install Miniforge3 (Mamba)

```bash
# Download Miniforge3 installer (Linux x86_64 example)
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh

# Run the installer
bash Miniforge3-Linux-x86_64.sh

# Follow the prompts and restart your shell or source the profile
source ~/.bashrc  # or source ~/.zshrc
```


## Usage

You can run the workflow directly from GitHub using the following command:

```bash
nextflow run ages-bioinformatics/MOBI-analyzer \
   -r main \
   --input /path/to/input \
   --workflow workflow-name \
   --report_dir /path/to/output \
   [--bcl2fastq] [--nanopore] [--single]
```

### Example:

```bash
nextflow run ages-bioinformatics/MOBI-analyzer \
   --input ./reads \
   --workflow meat \
   --report_dir ./results
```

### Parameters:

| Parameter         | Description |
|------------------|-------------|
| `--input`        | Path to input data (FASTQ or BCL directory) |
| `--workflow`     | Workflow type: `meat` |
| `--report_dir`   | Output directory for reports and results |
| `--single`       | Optional: Treats fastq-files in input as single-end sequencing |
| `--bcl2fastq`    | Optional: Enables demultiplexing from BCL files (Illumina) |
| `--nanopore`     | Optional: Enables experimental Nanopore mode |

---

### Configuration

You can provide a custom workflow configuration using a JSON file via the `-params-file` option:

```bash
nextflow run ... -params-file /path/to/workflow_config.json
```

The workflow name in the JSON must match the one provided via `--workflow`. A template for configuration can be found in this git repository (`workflow_template.json`).

#### Configuration Parameters:

| Parameter              | Description | Required | Default |
|------------------------|-------------|----------|---------|
| `trimmomatic_args`     | CLI args for Trimmomatic | Yes | - |
| `cutadapt_args`        | CLI args for Cutadapt (Illumina) | Yes | - |
| `cutadapt_longread_args` | CLI args for Cutadapt (Nanopore) | Yes (Nanopore) | – |
| `join_mode`            | Read joining mode: `merge`, `force`, or `separate` | No | `merge` |
| `fastq_join_args`      | CLI args for `fastq_join` (if `join_mode=merge` and `use_dada2=false`) | No | `-p 8 -m 6` |
| `use_dada2`            | Use DADA2 for merging and denoising | No | `false` |
| `min_length`           | DADA2: Minimum amplicon length | No | `50` |
| `max_length`           | DADA2: Maximum amplicon length | No | `500` |
| `max_mismatch`         | DADA2: Max mismatches during merging | No | `2` |
| `remove_chimeras`      | DADA2: Chimera removal (not supported in `force` or `separate` mode) | No | `false` |
| `max_ee`               | DADA2: Max expected error | No | `5` |
| `blast_method`         | BLAST task: `blastn` or `megablast` | No | `blastn` |
| `blast_dust`           | BLAST `-dust` parameter `false` == `-dust no` | No | `false` |
| `db_path`              | Path to local BLAST database (created with `makeblastdb`) | Yes | – |
| `db_version`           | Database version (for documentation) | Yes | – |
| `min_perc_identity`    | Minimum BLAST identity for reporting (0–1) | Yes | – |


---

### Output

The workflow generates the following outputs in the specified `--report_dir`:

- Quality-controlled FASTQ files
- Merged and/or denoised reads (depending on configuration)
- BLAST results with species identification
- Summary reports (csv)
- Log files for each step

---

## References
- Illumina: Dobrovolny, S., et al. (2019). *DNA metabarcoding for identification of mammalian and poultry species in food*. Food Chemistry, 277, 423–431. [https://doi.org/10.1016/j.foodchem.2018.08.032](https://doi.org/10.1016/j.foodchem.2018.08.032)
- Nanopore: Vierstraete, A. R., & Braeckman, B. P. (2022). *Amplicon_sorter: A tool for reference-free amplicon sorting based on sequence similarity and for building consensus sequences*. Ecology and Evolution, 12, e8603. [https://doi.org/10.1002/ece3.8603](https://doi.org/10.1002/ece3.8603)

---

## License

This project is licensed under the MIT License.

---

## Contact & Support

For questions, bug reports, or feature requests, please open an issue on the [GitHub repository](https://github.com/ages-bioinformatics/MOBI-analyzer)
