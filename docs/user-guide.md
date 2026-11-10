<!-- omit in toc -->
# MICROBIOME-MASTER 16S - USER GUIDE

---

<!-- omit in toc -->
## Table of Contents

- [Changelog](#changelog)
- [Overview](#overview)
- [Data](#data)
- [Installation](#installation)
- [Setup Instructions](#setup-instructions)
- [Usage](#usage)
- [Output](#output)

---

## Changelog

**v.1.0.2 [Dec 12/25]**
  - Fixed microbiome-master default conda .yaml file 🐘
  - Completed update of README.md file to reflect all new updates/features 🐘 🐔 
  - Minor bug fixes 🐘 🐔

---

## Overview

**Microbiome-Master 16S** is a custom, easy-to-use, modular pipeline for processing raw 16S amplicons into ASVs and generating base visualizations/statistical analyses using Snakemake, QIIME2, DADA2, etc.

### Default Workflow

![MODULE-ALL-dag](/resources/images/rule_graph_all.jpeg "Workflow Overview")


---

## Data

To run the workflow, you simply need **1) metadata mapping file** (linking sequencing files to sample-ids and contextual data) and **2) your raw fastq forward and reverse reads**

> This repository also includes test data (from: [Benalcazar et al. 2024](https://pubmed.ncbi.nlm.nih.gov/38734653/)) that can be used for initial testing and/or troubleshooting found **data/raw/**
> - To extract test data run: `tar -xf data/raw/sample_data.tar.gz -C data/raw/`

---

## Installation

> 🚩 **Pre-requisites**
>  - Conda
>  - Python 3.9+
>  - Recommended OS: Linux / Windows WSL
>  - QIIME2 (2024.5)
>  - PICRUSt2 (see below)

1. **Clone/copy this repository to your computer**
   - Navigate to the directory where you want the project to live and run:
      ```bash
      git clone https://github.com/AAFC-Bioinfo-AAC/microbiome-master-16s.git
      ```

   ***Note:*** You can also use the "clone" button located on the top of the main page of this repository*


2. **Install conda, QIIME 2 (2024.5), and create the pipeline environment**
   - Once you have a working command line environment, install conda following the instructions **[here](https://www.anaconda.com/docs/getting-started/miniconda/install/overview)**.
   - Install **QIIME 2 2024.5** following the official **[QIIME 2 installation guide](https://docs.qiime2.org/2024.5/install/)**.
     
   ***Note:*** this workflow was tested on the QIIME2 2024.5 release but will probably work with newer versions. New QIIME2 versions will be tested soon!


3. **Install Microbiome-Master working conda environment**
   - Set conda channel priority:
     ```bash
      conda config --set channel_priority flexible
      ```
   - Create the main pipeline environment using the YAML file in `envs/`:
     ```bash
     conda env create -f  workflow/envs/microbiome-master-0.2.yml
     ```
**Optional**

a) **If using modules `qiime2_dada2_16S` or `custom_dada2_16S`, download and install [figaro](https://github.com/Zymo-Research/figaro) for automatic denoising parameter optimization** 
   1. From the main directory, run `git clone https://github.com/Zymo-Research/figaro.git workflow/scripts/figaro`
   2. `cd workflow/scripts/figaro`
   3. `pip3 install -r requirements.txt`

   > ***Note:*** figaro can be downloaded anywhere, just ensure the file path is recorded correctly in the `config.yaml` file. You can also bypass installing figaro if you already know the trim parameters by setting the appropriate directives in the `config.yaml` file.


b) **If using module `qiime_picrust2` (prediction of microbial functional profiles), download and install [q2-picrust2](https://old-library.qiime2.org/plugins/q2-picrust2/13/)** 
   1. Activate your `QIIME2 2024.5` conda environment
   2. Run `conda install q2-picrust2=2024.5 -c conda-forge -c bioconda -c picrust`
   3. Dectivate your `QIIME2 2024.5` conda environment and reactivate the `microbiome-master-0.2` environment and proceed with the steps below.
   > ***Alternatively*** you can use any conda environment that contains the qiime2 implementation of PICRUSt2, just be sure to update the environment name under the "QIIME2-PICRUST" section in the `config.yaml` file

   > ***Note:*** for information on the **PICRUSt2** workflow and algorithm see [here](https://huttenhower.sph.harvard.edu/picrust/). For limitations of this approach, see [here](https://github.com/picrust/picrust2/wiki/Key-Limitations).
  
---

## Setup Instructions

1. **Create a metadata mapping file**
    - Update the QIIME2 formatted `data/mapping/metadata_mapping_v<>.txt` file and ensure sequence file prefixes correspond to the correct sample IDs.
      - There are 2 versions of the mapping files that have minor differences. Follow the templates and update the files with your information based on the `module` you are running:
      
      **Mapping file versions required for each module:**
      | module `qiime2_dada2_16S` | module `custom_dada2_16S` | module `qiime_picrust2` | module `grdi_legacy` |
      | --- | --- | --- | --- |
      | ✔️ v2.0 | ✔️ v2.0 | ✖️ v2.0 | ✔️ v2.0 |
      | ✖️ v2.1 | ✔️ v2.1 | ✔️ v2.1 | ✖️ v2.1 |
      
      > ***Note:*** that these mapping files will be consolidated in future releases so only 1 will need to be updated

    - For information on how to format mapping (manifest) see **[here](https://use.qiime2.org/en/2026.4/references/metadata/)**.
    - Include as much metadata, including physicochemistry data, as possible.
   
    > ***Important!*** These files must be in **tab-separated format**

    > ***Note:*** Often there are invalid characters or spaces in data entries that will cause certain scripts to break. **Check the mapping file carefully to avoid headaches :cry:**


2. **Update `config.yaml` file**
    - Update this file with the relevant information and preferences for your analysis.
      - The DADA2 trimming and denoising parameters should be optimized for your amplicon. This may require trying different combinations of parameters **(Do NOT rely on the default values)**
        - Good strategy (especially for large datasets) is to try various parameters on a smaller subset of your data to assess read loss/retention
        - *Tip!* check `data/process/qiime-dada2-module/denoising_stats/dada2_report.html` for a quick assessment of the dada2 output after completion of the step in the workflow

    - Additionally, the pipeline includes automatic dada2 parameter optimization using **[figaro](https://github.com/Zymo-Research/figaro)** by specifying this setting in the config file.
  
    - ***Note:*** It is still highly recommended to check the denoising outputs and ensure that they optimal for your dataset.**
   
    - Other notes:
      - All paths can be relative or absolute.
      - If not specified, default values will be used
      - ***Important!*** Ensure that **raw uncompressed or compressed fastq** files are either directly placed in `data/raw` or are symlinked to this location*

---

## Usage

1. **Activate the `microbiome-master-0.2` conda environment**
   - ```conda activate microbiome-master-0.2```

2. **Navigate to the repository folder**

3. Optional: **Run a dry-run of the workflow**
   - ```snakemake --snakefile microbiome-master-16s.smk --use-conda --cores <desired-cores> --dry-run```
   - *Replace `<desired-cores>` with the number of CPU cores you want Snakemake to use.*

4. **Run workflow**
   - ```snakemake --snakefile microbiome-master-16s.smk --use-conda --cores <desired-cores> |& tee -a log.txt```
   
*Notes:*
- Ensure adequate disk space for temporary and output files.

---

## Output

Intermediate files include:
- `data/process/<module-name>/`: All associated intermediate files generated within the selected module

Output files include:

- `results/<module-name>/`: All visualizations and relevant result files including feature tables.

---

![Microbial Ecology Group](/resources/images/lablogo.png "MELOGO") 

![Agriculture and Agri-Food Canada](/resources/images/aafclogo.png "AAFC logo")

