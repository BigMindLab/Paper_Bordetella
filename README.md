# Paper_Bordetella

Immunoinformatics profiling of *Bordetella pertussis*.

This repository contains the code used to build and evaluate a computational
pipeline for the identification and prioritisation of conserved T-cell epitopes
in *Bordetella pertussis*.

> **Status:** manuscript in preparation. Results, benchmarking figures and
> supplementary tables are not included in this repository and will be released
> with the publication.

---

## Overview

The pipeline moves from publicly available genomes to a prioritised set of
candidate epitopes. At each stage, alternative tools were compared against
reference annotations and experimental data so that method selection is
documented rather than assumed.

| Stage | What it does | Main tools |
|---|---|---|
| 1. Genome collection | Retrieval of *B. pertussis* assemblies | NCBI |
| 2. Annotation and pangenome | Gene calling and pangenome reconstruction | Prokka, PGAP, Panaroo, Roary |
| 3. Conserved gene families | Selection of core and soft-core families, with quality control on sequences and family representation | custom R scripts |
| 4. Protein characterisation | Signal peptide and transmembrane topology prediction, benchmarked against reference annotations | SignalP, Signal-3L, TOPCONS2, DeepTMHMM, UniProtKB |
| 5. Conservation and peptide generation | Alignment of protein families and extraction of conserved regions | custom R scripts |
| 6. HLA binding prediction | Class I and class II binding prediction, compared against experimentally validated epitopes | NetMHCpan, MHCflurry, NetMHCIIpan, MixMHC2pred, IEDB |
| 7. Population-level prioritisation | Scoring of candidates using HLA allele frequencies from South American populations | custom R scripts |

Candidate peptides with a positive match against the human proteome are
excluded (BLASTP-short). Benchmarking comparisons use reference annotations
from UniProtKB and experimental epitopes from IEDB.

---

## Repository structure

```
.
├── data/         # Reference inputs (HLA allele list, mhcflurry scan command)
├── scripts/      # Analysis scripts, numbered by pipeline order
└── README.md
```

Scripts in `scripts/` are prefixed with a number so that the order of the
pipeline is readable from the file listing: `01`–`03` cover the pangenome,
`04`–`12` the protein characterisation benchmark, and `13`–`15` the epitope
prediction and population coverage steps.

---

## Installation

Install the R dependencies with the following:

``` r
# Install CRAN packages
install.packages("tidyverse")
install.packages("readxl")
install.packages("openxlsx")
install.packages("writexl")
install.packages("ggpubr")
install.packages("ggrepel")
install.packages("patchwork")
install.packages("zoo")
install.packages("RColorBrewer")
install.packages("scales")

# Install Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("Biostrings")
```

External tools are installed separately and run outside R: Prokka, Panaroo,
BLAST+ and MHCflurry. Topology and signal peptide predictions were obtained
from the DeepTMHMM, TOPCONS2 and SignalP web servers; HLA binding predictions
from NetMHCpan, NetMHCIIpan and MixMHC2pred.

---

## Usage

Scripts expect to be run from the repository root and read their inputs from
`data/`:

``` bash
Rscript scripts/01_pangenome_panaroo.R
```

Each stage consumes the output of the previous one. Large intermediate files
(genome assemblies, alignments, raw prediction output) are not tracked in this
repository.

---

## Developed by

- BigMind Lab — https://github.com/BigMindLab

---

## Citation

A citation will be added once the manuscript is available.

## Contact

https://github.com/BigMindLab
