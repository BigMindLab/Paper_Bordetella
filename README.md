# Paper_Bordetella

Immunoinformatics profiling of *Bordetella pertussis*.

This repository contains the code used to build and evaluate a computational
pipeline for the identification and prioritisation of conserved T-cell epitopes
in *Bordetella pertussis*.

> **Status:** manuscript in preparation. Results, benchmarking figures and
> supplementary tables are not included in this repository and will be released
> with the publication.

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

## Repository structure

```
.
├── data/                      # Reference inputs (HLA allele lists, tool configs)
├── 01_pangenome/              # Pangenome reconstruction and family selection
├── 02_benchmark_topology/     # Signal peptide and transmembrane benchmarking
├── 03_epitope_prediction/     # Binding prediction, filtering and coverage
└── README.md
```

## Requirements

**R** (≥ 4.2) with:

```r
install.packages(c("tidyverse", "readxl", "openxlsx", "writexl",
                   "ggpubr", "ggrepel", "patchwork", "zoo",
                   "RColorBrewer", "scales"))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("Biostrings")
```

**External tools**, installed separately and run outside R: Prokka, Panaroo,
BLAST+, MHCflurry. Topology and signal peptide predictions were obtained from
the DeepTMHMM, TOPCONS2 and SignalP web servers; HLA binding predictions from
NetMHCpan, NetMHCIIpan and MixMHC2pred.

## Usage

Scripts expect to be run from the repository root and read their inputs from
`data/`. Each stage is independent and consumes the output of the previous one.

```bash
Rscript 01_pangenome/panaroo_gene_interes.R
```

Large intermediate files (genome assemblies, alignments, raw prediction output)
are not tracked in this repository.

## Citation

A citation will be added once the manuscript is available.

## Contact

BigMind Lab — https://github.com/BigMindLab
