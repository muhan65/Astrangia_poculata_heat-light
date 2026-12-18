# Astrangia_poculata_heat-light
This repository contains the data and code associated with the manuscript: Chen et al. (2026) Light environment leads to divergent thermal responses across symbiotic states in the facultative stony coral Astrangia poculata.

## Organization
This repository is organized into three folders: scripts, data, and figures.

The scripts folder contains all code used for data processing, analysis, and figure generation. This includes scripts for:
1. Physiological analyses (Apoculata_Physiology.R)
2. Tag-seq read mapping and clone check by calling SNPs (Apoculata_Reads_Processing_HowTo.txt)
3. Gene expression analyses (Apoculata_DESeq.R, Apoculata_DEGs.R, Apoculata_Baseline.R, Apoculata_Main Effects.R, Apoculata_Interactions.R, Apoculata_WGCNA.R, Apoculata_WGCNA_Modules.R, GO_MWU.R).

Each script includes comments at the beginning describing its role in the workflow, and all required R functions are included within the scripts folder.

The data folder contains all input files required to run the analyses. All raw sequencing data are deposited in NCBI's SRA (BioProject PRJNA1472096).

The figures folder includes all final figures presented in the manuscript, along with supplementary figures.
