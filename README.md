# 16p12.2-Locus-Characterization

# Responsitory Organization
This repository contains scripts for de novo assembly of 16p12.1 deletion family genomes, extraction of 16p12.2 loci from assembled genomes, and analysis of the extracted loci.
Files are organized into separate directories for each major step of analysis. Each directory contains its own README describing the scripts and files contained in the directory.
These directories are:
- 01_Assembly_Alignment: Scripts for de novo genome assembly and HiFi read alignment.
- 02_Identify_Region: Scripts for isolating the 16p12.2 region in assembled genomes.
- 03_SD_Blocks: Scripts for identifying SD blocks in the 16p12.2 region in CHM13 and extracted 16p12.2 loci.
- 04_SD_clustering: Scripts for clustering SD blocks across samples.
- 05_Duplicons: Scripts for identifying duplicons present in multiple copies in the 16p12.2 locus.
- 06_Variant_Detection: Scripts using PAV to identify the 16p12.1 deletion in affected families and to detect inversions in extracted 16p12.2 loci.
- 07_NAHR: Scripts for detecting recombination events in 16p12.1 deletion probands, particularly NAHR events that may have resulted in the deletion in _de novo_ probands.
- 08_Deletion_Breakpoints: Scripts for analyzing the sequence context around 16p12.1 deletion breakpoints identified by PAV.
- 09_Evolutionary_History: Scripts for analyzing the 16p12.2 syntenic region in CHM13 and multiple other ape species.
- 10_Inversions: Scripts for analyzing 16p12.2 region inversions called by PAV.

# Acknowledgements
We thank the participants in the 16p12.1 deletion project in the Girirajan lab without whom this work would not be possible. We also thank the Human Pangenome Reference Consortium (https://humanpangenome.org/) and the Human Structural Variant Consortium (https://www.hgsvc.org/) for making diverse high-quality human genomes publically available for analysis and those who provided samples for this research.
