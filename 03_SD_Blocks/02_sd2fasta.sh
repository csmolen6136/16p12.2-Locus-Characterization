#!/bin/bash

# Use BEDtools to convetr SD block BED locations into FASTA

# Input and output
REF=/path/to/chm13/t2t/reference/genome.fa
BED=/path/to/input/bedfile.bed # Use output of script 01_ref_blocks.py
OUTPUT_FASTA=/path/to/output/fasta/file.fa

BEDTOOLS=/path/to/bedtools2

# Extract FASTA
$BEDTOOLS/bedtools getfasta -name -fi $REF -bed $BED | fold -w 100 > $OUTPUT_FASTA
