#!/bin/bash

# Map the duplicon consensus sequences to human haplotypes
# Run this step once for each sample

# Get sample
SAMPLE="Sample_ID"
HAP="Sample_ID.Haplotype_ID"

# Input and output
LOCUS=/path/to//Subset_ROI/$SAMPLE/$HAP.16p12.fa
DUPLICON_FASTA=/path/to/MSA/Duplicons.consensus.fa
OUTPUT_DIR=/path/to/output/directory/$HAP

mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

MINIMAP2=/paht/to/minimap2-2.30_x64-linux

# Map HORs to locus
echo `date`: Beginning mapping
$MINIMAP2/minimap2 \
	-t 8 \
	-cx asm20 \
    -p 0.5 \
    --eqx \
	$LOCUS $DUPLICON_FASTA > $HAP.Duplicons.paf

