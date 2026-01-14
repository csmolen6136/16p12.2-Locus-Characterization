#!/bin/bash

# Map duplicons identified in humans to primate genomes
# Run once for each species

# Inputs and outputs
SPEC=SPECIES_NAME

DUP_FASTA=/dpath/to/CHM13/duplicon/fasta/Duplicon_units.fa
LOCUS=/path/to/16p12.2/loci/Subset_ROI/$SPEC/$SPEC.16p12.2.fa
OUTPUT_DIR=/path/to/ouput/directory/Duplicon_Mapping/$SPEC

MINIMAP2=/path/to/minimap2-2.30_x64-linux

mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# Map duplicons to locus
echo `date`: Beginning mapping
$MINIMAP2/minimap2 \
	-t 8 \
	-x asm20 \
	$LOCUS $DUP_FASTA > $SPEC.duplicons.paf

