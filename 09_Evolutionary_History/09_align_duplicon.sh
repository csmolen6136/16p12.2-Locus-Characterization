#!/bin/bash

# Map the duplicons identified in humans to whole primate genomes
# Run once for each species

# Get species
SPEC=SPECIES_NAME
GENOME=/path/to/species/genome/assembly.fa

echo $SPEC

# Input and output
DUPLICON_FASTA=/path/to/duplicon/consensus/sequences/Duplicons.consensus.fa
OUTPUT_DIR=/path/to/output/directory/WG_Mapping/$SPEC

mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

MINIMAP2=/path/to/minimap2-2.30_x64-linux

# Map HORs to locus
echo `date`: Beginning mapping
$MINIMAP2/minimap2 \
	-t 8 \
	-cx asm20 \
    -p 0.5 \
    --eqx \
	$GENOME $DUPLICON_FASTA > $SPEC.Duplicons.paf

