#!/bin/bash

# Extract 16p12.2 syntenic region in primate species
# This step will be run once per species

# Inputs and outputs
SPEC=SPECIES_NAME
ASM=/path/to/species/reference/assembly.fa

OUTPUT_DIR=/path/to/output/directory/Subset_ROI/$SPEC
REF=/path/to/chm13/reference/genome.fa

MINIMAP2=/path/to/minimap2-2.30_x64-linux
BEDTOOLS=/path/to/bedtools2/bin/

CHECK_PAF=helper_scripts/check_paf.py

# Move to working directory
mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# Map assembly to T2T ref
echo `date`: Beginning mapping
$MINIMAP2/minimap2 \
	-t 8 \
	-x asm20 \
	-secondary=no \
	-s 25000 \
	-c \
	$REF $ASM > $SPEC.aln.paf

# Get PAF alignments around 16p12.1 region
echo `date`: Subsetting region
rustybam liftover \
	--bed <(printf "CP068262.2\t21000000\t23500000\n") \
	$SPEC.aln.paf > $SPEC.16p12.paf

# Get maximal overlapping sequence in primates
echo `date`: Collapsing alignment
python $CHECK_PAF $SPEC.16p12.paf $SPEC.16p12_locus.2.bed $SPEC

# Extract FASTA sequence for region
echo `date`: Subsetting FASTA
echo \>$SPEC.16p12_syn_locus > $SPEC.16p12.2.fa
$BEDTOOLS/bedtools getfasta -fi $ASM -bed $SPEC.16p12_locus.2.bed | fold -w 100 | tail -n+2 >> $SPEC.16p12.2.fa

echo Ended at `date`

