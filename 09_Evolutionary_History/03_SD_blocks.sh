#!/bin/bash

# Gather SD blocks from primate 16p12 loci
# Run once for each primate species

# Input and output
SPEC=SPECIES_NAME

LOCUS=/path/to/16p12.2/loci/Subset_ROI/$SPEC/$SPEC.16p12.2.fa
OUTPUT_DIR=/path/to/output/directory/Self_Alignment/$SPEC
T2T_SD=/path/to/CHM13_SD_blocks.fa

MINIMAP2=/path/to/minimap2-2.30_x64-linux
BEDTOOLS=/path/to/bedtools2/bin/
SAMTOOLS=/path/to/samtools-1.19.2

PAF_FILTER=helper_scripts/parse_paf.R

# Make output directory and move
mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# Align haplotype to itself
echo `date`: Beginning alignment
$MINIMAP2/minimap2 \
	-t 8 \
	-DP \
	-k 19 \
	-w 19 \
	-m 200 \
	-c \
	--eqx \
	$LOCUS $LOCUS > $SPEC.self.aln.paf

# Filter alignments
echo `date`: Filtering alignments
Rscript $PAF_FILTER $SPEC.self.aln.paf $SPEC.self.aln.filtered.paf $SPEC.SD_blocks.bed

# Subset blocks
echo `date`: Subsetting FASTA
$BEDTOOLS/bedtools getfasta -fi $LOCUS -bed $SPEC.SD_blocks.bed -name | fold -w 100 > $SPEC.SD_blocks.fa

