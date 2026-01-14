#!/bin/bash

# Assign identified SD blocks in each sample to blocks from T2T
# This step will be run separately on each 16p12.2 locus extracted in 01_Identify_Region

# Input and output
SAMP=NAME_OF_SAMPLE
HAP=HAPLOTYPE_NAME
SAMPLE=$SAMP.$HAP
LOCUS=/path/to/output/directory/Subset_ROI/$SAMP/$SAMPLE.16p12.fa

OUTPUT_DIR=/path/to/output/directory/SD_blocks/Self_Alignment/$SAMPLE
T2T_SD=/path/to/CHM13/SD/blocks.fa # Use output of script 02_sd2fasta.sh

MINIMAP2=/path/to/minimap2/v2.30
BEDTOOLS=/path/to/bedtools2
SAMTOOLS=/path/to/samtools-1.19.2 
MASH=/path/to/mash/v2.3

PAF_FILTER=helper_scripts/parse_paf.R
ALN_FILTER=helper_scripts/parse_SD_aln.py
PARSE_MASH=helper_scripts/mash_parse.py
CHECK_ASN=helper_scripts/check_assignments.py

# Make output directory and move
mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# Align haplotype to itself
echo `date`: Beginning alignment
$MINIMAP2/minimap2 \
	-t 4 \
	-DP \
	-k 19 \
	-w 19 \
	-m 200 \
	-c \
	--eqx \
	$LOCUS $LOCUS > $SAMPLE.self.aln.paf

# Filter alignments
echo `date`: Filtering alignments
Rscript $PAF_FILTER $SAMPLE.self.aln.paf $SAMPLE.self.aln.filtered.paf $SAMPLE.SD_blocks.bed

# Subset blocks
echo `date`: Subsetting FASTA
$BEDTOOLS/bedtools getfasta -fi $LOCUS -bed $SAMPLE.SD_blocks.bed | fold -w 100 > $SAMPLE.SD_blocks.fa

# Align blocks to T2T to get identity
echo `date`: Mapping to T2T
$MINIMAP2/minimap2 \
	-t 4 \
	-x map-hifi \
	-a \
	$SAMPLE.SD_blocks.fa $T2T_SD > $SAMPLE.SD.aln.sam

# Remove low-quality alignments
echo `date`: Filtering alignments
$SAMTOOLS/samtools view -F 2308 -q 20 -h $SAMPLE.SD.aln.sam > $SAMPLE.SD.aln.filtered.sam

# Parse block alignments
echo `date`: Parsing alignments
python $ALN_FILTER $SAMPLE.SD.aln.filtered.sam $SAMPLE.SD_blocks.bed $SAMPLE.SD.aln.sam $SAMPLE.SD.assigned.aln.bed

# Calculate distances using MASH
echo `date`: Assigning SDs by sequence similarity
cat $SAMPLE.SD_blocks.fa > $SAMPLE.T2T.SD.fa
cat $T2T_SD >> $SAMPLE.T2T.SD.fa

$MASH/mash triangle $SAMPLE.T2T.SD.fa > $SAMPLE.T2T.mash_triangle.txt
python $PARSE_MASH $SAMPLE.T2T.mash_triangle.txt $SAMPLE.SD.assigned.sim.bed

# Check for concordance across methods
# Use agreement of 2/3 methods
# If no two methods agree - flag for manual review
echo `date`: Checking cross-method results
python $CHECK_ASN $SAMPLE.SD.assigned.aln.bed $SAMPLE.SD.assigned.sim.bed $SAMPLE.SD.assigned.bed $SAMPLE

