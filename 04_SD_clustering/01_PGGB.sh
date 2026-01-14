#!/bin/bash

# Make a pangenome graph for sequences from each SD block using PGGB
# and calculate the distance between all pairs of sequences using PDGI
# Run this step separately for each SD block (BP1, BP2, BP3)

# Input and output
BLOCK=BP1 # Change for BP2 and BP3

OUTPUT_DIR=/path/to/output/directory/Pangenome_Graph/By_Block/$BLOCK
BLOCK_BEDS=/path/to/output/directory/Pangenome_Graph/By_Block/${BLOCK}_coord.txt # See example file EXAMPLE_BP1_coord.txt for the data this file should contain

BEDTOOLS=/path/to/bedtools2
SAMTOOLS=/path/to/samtools-1.19.2 

mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

mkdir -p PGGB_tmp

# Gather sequences for all samples for region
echo `date`: Beginning FASTA compilation
touch ${BLOCK}_sequences.fa
while read line;
do
	SAMPLE=`echo $line | cut -f 1 -d ' '`
	FASTA=`echo $line | cut -f 2 -d ' '`
	CHROM=`echo $line | cut -f 3 -d ' '`
	START=`echo $line | cut -f 4 -d ' '`
	END=`echo $line | cut -f 5 -d ' '`
	NAME=`echo $line | cut -f 6 -d ' '`
	
	# Make header for FASTA
	echo \>$NAME >> ${BLOCK}_sequences.fa

	# Save coordinates as temp BED
	echo -e "$CHROM\t$START\t$END" > tmp.bed

	# Use BEDtools to parse FASTA
	$BEDTOOLS/bedtools getfasta -fi $FASTA -bed tmp.bed | fold -w 100 | tail -n+2 >> ${BLOCK}_sequences.fa

	rm tmp.bed
done < $BLOCK_BEDS

# Compress and index
bgzip -c ${BLOCK}_sequences.fa > ${BLOCK}_sequences.fa.gz
$SAMTOOLS/samtools faidx ${BLOCK}_sequences.fa.gz

# Run PGGB
echo `date`: Running PGGB
pggb -i ${BLOCK}_sequences.fa.gz \
	-o ${BLOCK}_PGGB_output \
	-D PGGB_tmp \
	-t 32 \
	-p 99.9 \
	-s 1k 

# Get similarity scores by block
echo `date`: Calculating similarity
OG_FILE=`find ${BLOCK}_PGGB_output/ -name "*.og"`
odgi similarity -i $OG_FILE -t 16 -d -P > $BLOCK.odgi_similarity.tsv
