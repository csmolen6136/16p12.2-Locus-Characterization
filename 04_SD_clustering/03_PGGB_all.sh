#!/bin/bash

# Make a pangenome graph for sequences from each SD block

# Input and output
INPUT_DIR=/path/to/input/directory/Pangenome_Graph/By_Block # Output directory from script 01_PGGB.sh
T2T_SD=/path/to/CHM13/SD/blocks.fa
OUTPUT_DIR=/path/to/output/directory/Pangenome_Graph/All_blocks

BEDTOOLS=/path/to/bedtools2/bin/
SAMTOOLS=/path/to/samtools-1.19.2

mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

mkdir -p PGGB_tmp

# Gather sequences for all samples for region
echo `date`: Beginning FASTA compilation
cat $INPUT_DIR/BP*/BP*_sequences.fa > All_blocks.fa

# Add T2T blocks
sed 's/BP1::CP068262.2:21277817-21797731/T2T#1#BP1/' $T2T_SD > t2t.tmp
sed -i 's/BP2::CP068262.2:22280072-22487895/T2T#1#BP2/' t2t.tmp
sed -i 's/BP3::CP068262.2:22633819-22977140/T2T#1#BP3/' t2t.tmp

cat t2t.tmp >> All_blocks.fa
rm t2t.tmp

# Compress and index
bgzip -c All_blocks.fa > All_blocks.fa.gz
$SAMTOOLS/samtools faidx All_blocks.fa.gz

# Run PGGB
echo `date`: Running PGGB
pggb -i All_blocks.fa.gz \
	-o PGGB_output \
	-D PGGB_tmp \
	-t 32 \
	-p 99.9 \
	-s 1k

# Calculate sequence similarity using ODGI
echo `date`: Calculating similarity
OG_FILE=`find PGGB_output/ -name "*.og"`
odgi similarity -i $OG_FILE -t 16 -d -P > odgi_similarity.tsv
 