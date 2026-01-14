#!/bin/bash

# Align FASTQ reads to CHM13
# Run this step separately on each sample

# Inputs and outputs
filename=/path/to/input/reads.fastq.gz
samplename=SAMPLE_ID

OUTPUT_DIR=/path/to/output/directory

REF=/path/to/CHM13/reference.fa

WINNOWMAP=/path/to/Winnowmap-2.03

# Identify the highest frequency k-mers in the reference (only needs to be done once per reference)
echo Finding kmers at `date`
$WINNOWMAP/bin/meryl count k=15 output $OUTPUT_DIR/merylDB $REF
$WINNOWMAP/bin/meryl print greater-than distinct=0.9998 $OUTPUT_DIR/merylDB > $OUTPUT_DIR/repetitive_k15.txt

# Command is for PacBio HiFi
echo Begin mapping at `date`
$WINNOWMAP/bin/winnowmap \
	-W $OUTPUT_DIR/repetitive_k15.txt \
	-ax map-pb $REF \
	$filename > $OUTPUT_DIR/$samplename.sam

# Compress output
echo Begin compression at `date`
samtools sort $OUTPUT_DIR/$samplename.sam -o $OUTPUT_DIR/$samplename.bam
samtools index $OUTPUT_DIR/$samplename.bam

