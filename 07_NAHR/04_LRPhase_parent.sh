#!/bin/bash

# Assign proband reads to each haplotype in the parent of origin
# Run once for each proband

# Input and output
SAMPLE=SAMPLE_ID

IN_DIR=/path/to/input/directory/$SAMPLE # Use output directory from script 03_parent_filter.sh
REF=/path/to/CHM13/reference.fa
OUTPUT_DIR=/path/to/output/directory/$SAMPLE

mkdir -p $OUTPUT_DIR

# Run LRPhase
echo `date`: Running LRphase
LRphase phasing -v $IN_DIR/$SAMPLE.origin.phased.vcf.gz -i $IN_DIR/$SAMPLE.origin_reads.bam -s $SAMPLE -r $REF -A T2T -t 16 -O combined -o $OUTPUT_DIR

