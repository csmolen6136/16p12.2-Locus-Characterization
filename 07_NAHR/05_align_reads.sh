#!/bin/bash

# Align haplotype-assigned reads to proband assemblies
# Run this once per proband

# Inputs and outputs
SAMPLE=SAMPLE_ID
LOCUS=/path/to/extracted/16p12.2/locus/for/sample.fa

OUTPUT_DIR=/path/to/output/directory/$SAMPLE
LR_DIR=/path/to/LRphase/parent/output/directory/$SAMPLE

MINIMAP2=/path/to/minimap2-2.30_x64-linux
BEDTOOLS=/path/to/bedtools2/bin/
SAMTOOLS=/path/to/samtools-1.19.2

mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# Extract parental haplotype assigned reads
echo `date`: Extracting assigned reads
$SAMTOOLS/samtools view -d HP:1 $LR_DIR/$SAMPLE.combined_phasing_results.bam | cut -f 1 > parent_hap1.reads.txt
$SAMTOOLS/samtools view -d HP:2 $LR_DIR/$SAMPLE.combined_phasing_results.bam | cut -f 1 > parent_hap2.reads.txt

cat parent_hap1.reads.txt > keep_reads.txt
cat parent_hap2.reads.txt >> keep_reads.txt

# Convert reads to FASTQ
echo `date`: Converting BAM to FASTQ
$SAMTOOLS/samtools view -N keep_reads.txt -h $LR_DIR/$SAMPLE.combined_phasing_results.bam | samtools sort - | samtools fastq - > assigned_reads.fastq

# Map assigned reads to assembly
echo `date`: Mapping reads
$MINIMAP2/minimap2 \
	-t 8 \
	-x map-hifi \
	--secondary=no \
	$LOCUS assigned_reads.fastq > $SAMPLE.assigned.aln.paf

