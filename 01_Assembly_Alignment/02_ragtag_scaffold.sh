#!/bin/bash

# Scaffold genome assemblies using RagTag and the T2T CHM13 reference
# This script will be run separately on each assembly

# Inputs and outputs
SAMPLE=SAMPLE_ID

OUTPUT_DIR=/path/to/output/directory/$SAMPLE
ASSEMBLY_DIR=/paht/to/input/assembly/directory/$SAMPLE

REF=/path/to/chm13/reference/autosomes/only.fa # Use a reference with only autosomes, as different haplotypes have different sex chromosomes

mkdir -p $OUTPUT_DIR  

# Scaffold assemblies using T2T reference genome
ragtag.py scaffold -o $OUTPUT_DIR/${SAMPLE}_hap1 -t 4 $REF $ASSEMBLY_DIR/$SAMPLE.hap1.fa
ragtag.py scaffold -o $OUTPUT_DIR/${SAMPLE}_hap2 -t 4 $REF $ASSEMBLY_DIR/$SAMPLE.hap2.fa

