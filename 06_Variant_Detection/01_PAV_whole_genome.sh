#!/bin/bash

# Call variants in assembled 16p12.1 deletion family genomes using PAV

# Inputs and outputs
PAV_IMAGE=/path/to/singularity/image/for/pav_2.4.6.sif
REF_LOC=/path/to/chm13/reference/directory
ASSEMBLY_LOC=/path/to/input/assembly/directory

ASSEMBLIES=/path/to/assemblies.tsv # See example in files/assemblies.tsv

OUTPUT_DIR=/path./to/output/directory

# Make output directory
mkdir -p $OUTPUT_DIR
cp files/config.json $OUTPUT_DIR
cp $ASSEMBLIES $OUTPUT_DIR
cd $OUTPUT_DIR

# Run PAV using singularity
singularity run -H $OUTPUT_DIR:/data -B "$(pwd):$(pwd)" -B $OUTPUT_DIR:/data -B $REF_LOC:/ref -B $ASSEMBLY_LOC:/assembly $PAV_IMAGE -c 64 --nt

