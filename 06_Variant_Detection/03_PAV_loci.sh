#!/bin/bash

# Inputs and outputs
PAV_IMAGE=/path/to/singularity/image/for/pav_2.4.6.sif
REF=/path/to/chm13/16p12.2/locus/T2T.16p12.fa
ASSEMBLY_LOC=/path/to/input/loci/directory

ASSEMBLIES=/path/to/assemblies.tsv # See example in files/assemblies.tsv

OUTPUT_DIR=/path/to/output/directory

# Make output directory
mkdir -p $OUTPUT_DIR
cp files/config.json $OUTPUT_DIR
cp $ASSEMBLIES $OUTPUT_DIR
cd $OUTPUT_DIR

# Rename reference file
echo ">T2T_16p12" > T2T_16p12.2_region.fa
tail -n+2 $REF >> T2T_16p12.2_region.fa

# Run PAV using singularity
singularity run -H $OUTPUT_DIR:/data -B "$(pwd):$(pwd)" -B $OUTPUT_DIR:/data -B $ASSEMBLY_LOC:/assembly $PAV_IMAGE -c 64 --nt

