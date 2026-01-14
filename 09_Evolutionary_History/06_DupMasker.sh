#!/bin/bash

# Mask repeats with RepeatMasker and identify duplicated sequence with DupMasker
# Run once for each species

# Inputs and outputs
SPEC=SPECIES_NAME
SPEC_NAME=SPECIES_SCIENTIFIC_NAME

LOCUS=/path/to/16p12.2/loci/Subset_ROI/$SPEC/$SPEC.16p12.2.fa
OUTPUT_DIR=/path/to/output/directory/RepeatMasker/$SPEC

RM=/path/to/RepeatMasker

mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# Identify and mask repeats with RepeatMasker
echo `date`: Masking repeats with RepeatMasker
$RM/RepeatMasker -s -xsmall -e ncbi -species "$SPEC_NAME" -dir . -pa 8 $LOCUS

# Identify duplicons with DupMasker
echo `date`: Identifying repeats with DupMasker
BASE=`basename $LOCUS`
$RM/DupMasker -engine ncbi -pa 8 $BASE.masked

