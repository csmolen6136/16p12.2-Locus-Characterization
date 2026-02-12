#!/bin/bash

# Construct evolutionary tree with IQ-TREE
# Run once per duplicon

DUP="D1"

# Input and output
MSA=/path/to/MSA/diretcory/Species_MSA/$DUP/$DUP.primate.MSA.fa
OUTPUT_DIR=/path/to/output/directory/IQtree/$DUP

TRIMAL=/path/to/trimal/source/

mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# Copy file to local directory
cp $MSA .

# Trim with trimAl
echo `date`: Trimming with trimAl
$TRIMAL/trimal -in $DUP.primate.MSA.fa -out $DUP.trimmed.MSA.fa -automated1

# Extract outgroup sequences
# Will be Macaque -> Siamang -> Orangutan, in that order
echo `date`: Finding outgroups
grep ">Macaque" $DUP.trimmed.MSA.fa > outgroups.list
if [[ $( wc -l <outgroups.list ) -eq 0 ]]
then
    grep ">Siamang" $DUP.trimmed.MSA.fa > outgroups.list
fi
if [[ $( wc -l <outgroups.list ) -eq 0 ]]
then
    grep ">Orangutan" $DUP.trimmed.MSA.fa > outgroups.list
fi
OUTGROUPS=`paste -s -d, outgroups.list | sed 's/>//g'`

echo Identified outgroups: $OUTGROUPS

# Run IQ-TREE
echo `date`: Starting IQ-TREE
iqtree -s $DUP.trimmed.MSA.fa -T AUTO -m MFP -alrt 1000 -bb 1000 -o $OUTGROUPS --runs 5

