#!/bin/bash

# Create an MSA for each duplicon unit using MAFFT
# Run separately for each unit
DUP="D1"
echo Processing $DUP

# Input and output
DUPLICONS=/path/to/CHM13/duplicons/Duplicons.csv
FASTA=/path/to/PGGB/input/fasta/All_blocks.fa

OUTPUT_DIR=/path/to/output/directory/$DUP

# Tools
BEDTOOLS=/path/to/bedtools2/bin/

mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# Extract locations of CHM13 duplicons
echo `date`: Extracting duplicon sequences
grep "$DUP$" $DUPLICONS | grep "+" | cut -f 1-3 -d "," | sed "s/,/\t/g" > $DUP.pos.bed
grep "$DUP$" $DUPLICONS | grep "-" | cut -f 1-3 -d "," | sed "s/,/\t/g" > $DUP.neg.bed
$BEDTOOLS/bedtools getfasta -fi $FASTA -bed $DUP.pos.bed | fold -w 100 > $DUP.fa
$BEDTOOLS/bedtools getfasta -fi $FASTA -bed $DUP.neg.bed | tr ACGTacgt TGCAtgca | awk '{ if ($0 !~ /^>/) { for (i=length; i>0; i--) printf "%s", substr($0,i,1); print "" } else print }' | fold -w 100 >> $DUP.fa

# Make MSA
echo `date`: Starting MAFFT
mafft --auto --thread 32 $DUP.fa > $DUP.MSA.fa

