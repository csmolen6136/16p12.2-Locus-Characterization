#!/bin/bash

# Create an MSA for each duplicon unit across species using MAFFT
# Run once per duplicon


DUP="D1"
echo Processing $DUP

# Input and output
GENOMES=/path/to/primate_genomes.list # A file with two columns - the species name and genome location
PAF_DIR=/path/to/alignment/directory/WG_Mapping

OUTPUT_DIR=/path/to/output/directory/Species_MSA/$DUP

# Tools
BEDTOOLS=/path/to/bedtools2/bin/

mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# Extract FASTA sequence of mapped duplicons
echo `date`: Extracting FASTA
for i in {1..8}
do
    SPEC=`head -n $i $GENOMES | tail -n 1 | cut -f 1`
    GENOME=`head -n $i $GENOMES | tail -n 1 | cut -f 2`

    echo $SPEC

    PAF=$PAF_DIR/$SPEC/$SPEC.Duplicons.paf

    # Get only mappings where 50% of the duplicon mapped
    grep -P "$DUP\t" $PAF | nl -n ln | awk '{OFS="\t"} $12 >= 0.5 * $3 { print $7, $9, $10, $6, $1 }' > $SPEC.$DUP.bed

    # Extract FASTA
    grep -P "\+\t" $SPEC.$DUP.bed | cut -f 1-3,5 > pos.bed
    grep -P "\-\t" $SPEC.$DUP.bed | cut -f 1-3,5 > neg.bed

    $BEDTOOLS/bedtools getfasta -fi $GENOME -bed pos.bed -nameOnly | fold -w 100 | sed "s/>/>${SPEC}_${DUP}_/" > $SPEC.$DUP.fa
    $BEDTOOLS/bedtools getfasta -fi $GENOME -bed neg.bed -nameOnly | tr ACGTacgt TGCAtgca | awk '{ if ($0 !~ /^>/) { for (i=length; i>0; i--) printf "%s", substr($0,i,1); print "" } else print }' | fold -w 100 | sed "s/>/>${SPEC}_${DUP}_/" >> $SPEC.$DUP.fa

    rm pos.bed
    rm neg.bed

done

# Compile into single FASTA
echo `date`: Compiling FASTA
cat *.$DUP.fa > $DUP.primate.fa

# Make MSA
echo `date`: Starting MAFFT
mafft --auto --thread 32 $DUP.primate.fa > $DUP.primate.MSA.fa

