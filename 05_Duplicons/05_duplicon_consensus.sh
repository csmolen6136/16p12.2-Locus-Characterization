#!/bin/bash

# Inputs and outputs
OUTPUT_DIR=/path/to/MSA/directory

# Use EMBOSS CONS to create consensus sequences from each duplicon
for i in {1..11}
do
    DUP=D$i
    echo $DUP

    cd $OUTPUT_DIR/$DUP
    cons -sequence $DUP.gapmin.fa -outseq $DUP.CONS.out.fa

    echo ">"$DUP > $DUP.consensus.fa
    tail -n+2 $DUP.CONS.out.fa >> $DUP.consensus.fa

done

# Compile all consensus sequences into a single FASTA
cd ..
cat D*/D*.consensus.fa > Duplicons.consensus.fa
