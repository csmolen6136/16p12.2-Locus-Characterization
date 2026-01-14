#!/bin/bash

# Identify INV from PAV output

# Input and output
PAV_DIR=/path/to/output/PAV/calls # From PAV run on 16p12.2 loci
ASM_LIST=assemblies.tsv
OUTDIR=/path/to/output/directory

export PATH=/path/to/bcftools-1.12:$PATH

# Make output directory
mkdir -p $OUTDIR

# Save a header line
echo `date`: Adding header
SAMP_1=`cut -f 1 $ASM_LIST | head -n 2 | tail -n 1`
BED=$PAV_DIR/results/$SAMP_1/bed_hap/pass/phased/sv_inv.bed.gz

gunzip -c $BED | head -n 1 > $OUTDIR/Inversion_16p12.bed

# Save calls from all samples
echo `date`: Compiling calls
while read line
do
	samp=`echo $line | cut -f 1 -d ' '`

	BED=$PAV_DIR/results/$samp/bed_hap/pass/phased/sv_inv.bed.gz
	gunzip -c $BED | tail -n+2 >> $OUTDIR/Inversion_16p12.bed

done < $ASM_LIST

