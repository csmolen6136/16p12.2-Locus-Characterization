#!/bin/bash

# Make pangenome graph for primate genomes and untangle to make dotplot

# Input and output
OUTPUT_DIR=/path/to/output/directory/Pangenome_Graph
LOCUS_DIR=/path/to/input/16p12.2/syntenic/region/directory/Subset_ROI
T2T_LOCUS=/path/to/CHM13/16p12.2/locus/T2T.16p12.fa
PRIMATE_LOCI=/path/to/list/of/primate_loci.list

SAMTOOLS=/path/to/samtools-1.19.2

mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

mkdir -p PGGB_tmp

# Gather sequences
echo `date`: Beginning FASTA compilation
while read line
do
	SPEC=`echo $line | cut -f 1 -d ' '`
	LOCUS=`echo $line | cut -f 2 -d ' '`
	echo \>$SPEC#1#16p12.2 >> Primate_16p12_loci.fa
	tail -n+2 $LOCUS >> Primate_16p12_loci.fa
done < $PRIMATE_LOCI

# Compress and index
bgzip -c Primate_16p12_loci.fa > Primate_16p12_loci.fa.gz
$SAMTOOLS/samtools faidx Primate_16p12_loci.fa.gz

# Run PGGB
echo `date`: Running PGGB
pggb -i Primate_16p12_loci.fa.gz \
	-o PGGB_output \
	-D PGGB_tmp \
	-t 32 \
	-p 95 \
	-s 1k 

# Create step index
echo `date`: Building step index
OG_FILE=`find PGGB_output/ -name "*.og"`
odgi stepindex -i $OG_FILE

# Run untangle genome
echo `date`: Untangling pangenome
odgi untangle -i $OG_FILE -a $OG_FILE.stpidx -r T2T#1#16p12.2 -m 1000 -t 32 -n 1 -P > Untangled_primate_PGG.bedpe
