#!/bin/bash

# Make pangenome graph for inversion haplotypes and CHM13

# Input and output
OUTPUT_DIR=/path/to/output/directory/Pangenome_Graph
T2T_LOCUS=/path/to/CHM13/16p12.2/locus.fa
INV_LOCI=/path/to/list/of/inverted/loci/INV_loci.list

SAMTOOLS=/path/to/samtools-1.19.2

mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

mkdir -p PGGB_tmp

# Gather sequences
echo `date`: Beginning FASTA compilation

echo \>CHM13#1#16p12 > INV_loci.fa
tail -n+2 $T2T_LOCUS >> INV_loci.fa
echo $'\n' >> INV_loci.fa

while read line
do
	SAMPLE=`echo $line | cut -f 1 -d ' '`
	LOCUS=`echo $line | cut -f 2 -d ' '`
	echo \>$SAMPLE#16p12 >> INV_loci.fa
	tail -n+2 $LOCUS >> INV_loci.fa
	echo $'\n' >> INV_loci.fa
done < $INV_LOCI

# Compress and index
bgzip -c INV_loci.fa > INV_loci.fa.gz
$SAMTOOLS/samtools faidx INV_loci.fa.gz

# Run PGGB
echo `date`: Running PGGB
pggb -i INV_loci.fa.gz \
	-o PGGB_output \
	-D PGGB_tmp \
	-t 32 \
	-p 99.9 \
	-s 1k 

# Create step index
echo `date`: Building step index
OG_FILE=`find PGGB_output -name "*.final.og"`
odgi stepindex -i $OG_FILE

# Untangle genome
echo `date`: Untangling pangenome
odgi untangle -i $OG_FILE -a $OG_FILE.stpidx -r CHM13#1#16p12 -m 1000 -t 32 -n 1 -P > Untangled_INV.bedpe


