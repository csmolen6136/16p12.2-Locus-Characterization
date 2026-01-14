#!/bin/bash

# Get the deletion breakpoints from PAV for 16p12.1 deletion samples

# Input and output
SAMPLE_LIST=/path/to/list/of/16p12.1/deletion/family/samples.list
PAV_DIR=/path/to/output/PAV/calls # From PAV run on 16p12.1 deletion assembled genomes
OUTPUT_DELS=/path/to/output/16p12.1/deletion/calls.txt

# Extract 16p12.1 deletion calls by sample
for i in {1..20};
do
	SAMPLE=`head -n $i $SAMPLE_LIST | tail -n 1`
	FILENAME=$PAV_DIR/$SAMPLE.vcf.gz
	QUERY='%CHROM\t%POS\t[%END]\t[%QRY_REGION]\t[%SVTYPE]\t[%SVLEN]\t[%GT]\t%ID\n'
	bcftools view -r "CP068262.2:20000000-24000000" $FILENAME | bcftools filter -i 'SVTYPE="DEL"' | bcftools filter -i 'SVLEN<-500000' | bcftools query -f $QUERY | sed "s/^/${SAMPLE}\t/" | sed "s/CP068262.2\t/chr16\t/g" >> $OUTPUT_DELS
done

