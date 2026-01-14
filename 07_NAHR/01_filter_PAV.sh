#!/bin/bash

# Filter PAV calls to identify heterozygous variants in 16p12 probands

# Input and output
INPUT_DIR=/path/to/PAV/output/directory
BAM_DIR=/path/to/aligned/reads/bam/files
OUTPUT_DIR=/path/to/output/directory
PRO_SAMPS=/path/to/list/of/proband/samples.list # File has three columns: Proband ID, Parent of Origin, and Deletion haplotype

export PATH=/path/to/bcftools-1.12:$PATH
export PATH=/path/to/samtools-1.19.2:$PATH

while read line
do
	samp=`echo $line | cut -f 1 -d ' '`
	echo `date` $samp
	mkdir -p $OUTPUT_DIR/$samp
	cd $OUTPUT_DIR/$samp

	VCF=$INPUT_DIR/$samp.vcf.gz
	BAM=$BAM_DIR/$samp.bam

	# Extract heterozygous sites in 16p12.2 region
	bcftools view -i 'GT="het"' -r 'CP068262.2:21000000-23500000' $VCF | bgzip > $samp.het.vcf.gz
	tabix -p vcf $samp.het.vcf.gz

	# Gather haplotype annotation
	echo -e '##FORMAT=<ID=PS,Number=2,Type=Integer,Description="Phase set">' >> header_lines.txt
	bcftools query -f '%CHROM\t%POS\t%HAP\n' $samp.het.vcf.gz | sed 's/h//g' | bgzip > $samp.hap_info.txt.gz
	tabix -s1 -b2 -e2 $samp.hap_info.txt.gz
	bcftools annotate -a $samp.hap_info.txt.gz -h header_lines.txt -c CHROM,POS,FORMAT/PS $samp.het.vcf.gz | bgzip > $samp.phased.vcf.gz
	tabix -p vcf $samp.phased.vcf.gz

	rm header_lines.txt

	# Extract reads in region
	samtools view $BAM "CP068262.2:21000000-23500000" -b -o $samp.16p12_reads.bam
	samtools index $samp.16p12_reads.bam

done < $PRO_SAMPS

