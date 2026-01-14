#!/bin/bash

# Filter PAV calls to identify heterozygous variants in 16p12 parents of origin

# Input and output
INPUT_DIR=/path/to/PAV/output/directory
LR_DIR=/path/to/LRphase/output/directory
OUTPUT_DIR=/path/to/output/directory
PRO_SAMPS=/path/to/list/of/proband/samples.list

export PATH=/path/to/bcftools-1.12:$PATH
export PATH=/path/to/samtools-1.19.2:$PATH

while read line
do
	pro=`echo $line | cut -f 1 -d ' '`
	samp=`echo $line | cut -f 2 -d ' '`
	hap=`echo $line | cut -f 3 -d ' '`

	echo `date` $samp
	mkdir -p $OUTPUT_DIR/$pro
	cd $OUTPUT_DIR/$pro

	VCF=$INPUT_DIR/$samp.vcf.gz
	LR_BAM=$LR_DIR/$pro/$pro.combined_phasing_results.bam

	# Extract heterozygous sites
	bcftools view -i 'GT="het"' -r 'CP068262.2:21000000-23500000' $VCF | bgzip > $samp.het.vcf.gz
	tabix -p vcf $samp.het.vcf.gz

	# Gather haplotype annotation
	echo -e '##FORMAT=<ID=PS,Number=2,Type=Integer,Description="Phase set">' >> header_lines.txt
	echo $pro > samples.txt
	bcftools query -f '%CHROM\t%POS\t%HAP\n' $samp.het.vcf.gz | sed 's/h//g' | bgzip > $samp.hap_info.txt.gz
	tabix -s1 -b2 -e2 $samp.hap_info.txt.gz
	bcftools annotate -a $samp.hap_info.txt.gz -h header_lines.txt -c CHROM,POS,FORMAT/PS $samp.het.vcf.gz | bcftools reheader -s samples.txt | bgzip > $pro.origin.phased.vcf.gz
	tabix -p vcf $pro.origin.phased.vcf.gz

	rm header_lines.txt
	rm samples.txt

	# Extract reads in proband assigned to parental haplotypes
	samtools sort $LR_BAM | samtools view -d HP:$hap - -b -o $pro.origin_reads.bam
	samtools index $pro.origin_reads.bam

done < $PRO_SAMPS

