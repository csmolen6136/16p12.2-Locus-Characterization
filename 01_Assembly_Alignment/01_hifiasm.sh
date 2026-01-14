#!/bin/bash

# Create haplotype phased assemblies from HiFi reads
# This step is run separately for all samples

# Load tools
YAK=/path/to/yak
HIFIASM=/path/to/hifiasm

# Inputs and outputs
SAMPLE=SAMPLE_ID
FATHER=FATHER_ID # ID is 0 when paternal sample is not available
MOTHER=MOTHER_ID # ID is 0 when maternal sample is not available

FA=/path/to/proband/reads.fastq.gz
FATHER_FA=/path/to/father/reads.fastq.gz
MOTHER_FA=/path/to/mother/reads.fastq.gz

WORKDIR=/path/to/output_dir/$SAMPLE

# Navigate to working dir
mkdir -p $WORKDIR
cd $WORKDIR

# Check if parental data available
if [[ "$FATHER" == "0" || "$MOTHER" == "0" ]]
then
	echo "Not a trio - proceeding with singleton assembly"

	# Phased assembly
	echo "Beginning assembly"
	$HIFIASM/hifiasm -o $SAMPLE.asm -t 32 $FA

	# Convert GFA to FASTA
	awk '/^S/{print ">"$2;print $3}' $SAMPLE.asm.bp.hap1.p_ctg.gfa > $SAMPLE.hap1.fa
	awk '/^S/{print ">"$2;print $3}' $SAMPLE.asm.bp.hap2.p_ctg.gfa > $SAMPLE.hap2.fa

else
	echo "Trio detected - proceeding with trio phased assembly"

	# Count parental kmers with yak
	echo "Counting parental kmers with yak"
	$YAK/yak count -k31 -b37 -t16 -o pat.yak $FATHER_FA &
	$YAK/yak count -k31 -b37 -t16 -o mat.yak $MOTHER_FA &
	wait

	# Phased assembly
	echo "Beginning assembly"
	$HIFIASM/hifiasm -o $SAMPLE.asm -t 32 -1 pat.yak -2 mat.yak $FA

	# Convert GFA to FASTA
	awk '/^S/{print ">"$2;print $3}' $SAMPLE.asm.dip.hap1.p_ctg.gfa > $SAMPLE.hap1.fa
	awk '/^S/{print ">"$2;print $3}' $SAMPLE.asm.dip.hap2.p_ctg.gfa > $SAMPLE.hap2.fa

	# Evaluate assembly
	echo "Evaluating assembly"
	$YAK/yak trioeval -t16 pat.yak mat.yak $SAMPLE.hap1.fa > hap1_eval.txt &
	$YAK/yak trioeval -t16 pat.yak mat.yak $SAMPLE.hap2.fa > hap2_eval.txt &
	wait
fi

