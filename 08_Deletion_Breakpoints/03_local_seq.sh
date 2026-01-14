#!/bin/bash

# Get the sequence around the deletion breakpoints from PAV calls for 16p12.1 deletion samples

export PATH=/path/to/bcftools-1.12:$PATH

# Input and output
SAMPLES=/path/to/deleiton/sample/list.txt
PAV_CALLS=/path/to/parsed/PAV/16p12.1/deletion/calls.txt
ASM_DIR=/path/to/assembly/directory
REF=/path/to/chm13/reference.fa

OUTPUT_DIR=/path/to/output/directory

BEDTOOLS=/data7/software/bedtools/bedtools2/bin/

mkdir -p $OUTPUT_DIR

# Extract 16p12.1 deletion calls by sample
while read line
do
	SAMPLE=`echo $line | cut -f 1 -d ' '`
	echo $SAMPLE

	# Extract FASTA of upstream and downstream sequence
	CHROM=`grep $SAMPLE $PAV_CALLS | cut -f 5 | cut -f 1 -d ':'`
	POS=`grep $SAMPLE $PAV_CALLS | cut -f 5 | cut -f 2 -d ':' | cut -f 1 -d '-'`

	echo -e "$CHROM\t$(( $POS - 50 ))\t$POS\tUpstream" > upstream.bed
	echo -e "$CHROM\t$POS\t$(( $POS + 50 ))\tDownstream" > downstream.bed
	
	HAP=`echo $line | cut -f 2 -d ' '`
	$BEDTOOLS/bedtools getfasta -fi $ASM_DIR/$SAMPLE/$HAP.fa -bed upstream.bed -nameOnly > $OUTPUT_DIR/$SAMPLE.local_seq.fa
	$BEDTOOLS/bedtools getfasta -fi $ASM_DIR/$SAMPLE/$HAP.fa -bed downstream.bed -nameOnly >> $OUTPUT_DIR/$SAMPLE.local_seq.fa

	rm *stream.bed

	# Get sequence of CHM13 around breakpoints
	START=`grep $SAMPLE $PAV_CALLS | cut -f 3`
	END=`grep $SAMPLE $PAV_CALLS | cut -f 4`

	echo -e "CP068262.2\t$START\t$(( $START + 50 ))\tDeletion_start" > del_start.bed
	echo -e "CP068262.2\t$(( $END - 50 ))\t$END\tDeletion_end" > del_end.bed

	$BEDTOOLS/bedtools getfasta -fi $REF -bed del_start.bed -nameOnly >> $OUTPUT_DIR/$SAMPLE.local_seq.fa
	$BEDTOOLS/bedtools getfasta -fi $REF -bed del_end.bed -nameOnly >> $OUTPUT_DIR/$SAMPLE.local_seq.fa

done < $SAMPLES
