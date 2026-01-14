#!/bin/bash

# Extract the 16p12.1 region in a haplotype-phased assembly
# Ensure the region is covered by a single contig and more than 50kb from the ends of the contig
# If entire region is inverted relative to CHM13, reverse complement sequence
# Step will be run once for every assembly

# Inputs and outputs
SAMPLE=NAME_OF_SAMPLE
HAP=HAPLOTYPE_NAME
ASM=/path/to/haplotype/assembly.fa

OUTPUT_DIR=/path/to/output/directory/Subset_ROI/$SAMPLE
REF=/path/to/chm13/t2t/reference/genome.fa # Reference genome is available here: https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_009914755.4/

MINIMAP2=/path/to/minimap2/v2.30
BEDTOOLS=/path/to/bedtools2
SAMTOOLS=/path/to/samtools-1.19.2

CHECK_PAF=helper_scripts/check_paf.py # Custom helper script for parsing PAF

# Move to working directory
mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# Map assembly to T2T ref
echo `date`: Beginning mapping
$MINIMAP2/minimap2 \
	-t 8 \
	-x asm20 \
	-secondary=no \
	-s 25000 \
	-c \
	$REF $ASM > $SAMPLE.$HAP.aln.paf

# Get PAF alignments around 16p12.1 region
echo `date`: Subsetting region
rustybam liftover \
	--bed <(printf "CP068262.2\t21000000\t23500000\n") \
	$SAMPLE.$HAP.aln.paf > $SAMPLE.$HAP.16p12.paf

# Ensure deletion region is covered by only one contig
echo `date`: Checking 16p12 contigs
NCONT=`cut -f 1 $SAMPLE.$HAP.16p12.paf | sort | uniq | wc -l`
if [[ $NCONT -gt 1 ]]
then
	echo 16p12.1 region spans $NCONT contigs - $SAMPLE $HAP failed QC
	echo Ended at `date`
	exit
fi

# Check for multiple PAF lines
# If multiple PAF lines, ensure lines represent a single contiguous sequence
# Also ensure region is present within 50kb of contig ends
echo `date`: Checking continuity of alignment
python $CHECK_PAF $SAMPLE.$HAP.16p12.paf $SAMPLE.$HAP.16p12_locus.bed

# If output BED does not exist, PAF was not a sontiguous sequence
if [ ! -f "$SAMPLE.$HAP.16p12_locus.bed" ]
then
	echo Alignment of 16p12 region is not a contiguous sequence or is too close to contig ends - $SAMPLE $HAP failed QC
	echo Ended at `date`
	exit
fi

# Extract FASTA sequence for region
echo `date`: Subsetting FASTA
echo \>$SAMPLE.$HAP.16p12_locus > $SAMPLE.$HAP.16p12.fa
# If region maps inverted, invert FASTA
UNIQ_STRANDS=`cut -f 5 $SAMPLE.$HAP.16p12.paf | sort | uniq | wc -l`
STRAND=`head -n 1 $SAMPLE.$HAP.16p12.paf | cut -f 5`
if [ "$STRAND" == "-" ] && [ $UNIQ_STRANDS -eq 1 ]
then
	echo $SAMPLE $HAP is inverted relative to T2T, flipping locus
	$BEDTOOLS/bedtools getfasta -fi $ASM -bed $SAMPLE.$HAP.16p12_locus.bed | tail -n+2 | tr -d '\n' | tr ACGTacgt TGCAtgca | rev | fold -w 100 >> $SAMPLE.$HAP.16p12.fa
else
	$BEDTOOLS/bedtools getfasta -fi $ASM -bed $SAMPLE.$HAP.16p12_locus.bed | fold -w 100 | tail -n+2 >> $SAMPLE.$HAP.16p12.fa
fi

# Index FASTA
$SAMTOOLS/samtools faidx $SAMPLE.$HAP.16p12.fa


