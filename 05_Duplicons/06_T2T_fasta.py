import pandas as pd

# Gather HOR units in T2T 16p12 locus coordinates

# Input and output
T2T_HOR='/path/to/CHM13/duplicons/CHM13_Duplicons.csv'
T2T_BED='/path/to/CHM13/SD/blocks.bed'
OUTPUT_BED='/path/to/output/duplicon/bedfile/Duplicon_units.bed'

# Load data
df=pd.read_csv(T2T_HOR)
bed=pd.read_csv(T2T_BED, sep='\t', header=None, names=['Chr', 'Start', 'End', 'Block'])

# Keep the first positive orientation HOR unit
df=df[df.strand=='+']
df.drop_duplicates(keep='first', subset='H', inplace=True)

# Convert to 16p12 locus units
for idx, row in bed.iterrows():
	df.loc[df['ref.name'].str.contains(row.Block), 'ref.start']=df[df['ref.name'].str.contains(row.Block)]['ref.start']+row.Start-21000000
	df.loc[df['ref.name'].str.contains(row.Block), 'ref.end']=df[df['ref.name'].str.contains(row.Block)]['ref.end']+row.Start-21000000

# Save as bed file
df['Chrom']='CP068262.2:21000000-23500000'
df=df[['Chrom', 'ref.start', 'ref.end', 'H']]

df.to_csv(OUTPUT, sep='\t', header=False, index=False)


# Use bedtools to get each HOR unit FASTA
# bedtools getfasta -nameOnly -fi /path/to/CHM13/16p12.2/locus.fa -bed Duplicon_units.bed | fold -w 100 > Duplicon_units.fa
