import pandas as pd
import numpy as np

# Gather duplicons mapped to the 16p12.2 syntenic region in all primates

# Inputs and outputs
MAP_DIR="/path/to/alignment/directory/WG_Mapping"
BED_DIR="/path/to/16p12.2/syntenic/region/directory/Subset_ROI"
OUTPUT_DUPS="/path/to/output/directory/Primate_16p12_duplicons.csv"

species=['T2T', 'Bonobo', 'Chimpanzee', 'Gorilla', 'Orangutan_B', 'Orangutan_S', 'Siamang', 'Macaque']
duplicons=[f'D{i}' for i in range(1, 12)]

# Load data and assign duplicons to blocks
df=pd.DataFrame()
for spec in species:
	# Load duplicons
	dups=pd.read_csv(f'{MAP_DIR}/{spec}/{spec}.Duplicons.paf', sep='\t', header=None,
						names=['query', 'query_len', 'qstart', 'qend', 'strand',
								'target', 'target_len', 'tstart', 'tend', 'nres', 'block_len', 'mapq']+[f'opt{i}' for i in range(20)])
	dups=dups[dups.nres>=(0.5*dups.query_len)]
	dups['Species']=spec
	dups=dups[['Species', 'query', 'tstart', 'tend', 'strand']]
	dups.columns=['Species', 'Duplicon', 'Start', 'End', 'Strand']

	# Adjust positions relative to the 16p12.2 syntenic region
	if spec=='T2T':
		chrom='CP068262.2'
		start=21000000
		end=23500000
	else:
		with open(f'{BED_DIR}/{spec}/{spec}.16p12_locus.2.bed', 'r') as bedfile:
			line=bedfile.readlines()[0]
			chrom, start, end = line.split('\t')
			start=int(start)
			end=int(end)
	
	dups=dups[(dups.Start>=start) & (dups.End<=end)]
	dups.Start=dups.Start-start
	dups.End=dups.End-start

	df=pd.concat([df, dups])

# Add colors
df['Color']=df.Duplicon.map({'D1':'#d82927', 'D2':'#e8b87b', 'D3':'#c9d82b', 'D4':'#a8d37c', 'D5':'#59ba47', 'D6':'#8dd0bf',
							 	'D7':'#27a8d7', 'D8':'#808ec7', 'D9':'#624ea0', 'D10':'#c282b8', 'D11':'#d82687'})

# Save
df.to_csv(OUTPUT_DUPS, index=False)
