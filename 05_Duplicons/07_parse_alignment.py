import pandas as pd
import numpy as np

# Check the locations of duplicons in the human loci

# Inputs and outputs
SAMPLE_LIST="/path/to/list/of/samples.csv" # A file with sample_id.haplotype_id for each haplotype
MAP_DIR="/path/to/alignment/directory"
SD_DIR="/path/to/SD/block/directory"

OUTPUT_DUPS="/path/to/output/files/Human_duplicons.csv"
OUTPUT_TABLE="/path/to/output/files/Duplicon_counts.csv"

duplicons=[f'D{i}' for i in range(1, 12)]

# Load samples
samps=pd.read_csv(SAMPLE_LIST)

# Load data and assign duplicons to blocks
df=pd.DataFrame()
for idx, row in samps.iterrows():
	# Load duplicons
	dups=pd.read_csv(f'{MAP_DIR}/{row.HAP}/{row.HAP}.Duplicons.paf', sep='\t', header=None,
						names=['query', 'query_len', 'qstart', 'qend', 'strand',
								'target', 'target_len', 'tstart', 'tend', 'nres', 'block_len', 'mapq']+[f'opt{i}' for i in range(20)])
	# Restrict to those with 95% residue matches
	dups=dups[dups.nres>=(0.95*dups.query_len)]
	dups['Sample']=row.HAP
	dups=dups[['Sample', 'query', 'tstart', 'tend', 'strand']]
	dups.columns=['Sample', 'Duplicon', 'Start', 'End', 'Strand']
	dups['Block']=''

	# Load SD bed file
	try:
		bed=pd.read_csv(f'{SD_DIR}/{row.HAP}/{row.HAP}.SD.assigned.bed', sep='\t', header=None, names=['Chrom', 'Start', 'End', 'Block'])
		for idx2, row2 in bed.iterrows():
			dups.loc[(dups.Start>=row2.Start) & (dups.End<=row2.End), 'Block']=row2.Block
		df=pd.concat([df, dups])
	except Exception as e:
		print(row.HAP)
		print(e)

# Add colors
df['Color']=df.Duplicon.map({'D1':'#d82927', 'D2':'#e8b87b', 'D3':'#c9d82b', 'D4':'#a8d37c', 'D5':'#59ba47', 'D6':'#8dd0bf',
							 	'D7':'#27a8d7', 'D8':'#808ec7', 'D9':'#624ea0', 'D10':'#c282b8', 'D11':'#d82687'})

# Save
df.to_csv(OUTPUT_DUPS, index=False)

# Get summary statistics per duplicon
statlst=[]
for dup in duplicons:
	sdf=df[df.Duplicon==dup]
	miss_samp=[i for i in df.Sample.to_list() if i not in sdf.Sample.to_list()]
	m_copies=np.mean(sdf.Sample.value_counts().to_list()+[0]*len(miss_samp))
	sd_copies=np.std(sdf.Sample.value_counts().to_list()+[0]*len(miss_samp))
	min_copies=min(sdf.Sample.value_counts().to_list()+[0]*len(miss_samp))
	max_copies=max(sdf.Sample.value_counts().to_list()+[0]*len(miss_samp))
	n_gt_0=len(list(sdf.Sample.unique()))

	outlst=[dup, m_copies, sd_copies, min_copies, max_copies, n_gt_0]
	for block in ['BP1', 'BP2', 'BP3']:
		sbdf=sdf[(sdf.Block==block)]
		bmiss_samp=[i for i in df[df.Block==block].Sample.to_list() if i not in sbdf.Sample.to_list()]
		mb=np.mean(sbdf.Sample.value_counts().to_list()+[0]*len(bmiss_samp))
		sdb=np.std(sbdf.Sample.value_counts().to_list()+[0]*len(bmiss_samp))
		minb=min(sbdf.Sample.value_counts().to_list()+[0]*len(bmiss_samp))
		maxb=max(sbdf.Sample.value_counts().to_list()+[0]*len(bmiss_samp))
		bn_gt_0=len(list(sbdf.Sample.unique()))

		outlst+=[mb, sdb, minb, maxb, bn_gt_0]
	statlst.append(outlst)

cols=['Mean', 'SD', 'Min', 'Max', 'N>0']
statdf=pd.DataFrame(statlst, columns=['Duplicon']+cols+[f'BP1_{c}' for c in cols]+[f'BP2_{c}' for c in cols]+[f'BP3_{c}' for c in cols])

# Save
statdf.to_csv(OUTPUT_TABLE, index=False)
