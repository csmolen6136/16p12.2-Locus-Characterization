import pandas as pd
import numpy as np

from collections import Counter

import sys

# Check for concordance across similarity and alignment methods

# Input and output
ALN=sys.argv[1]
SIM=sys.argv[2]
OUTPUT=sys.argv[3]
SAMPLE=sys.argv[4]

# Load MASH distance assignments
mash=pd.read_csv(SIM, sep='\t', header=None, names=['Chrom', 'Start', 'End', 'Mash'])

# Try to load alignment assignments
try:
	aln=pd.read_csv(ALN, sep='\t', header=None, names=['Chrom', 'Start', 'End', 'Aln'])
	mash=pd.merge(mash, aln, on=['Chrom', 'Start', 'End'], how='outer')
except:
	mash['Aln']='NA'

# Check assignments based on relative positions to one another
# BP2 should be closer to BP3 than BP1
# BP2 should be closer to both BP3 and BP1 than they are to one another
if mash.shape[0]==3:
	mash['Pos']='BP1'
	mash['bid']=mash.Start.astype(str)+'-'+mash.End.astype(str)
	distdf=mash[['bid', 'Start', 'End']].copy()
	for idx, row in mash.iterrows():
		distdf[row.bid]=distdf[['Start', 'End']].apply(lambda x: (max(row.Start, x.Start)-min(row.End, x.End)), axis=1)
		distdf.loc[distdf.bid==row.bid, row.bid]=0
	distdf=distdf.melt(id_vars='bid', value_vars=mash.bid.to_list(), var_name='Qbid', value_name='distance')
	distdf=distdf[distdf.distance>0]

	close_map={}
	for bid in mash.bid.to_list():
		min_dist=distdf[distdf.bid==bid].distance.min()
		close_map[bid]=distdf[(distdf.bid==bid) & (distdf.distance==min_dist)].Qbid.to_list()[0]

	bid_count=Counter(close_map.values())
	for bid in mash.bid.to_list():
		if bid_count[bid]==2:
			bp2=bid
	bp3=close_map[bp2]
	mash.loc[mash.bid==bp2, 'Pos']='BP2'
	mash.loc[mash.bid==bp3, 'Pos']='BP3'
else:
	mash['Pos']='NA'
	print(f'Only {mash.shape[0]} blocks - skipping position mapping')

# Check if at least 2 methods agree and save as BED
print(mash)
if mash[(mash.Mash==mash.Aln) | (mash.Mash==mash.Pos)].shape[0]==mash.shape[0]:
	mash[['Chrom', 'Start', 'End', 'Mash']].to_csv(OUTPUT, sep='\t', header=False, index=False)
elif mash[(mash.Aln==mash.Pos)].shape[0]==mash.shape[0]:
	mash[['Chrom', 'Start', 'End', 'Aln']].to_csv(OUTPUT, sep='\t', header=False, index=False)
elif mash.shape[0]<3:
	# If assignments do not align and there are fewer than 3 blocks, flag for manual checking, but default to MASH
	print('Assignments do not match!')
	print(f'Manually assess assignments for {SAMPLE}')
	mash[['Chrom', 'Start', 'End', 'Mash']].to_csv(OUTPUT, sep='\t', header=False, index=False)
else:
	# If assignments do not align, flag for manual checking, but default to Pos annotations
	print('Assignments do not match!')
	print(f'Manually assess assignments for {SAMPLE}')
	mash[['Chrom', 'Start', 'End', 'Pos']].to_csv(OUTPUT, sep='\t', header=False, index=False)
