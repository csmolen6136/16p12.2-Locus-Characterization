import pandas as pd
import numpy as np
import sys
from itertools import combinations, permutations

# Parse MASH distance output to assign SDs to T2T SD blocks

# Input and output
tri=sys.argv[1]
OUTFILE=sys.argv[2]

# Load data
dat=[]
with open(tri, 'r') as infile:
	lines=infile.readlines()
	lines.pop(0)
	nseq=len(lines)
	for line in lines:
		line_data=line.strip().split('\t')
		dat.append(line_data+[np.nan]*(nseq-len(line_data)))

# Convert to dataframe
df=pd.DataFrame(dat)
df.columns=['Qname']+df[0].to_list()[0:-1]

t2t_blocks=df[df.Qname.str.contains('BP[123]::', regex=True)].Qname.to_list()
hap_blocks=df[~df.Qname.str.contains('BP[123]::', regex=True)].Qname.to_list()

df=df.melt(id_vars=['Qname'], var_name='Qname2', value_name='distance')
df=df[~df.distance.isnull()]
df.distance=df.distance.astype(float)

# Restrict to mappings of T2T and haplotype sequences
df=df[((df.Qname.str.contains('BP[123]::', regex=True)) & (~df.Qname2.str.contains('BP[123]::', regex=True))) | ((df.Qname2.str.contains('BP[123]::', regex=True)) & (~df.Qname.str.contains('BP[123]::', regex=True)))]

# Pivot
df['T2T_block']=df.Qname2
df.loc[df.Qname.str.contains('BP[123]::', regex=True), 'T2T_block']=df[df.Qname.str.contains('BP[123]::', regex=True)].Qname.to_list()

df['Hap_block']=df.Qname2
df.loc[df.Qname2.str.contains('BP[123]::', regex=True), 'T2T_block']=df[df.Qname2.str.contains('BP[123]::', regex=True)].Qname.to_list()

df=df[['T2T_block', 'Hap_block', 'distance']]

# If there are 3 SD blocks
# Based on previous knowledge about region architecture,
# Assign SDs from least variable to most variable (BP2 - BP3 - BP1) based on minimum distance
if len(hap_blocks)==3:
	pairs={}
	for block in ['BP2', 'BP3', 'BP1']:
		min_val=df[(df.T2T_block.str.contains(block)) & (~df.Hap_block.isin(pairs.keys()))].distance.min()
		seq=df[(df.T2T_block.str.contains(block)) & (~df.Hap_block.isin(pairs.keys())) & (df.distance==min_val)].Hap_block.to_list()[0]
		pairs[seq]=[i for i in t2t_blocks if block in i][0]
	best_combo=[[pairs[key], key] for key in pairs.keys()]
else:
	# If  there are not 3 blocks, identify the best possible assignments for the blocks that did map
	poss_combos=[]
	for subset in combinations(t2t_blocks, len(hap_blocks)):
		for perm in permutations(subset):
			paired = [[a,b] for a,b in list(zip(perm, hap_blocks))]
			poss_combos.append(paired)

	def tot_dist(pairs):
		tot=[]
		for pair in pairs:
			tot.append(df[(df.T2T_block==pair[0]) & (df.Hap_block==pair[1])].distance.to_list()[0])
		return tot

	scored = [(combo, tot_dist(combo)) for combo in poss_combos]

	def tie_breaker(score_list):
		return sorted(score_list)

	best_combo, best_score_list = min(scored, key=lambda x: tie_breaker(x[1]))
	df.T2T_block=df.T2T_block.str.extract('(BP[123])::')

# Save annotations as BED
with open(OUTFILE, 'w') as outfile:
	for pair in best_combo:
		print(pair)
		bp=pair[0].split('::')[0]
		chrom=pair[1].split(':')[0]
		start=pair[1].split(':')[1].split('-')[0]
		end=pair[1].split(':')[1].split('-')[1]
		outfile.write('\t'.join([chrom, start, end, bp])+'\n')
