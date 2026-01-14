import pandas as pd
import sys

# Parse SD alignments to assign SD blocks in each sample to T2T blocks

# Input and output
INPUT_SAM=sys.argv[1]
INPUT_BED=sys.argv[2]
UNFILTERED_SAM=sys.argv[3]
OUTPUT_BED=sys.argv[4]

# Load data
sam_cols=['block', 'flag', 'ref_name', 'start', 'mapq', 'cigar', 'rnext', 'pnext', 'tlen', 'seq', 'qual']+['opt'+str(i) for i in range(12)]
sam=pd.read_csv(INPUT_SAM, sep='\t', comment='@', header=None, names=sam_cols)
bed=pd.read_csv(INPUT_BED, sep='\t', header=None, names=['chrom', 'start', 'end'])

# Parse T2T block assignments
sam.block=sam.block.str.extract('(BP[123])::')

# Often, one hap block will map to multiple T2T blocks, one forward and one reverse
# Check for hap blocks mapped multiple times and if at least one is forward, drop reverse matchings
# If both in same orientation, keep one with higher mapq
multihap=sam.ref_name.value_counts()
multihap=multihap[multihap>1].index.to_list()

if len(multihap)>0:
	sam['keep']=False
	for mh in multihap:
		subsam=sam[sam.ref_name==mh].copy()
		subsam['rev']=subsam.flag.apply(lambda x: bool(x & 16))
		subsam.sort_values(by=['rev', 'mapq'], ascending=[True, False], inplace=True)
		keep_match=subsam.block.to_list()[0]
		sam.loc[(sam.ref_name==mh) & (sam.block==keep_match), 'keep']=True
	sam.loc[~sam.ref_name.isin(multihap), 'keep']=True
	sam=sam[sam.keep]

# Annotate SD blocks from BED
bed['ref_name']=bed.chrom+':'+bed.start.astype(str)+'-'+bed.end.astype(str)

# If each block maps exactly once, report those mappings
hap_blocks=sorted(list(sam.ref_name.unique()))
if len(hap_blocks)==bed.shape[0]:
	outdf=pd.merge(bed, sam[['ref_name', 'block']], on='ref_name', how='inner')
	outdf=outdf[['chrom', 'start', 'end', 'block']]
	outdf.drop_duplicates(subset=['chrom', 'start', 'end'], inplace=True, keep='first')
	outdf.to_csv(OUTPUT_BED, sep='\t', header=False, index=False)
	exit()

# If a single T2T block aligns to multiple hap blocks,
# check unfiltered SAM file to determine identity
print('Blocks do not map one to one - checking unfiltered SAM')
misshap=[i for i in bed.ref_name.to_list() if i not in hap_blocks]
multihap=sam.ref_name.value_counts()
multihap=multihap[multihap>1].index.to_list()

matchup=dict(zip(sam[~sam.ref_name.isin(multihap)].ref_name.to_list(), sam[~sam.ref_name.isin(multihap)].block.to_list()))

usam=pd.read_csv(UNFILTERED_SAM, sep='\t', comment='@', header=None, names=sam_cols)
usam.block=usam.block.str.extract('(BP[123])::')

usam=usam[usam.ref_name.isin(misshap)]
usam=usam[['block', 'flag', 'ref_name', 'start', 'mapq']]

# Assign missing haplotypes to their highest-quality match
for miss in usam.ref_name.value_counts().index.to_list():
	susam=usam[usam.ref_name==miss].sort_values(by='mapq', ascending=False)
	susam.reset_index(inplace=True)
	i=0
	while True:
		if i>=susam.shape[0]:
			print('ERROR - Blocks cannot be accurately mapped to T2T blocks')
			print('Block assignment failed')
			exit()
		block=susam.iloc[i].block
		if block not in matchup.values():
			matchup[miss]=block
			break
		i+=1
# Assign the multi-mapped haplotype blocks to unmatched blocks
for multi in multihap:
	taken_keys=matchup.values()
	ssam=sam[(sam.ref_name==multi) & (~sam.block.isin(taken_keys))]
	if ssam.shape[0]==0:
		print('ERROR - blocks for multi-matching haplotypes have been taken')
		exit()
	matchup[multi]=ssam.block.to_list()[0]

# Save
outdf=pd.DataFrame({'ref_name':matchup.keys(), 'block':matchup.values()})
outdf['chrom']=outdf.ref_name.str.split(':', expand=True)[0]
outdf['start']=outdf.ref_name.str.split(':', expand=True)[1].str.split('-', expand=True)[0]
outdf['end']=outdf.ref_name.str.split(':', expand=True)[1].str.split('-', expand=True)[1]
outdf=outdf[['chrom', 'start', 'end', 'block']]
outdf.to_csv(OUTPUT_BED, sep='\t', header=False, index=False)

