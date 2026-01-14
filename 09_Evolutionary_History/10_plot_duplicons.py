import pandas as pd

import matplotlib.pyplot as plt
plt.rcParams['pdf.fonttype']=42

# Plot duplicon units across primate species

# Input and output
PAF_DIR='/path/to/duplicon/mapping/directory/Duplicon_Mapping'
BED_DIR='/path/to/16p12.2/loci/directory/Subset_ROI'
SD_DIR='/path/to/SD/block/directory/Self_Alignment'
T2T_SD='/path/to/CHM13/SD/blocks.bed'
T2T_DUP='/path/to/CHM13/duplicon/units/CHM13_Duplicon.csv'
T2T_BED='/path/to/CHM13/SD/blocks.bed'
DUP_COLOR='/path/to/duplicon/units/Duplicon_units.csv'

OUTPUT_FIG='/path/to/output/figure/Duplicon_plots.pdf'
OUTPUT_TABLE='/path/to/outpt/Duplicon_locations.csv'

species=['T2T', 'Chimpanzee', 'Bonobo', 'Gorilla', 'Orangutan_B', 'Orangutan_S', 'Siamang']

# Load data
dupcol=pd.read_csv(DUP_COLOR)
cmap={'BP1':'#EB8A90', 'BP2':'#2D82B7', 'BP3':'#42E2B8'}

# Plot duplicons
outdf=pd.DataFrame()
countdf=pd.DataFrame()
fig, axs=plt.subplots(nrows=7, ncols=1, figsize=(6, 4))
for i in range(7):
	ax=axs[i]
	spec=species[i]

	# Load region coordinates
	if spec!='T2T':
		with open(f'{BED_DIR}/{spec}/{spec}.16p12_locus.2.bed', 'r') as bedfile:
			line=bedfile.readline().strip().split('\t')
			chrom=line[0]
			start=int(line[1])
			end=int(line[2])
	else:
		chrom='NC_060940.1'
		start=21000000
		end=23500000
	
	# Load SD blocks
	if spec!='T2T':
		bedfile=f'{SD_DIR}/{spec}/{spec}.SD_blocks.bed'
	else:
		bedfile=T2T_SD
	sddf=pd.read_csv(bedfile, sep='\t', header=None, names=['Chr', 'Start', 'End', 'Block'])
	if spec=='T2T':
		sddf.Start=sddf.Start-21000000
		sddf.End=sddf.End-21000000
	
	# Load duplicons
	if spec!='T2T':
		dupdf=pd.read_csv(f'{PAF_DIR}/{spec}/{spec}.duplicons.paf', sep='\t', header=None, usecols=[0, 1, 2, 3, 4, 5, 7, 8, 11],
							names=['D', 'len', 'Start', 'End', 'strand', 'ref.name', 'ref.start', 'ref.end', 'mapq'])
		# Restrict to duplicons where at least 80% of the duplicon mapped in a single stretch
		dupdf['D_len']=dupdf.End-dupdf.Start
		dupdf=dupdf[dupdf.D_len>=(0.8*dupdf.len)]
		outdf=pd.concat([outdf, dupdf])
	else:
		dupdf=pd.read_csv(T2T_DUP)
	dupdf=pd.merge(dupdf, dupcol, on='D', how='left')

	# Add to count dataframe
	dupdf['Species']=spec
	countdf=pd.concat([countdf, dupdf[['Species', 'D']]])

	# Plot
	# Plot lines for SDs
	for idx, row in sddf.iterrows():
		color=cmap[row.Block]
		ax.plot([row.Start, row.End], [1, 1], color=color, lw=5)
		if spec=='T2T':
			dupdf.loc[dupdf['ref.name'].str.contains(row.Block), 'ref.start']=dupdf[dupdf['ref.name'].str.contains(row.Block)]['ref.start']+row.Start
			dupdf.loc[dupdf['ref.name'].str.contains(row.Block), 'ref.end']=dupdf[dupdf['ref.name'].str.contains(row.Block)]['ref.end']+row.Start
			dupdf.loc[(dupdf['ref.name'].str.contains(row.Block) & (dupdf.D=='D5')), 'D']='D5_TRT_'+row.Block
		else:
			dupdf.loc[((((dupdf['ref.start']>=row.Start) & (dupdf['ref.start']<=row.End)) | ((dupdf['ref.end']>=row.Start) & (dupdf['ref.end']<=row.End))) & (dupdf.D=='D5')), 'D']='D5_'+spec+'_'+row.Block

	# Plot duplicons
	for idx, row in dupdf.iterrows():
		if row.strand=='+':
			arrstart=row['ref.start']
			arrend=row['ref.end']
		elif row.strand=='-':
			arrstart=row['ref.end']
			arrend=row['ref.start']
		# Plot SD
		ax.fill((arrstart, arrend, arrstart, arrstart), (-0.25, 0, 0.25, -0.25), color=row.color)

	# Clean up
	ax.set_xlim(0, end-start)
	ax.set_ylim(-0.5, 1.1)
	ax.set_ylabel(spec)
	ax.set_yticks([], [])
	xtick_labs=[step/100 for step in range(int(start/10000), int(end/10000), 50)]
	xticks=[step*10000 for step in range(0, int((end-start)/10000), 50)]
	if len(xtick_labs)<len(xticks):
		xtick_labs.append(xtick_labs[-1]+0.5)
	if len(xtick_labs)>len(xticks):
		xtick_labs=xtick_labs[0:-1]
	ax.set_xticks(xticks, xtick_labs)
	for sp in ['top', 'bottom', 'left', 'right']:
		ax.spines[sp].set_visible(False)
	ax.set_xlabel('')
	ax.grid(which='major', alpha=0.5)

plt.tight_layout()
plt.savefig(OUTPUT_FIG)
plt.close()

outdf['Species']=outdf['ref.name'].str.split('.16p12', expand=True)[0]
outdf=outdf[['Species', 'D', 'ref.start', 'ref.end', 'strand', 'mapq']]
outdf.to_csv(OUTPUT_TABLE, index=False)
