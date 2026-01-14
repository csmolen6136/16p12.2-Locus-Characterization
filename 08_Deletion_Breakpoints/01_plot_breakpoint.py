import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
plt.rcParams['pdf.fonttype']=42

# Plot deletion breakpoints on the T2T ref with duplicons

# Input and output
BREAKPOINTS='/path/to/parsed/16p12.1/deletion/pav/calls.txt' # Obtained from script 06_Variant_Detection/02_identify_del.sh
GENES='/path/to/chm13/RefSeq/genes.gff3.gz' # Obtained from UCSC Genome Browser
CHM13_DUPLICONS='/path/to/Pangenome_Graph/Duplicon/CHM13_Duplicon.csv' # Obtained from script 05_Duplicons/02_find_duplicons.py
DUP_COLOR='/path/to/Pangenome_Graph/Duplicon/Duplicon_units.csv' # Obtained from script 05_Duplicons/02_find_duplicons.py
CHM13_SDBED='/path/to/CHM13/SD/blocks/bedfile.bed' # Obtained from script 03_SD_Blocks/01_ref_blocks.py
OUTPUT_FIG='/path/to/output/figure/Deletion_breakpoint.pdf'

# Load breakpoints
df=pd.read_csv(BREAKPOINTS, sep='\t', header=None,
				names=['Sample', 'Chr', 'Start', 'End', 'QRY_REGION', 'SVType', 'SVlen', 'GT', 'ID'])
# Remove sample with atypical deletion
df=df[df.Sample!='PC_326']
# Sort
df.sort_values(by='Sample', inplace=True)
df.reset_index(inplace=True, drop=True)

# Load genes
genedf=pd.read_csv(GENES, compression='gzip',
					sep='\t', comment='#', header=None,
					names=['seqid', 'source', 'type', 'start', 'end', 'score', 'strand', 'phase', 'attributes'])
genedf=genedf[genedf.seqid=='chr16']
genedf=genedf[genedf.type=='gene']
genedf=genedf[genedf.attributes.str.contains('gene_biotype=protein_coding')]
genedf['gene_name']=genedf.attributes.str.split(';gene_name=', expand=True)[1].str.split(';', expand=True)[0]

# Load duplicons
duplicons=pd.read_csv(CHM13_DUPLICONS)
dup_col=pd.read_csv(DUP_COLOR)
duplicons=pd.merge(duplicons, dup_col, on='D', how='left')

# Adjust duplicon locations
bed=pd.read_csv(CHM13_SDBED, sep='\t', header=None, names=['Chr', 'Start', 'End', 'Block'])
bed['color']=bed.Block.map({'BP1':'#EB8A90', 'BP2':'#2D82B7', 'BP3':'#42E2B8'})
for idx, row in bed.iterrows():
	duplicons.loc[duplicons['ref.name'].str.contains(row.Block), 'ref.start']=duplicons[duplicons['ref.name'].str.contains(row.Block)]['ref.start']+row.Start
	duplicons.loc[duplicons['ref.name'].str.contains(row.Block), 'ref.end']=duplicons[duplicons['ref.name'].str.contains(row.Block)]['ref.end']+row.Start

# Define sample colors for plotting
colors={'P1C_001':'#4C9085', 'FC_001':'#4C9085',
		'PC_315':'#C37A6B',
		'PC_316':'#7D6C9E', 'FC_316':'#7D6C9E',
		'PC_317':'#A3A380',
		'P1C_324':'#59788E', 'MC_324':'#59788E'}

starts=[21600000, 21600000, 22350000]
ends=[22500000, 21700000, 22500000]
tick_size=[200000, 50000, 50000]
label_side=['left', 'left', 'right']
pdf=PdfPages(OUTPUT_FIG)
for i in range(3):
	start=starts[i]
	end=ends[i]

	# Make plot
	fig, axs=plt.subplots(nrows=2, sharex=True)

	# Plot breakpoints
	begin=start
	if i==2:
		begin=end
	ax=axs[0]
	for idx, row in df.iterrows():
		ax.plot([row.Start, row.End], [idx, idx], color=colors[row.Sample], lw=2)
		ax.text(begin, idx, row.Sample, color='k', va='center', ha=label_side[i])
	ax.set_xlim(start, end)
	ticks=[start]
	while True:
		val=ticks[-1]
		if val>end:
			break
		ticks.append(val+tick_size[i])
	ax.set_xticks(ticks, ticks)
	ax.grid(which='major', alpha=0.5)
	ax.set_yticks([], [])

	for sp in ['top', 'bottom', 'left', 'right']:
		ax.spines[sp].set_visible(False)

	# Plot genes
	ax=axs[1]
	subgene=genedf[((genedf.start<=start) & (genedf.end>=start)) | ((genedf.start<=end) & (genedf.end>=end)) | ((genedf.start<=end) & (genedf.end>=start))].copy()
	subgene.reset_index(inplace=True, drop=True)
	subgene['y']=subgene.index.to_list()
	subgene['y']=(subgene.y.mod(5)/9)
	for idx, row in subgene.iterrows():
		ax.plot([row.start, row.end], [row.y, row.y], color='k')
		ax.text(row.start+((row.end-row.start)/2), row.y+0.02, row.gene_name, ha='center', va='center', fontsize=6)

	# Plot duplicons
	sdup=duplicons[((duplicons['ref.start']>=start) & (duplicons['ref.start']<=end)) | ((duplicons['ref.end']>=start) & (duplicons['ref.end']<=end)) | ((duplicons['ref.start']<=start) & (duplicons['ref.end']>=end))]
	for idx, row in sdup.iterrows():
		if row.strand=='+':
				arrstart=row['ref.start']
				arrend=row['ref.end']
		elif row.strand=='-':
			arrstart=row['ref.end']
			arrend=row['ref.start']
		# Plot SD
		ax.fill((arrstart, arrend, arrstart, arrstart),
					(0.75, 0.9, 1.05, 0.75), color=row.color)

	# Plot SD regions
	sbed=bed[((bed.Start>=start) & (bed.Start<=end)) | ((bed.End>=start) & (bed.End<=end)) | ((bed.Start<=start) & (bed.End>=end))]
	for idx, row in sbed.iterrows():
		ax.plot([row.Start, row.End], [0.5, 0.5], color=row.color, lw=10)

	for sp in ['top', 'bottom', 'left', 'right']:
		ax.spines[sp].set_visible(False)
	ax.set_xticks(ticks, ticks)
	ax.grid(which='major', alpha=0.5)
	ax.set_yticks([], [])

	ax.set_xlim(start, end)

	plt.tight_layout(pad=0)
	pdf.savefig()
	plt.close()
pdf.close()
