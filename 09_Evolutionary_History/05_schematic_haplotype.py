import pandas as pd

import matplotlib.pyplot as plt
plt.rcParams['pdf.fonttype']=42

# Plot 16p12.1 syntenic region across primate species
# NOTE: This script only plots lines. Arrow directions were later added manually.

# Input and output
gene_list='/path/to/list/of/primate_genes.list'
BED_DIR='/path/to/primate/16p12.2/loci/directory/Subset_ROI'
SD_DIR='/path/to/primate/SD/blocks/directory/Self_Alignment'
T2T_SD='/path/to/chm13/SD/blocks.bed'
OUTPUT_FIG='/path/to/output/figure/Simplified_region_plots.pdf'

species=['T2T', 'Chimpanzee', 'Bonobo', 'Gorilla', 'Orangutan_B', 'Orangutan_S', 'Siamang', 'Macaque']
buffer=100000

# Load gene list
genelist=pd.read_csv(gene_list, sep='\t', header=None, names=["Species", "GTF"])

# Define genes of interest
up_genes=['CRYM', 'ANKS4B', 'ZP2', 'LDAF1']
bp1_2_genes=['CDR2', 'POLR3E', 'EEF2K', 'SDR42E2', 'VWA3A', 'MOSMO', 'PDZD9', 'UQCRC2']
bp2_3_genes=['OTOA', 'IGSF6', 'METTL9']
down_genes=['HS3ST2', 'USP31', 'SCNN1G']

cmap={'BP1':'#EB8A90', 'BP2':'#2D82B7', 'BP3':'#42E2B8'}

# Plot SDs
fig, axs=plt.subplots(nrows=7, ncols=1, figsize=(12, 8))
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
	
	# Load genes
	genedf=pd.read_csv(genelist[genelist.Species==spec].GTF.to_list()[0],
						compression='gzip', sep='\t', comment='#', header=None,
						names=['seqname', 'source', 'feature', 'start', 'end', 'score', 'strand', 'frame', 'attributes'])
	# Restrict to genes and exons
	genedf=genedf[genedf.feature=='gene']
	# Restrict to genes in region
	genedf=genedf[genedf.seqname==chrom]
	genedf=genedf[(genedf.start>=start-buffer) & (genedf.end<=end+buffer)]
	# Parse attributes
	genedf['gene_name']=genedf.attributes.str.split('gene_id ', expand=True)[1].str.split(';', expand=True)[0].str.replace('"', '')
	genedf=genedf[genedf.gene_name.isin(up_genes+bp1_2_genes+bp2_3_genes+down_genes)]
	# Convert to haplotype coordinates (subtract start from all coordinates)
	genedf.start=genedf.start-start
	genedf.end=genedf.end-start
	genedf.reset_index(inplace=True, drop=True)

	# Load SDs
	if spec!='T2T':
		bedfile=f'{SD_DIR}/{spec}/{spec}.SD_blocks.bed'
	else:
		bedfile=T2T_SD
	sddf=pd.read_csv(bedfile, sep='\t', header=None, names=['Chr', 'Start', 'End', 'Block'])
	if spec=='T2T':
		sddf.Start=sddf.Start-21000000
		sddf.End=sddf.End-21000000
	print(sddf)

	# Plot
	# Plot lines for regions, defined by genes of interest and SDs
	for j in range(4):
		gl=[bp1_2_genes, bp2_3_genes, up_genes, down_genes][j]
		ident=['BP1_2', 'BP2_3', 'Upstream', 'Downstream'][j]
		color=['#70ad45', '#ec7d30', '#f3ca4d', '#46546a'][j]
		sgene=genedf[genedf.gene_name.isin(gl)]
		lo=sgene.start.min()
		hi=sgene.end.max()
		ax.plot([lo, hi], [5, 5], color=color, lw=2)

	for idx, row in sddf.iterrows():
		color=cmap[row.Block]
		ax.plot([row.Start, row.End], [5, 5], color=color, lw=5)

	# Plot genes
	genedf['y']=genedf.index.to_list()
	genedf.y=genedf.y%4
	for idx, row in genedf.iterrows():
		ax.plot([row.start, row.end], [row.y, row.y], color='k', lw=1)
		mid=(row.start+row.end)/2
		ax.text(mid, row.y+0.2, row.gene_name, color='k', ha='center', va='bottom', fontsize=6)
	
	# Clean up
	ax.set_xlim(0, end-start)
	ax.set_ylim(-0.5, 6.75)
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
