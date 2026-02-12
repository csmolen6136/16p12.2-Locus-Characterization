import pandas as pd

import matplotlib.pyplot as plt
plt.rcParams['pdf.fonttype']=42

# Plot duplicon units across primate species

# Input and output
BED_DIR='/path/to/16p12.2/syntenic/region/directory/Subset_ROI'
SD_DIR='/path/to/SD/blocl/directory/Self_Alignment'
T2T_SD='/path/to/CHM13_blocks.bed'
DUPLICONS='/path/to/duplicons/Primate_16p12_duplicons.csv'
T2T_BED='/path/to/CHM13_blocks.bed'
OUTPUT_FIG='/path/to/output/directory/Primate_duplicon_plots.pdf'

species=['T2T', 'Bonobo', 'Chimpanzee', 'Gorilla', 'Orangutan_B', 'Orangutan_S', 'Siamang', 'Macaque']

# Load data
dups=pd.read_csv(DUPLICONS)
cmap={'BP1':'#EB8A90', 'BP2':'#2D82B7', 'BP3':'#42E2B8'}

# Plot
outdf=pd.DataFrame()
countdf=pd.DataFrame()
fig, axs=plt.subplots(nrows=len(species), ncols=1, figsize=(6, 4))
for i in range(len(species)):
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
	# NOTE: No SD blocks identified in macaque
	if spec!='Macaque':
		if spec!='T2T':
			bedfile=f'{SD_DIR}/{spec}/{spec}.SD_blocks.bed'
		else:
			bedfile=T2T_SD
		sddf=pd.read_csv(bedfile, sep='\t', header=None, names=['Chr', 'Start', 'End', 'Block'])
		if spec=='T2T':
			sddf.Start=sddf.Start-21000000
			sddf.End=sddf.End-21000000

	# Plot
	# Plot lines for SDs
	if spec!='Macaque':
		for idx, row in sddf.iterrows():
			color=cmap[row.Block]
			ax.plot([row.Start, row.End], [1, 1], color=color, lw=5)

	# Plot duplicons
	sdup=dups[dups.Species==spec]
	for idx, row in sdup.iterrows():
		if row.Strand=='+':
			arrstart=row.Start
			arrend=row.End
		elif row.Strand=='-':
			arrstart=row.End
			arrend=row.Start
		# Plot SD
		ax.fill((arrstart, arrend, arrstart, arrstart), (-0.25, 0, 0.25, -0.25), facecolor=row.Color, edgecolor='None')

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
