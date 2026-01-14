import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

plt.rcParams['pdf.fonttype']=42

# Plot parental haplotype assigned reads from 16p12.1 deletion loci

# Input and ouput
PRO_LIST='/path/to/list/of/proband/samples.list'
SD_BEDS='/path/to/list/of/sample/bed/files.list'
DUPLICONS='/path/to/Pangenome_Graph/Duplicon/Duplicon_units.csv'
INPUT_DIR='/path/to/aligned/reads/directory'
OUTPUT_FIG='/path/to/output/Loci_figure.pdf'

# Load data
pros=pd.read_csv(PRO_LIST, sep='\t', header=None, names=['Sample', 'ASM'])
pros['SampHap']=pros.ASM.str.split('.16p12', expand=True)[0].str.split('/', expand=True)[8]
beds=pd.read_csv(SD_BEDS, sep='\t', header=None, names=['SampHap', 'BED'])
beds=beds[beds.SampHap.isin(pros.SampHap.to_list())]
duplicons=pd.read_csv(DUPLICONS)

# Plot
pdf=PdfPages(OUTPUT_FIG)
for idx, row in pros.iterrows():
	fig, axs=plt.subplots(nrows=2, ncols=1, figsize=(8, 4), sharex=True)

	# Load read mappings
	readdf=pd.read_csv(f'{INPUT_DIR}/{row.Sample}/{row.Sample}.assigned.aln.paf', sep='\t', usecols=[0, 7, 8], header=None,
						names=['Read', 'start', 'end'])
	
	# Assign reads to parental haplotype
	readdf['Assignment']=''
	for i in range(1, 3):
		with open(f'{INPUT_DIR}/{row.Sample}/parent_hap{i}.reads.txt', 'r') as readfile:
			readlst=[i.strip() for i in readfile.readlines()]
		readdf.loc[readdf.Read.isin(readlst), 'Assignment']=i
	
	readdf.sort_values(by=['start', 'end'], inplace=True)
	readdf.reset_index(inplace=True, drop=True)

	# Plot reads
	readdf['color']=readdf.Assignment.map({1:'#F34213', 2:'#136F63'})
	readdf['y']=readdf.index.to_list()
	readdf.y=readdf.y%20
	ax=axs[0]
	for idx2, row2 in readdf.iterrows():
		ax.plot([row2.start, row2.end], [row2.y, row2.y], color=row2.color, alpha=0.5, lw=2)
 
	# Plot SDs and HORs
	ax=axs[1]
	if row.SampHap in beds.SampHap.to_list():
		bed=pd.read_csv(beds[beds.SampHap==row.SampHap].BED.to_list()[0], sep='\t', header=None, names=['Chr', 'Start', 'End', 'Block'])
		bed['color']=bed.Block.map({'BP1':'#EB8A90', 'BP2':'#2D82B7', 'BP3':'#42E2B8'})
		for idx2, row2 in bed.iterrows():
			block=row2.Block
			ax.plot([row2.Start, row2.End], [0.5, 0.5], color=row2.color, lw=5)
			pggb_id=row.SampHap.replace('.', '#').replace('hap', '')+'#'+block
			sdup=duplicons[duplicons.Sample==pggb_id]
			for idx3, row3 in sdup.iterrows():
				if row3.Strand=='+':
					arrstart=row3.Start
					arrend=row3.End
				elif row3.Strand=='-':
					arrstart=row3.End
					arrend=row3.Start
				# Plot SD
				ax.fill((arrstart+row2.Start, arrend+row2.Start, arrstart+row2.Start, arrstart+row2.Start),
						(-0.25, 0, 0.25, -0.25), color=row3.color)
		ax.set_ylim(-0.5, 0.7)

	# Add ticks
	axs[0].set_xlim(0, readdf.end.max())
	lo, hi=axs[0].get_xlim()
	xs=[i for i in range(int(lo), int(hi)+1) if i%500000==0]
	axs[0].set_xticks(xs, xs)

	# Drop borders for barplot
	axs[0].spines['bottom'].set_visible(False)
	axs[1].spines['top'].set_visible(False)
	
	axs[0].tick_params(bottom=False, left=False, right=False, top=False)

	for i in range(2):
		axs[i].set_yticks([], [])
		axs[i].grid(which='major', axis='x')

	plt.suptitle(row.Sample)
	plt.tight_layout(pad=0)
	pdf.savefig()
	plt.close()
pdf.close()
