import pandas as pd

import scipy.stats as stats

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.backends.backend_pdf import PdfPages

plt.rcParams['pdf.fonttype']=42

# Plot duplicons in 16p12.1 deletion haplotypes and parents of origin

# Input and output
DUPLICONS='/path/to/Pangenome_Graph/Duplicon/Duplicon_units.csv'
LOCUS_DIR='/path/to/Subset_ROI/'
BED_FILES='/path/to/list/of/samples/and/SD/block/bedfiles.txt' # A file with two columns - 1st column is Sample ID and 2nd column is SD block bedfile location
OUTPUT_FIG='/path/to/output/figure/Deletion_duplicons.pdf'

DEL_SAMP=['P1C_001.hap1', 'FC_001.hap1',
		  'P1C_324.hap2', 'MC_324.hap2',
		  'PC_315.hap1',
		  'PC_326.hap2',
		  'PC_317.hap2']
PAR_SAMP=['FNC_319.hap1', 'FNC_319.hap2']

SAMPLES=DEL_SAMP+PAR_SAMP

# Load clusters, HORs, and BEDs
duplicons=pd.read_csv(DUPLICONS)
beds=pd.read_csv(BED_FILES, sep='\t', header=None, names=['Sample', 'BED'])

# Restrict to needed samples
beds=beds[beds.Sample.isin(SAMPLES)]

# Plot SDs from 16p12.1 deletion samples and parents
pdf=PdfPages(OUTPUT_FIG)
fig, ax=plt.subplots()
y=0
ylab=[]
for idx, row in beds.iterrows():
	if row.Sample in PAR_SAMP:
		continue
	
	# Get region coordinates
	with open(f'{LOCUS_DIR}/{row.Sample.split('.')[0]}/{row.Sample}.16p12_locus.bed', 'r') as locusfile:
		line=locusfile.readlines()[0].strip().split('\t')
		start=int(line[1])
		end=int(line[2])

	# Plot line for locus
	ax.plot([0, end-start], [y, y], color='k', lw=1, zorder=-1)

	# Plot SD blocks and HORs
	bed=pd.read_csv(row.BED, sep='\t', header=None, names=['Chr', 'Start', 'End', 'Block'])
	bed['color']=bed.Block.map({'BP1':'#EB8A90', 'BP2':'#2D82B7', 'BP3':'#42E2B8'})
	for idx2, row2 in bed.iterrows():
		block=row2.Block
		ax.plot([row2.Start, row2.End], [y+0.4, y+0.4], color=row2.color, lw=5)

		pggb_id=row.Sample.replace('.', '#').replace('hap', '')+'#'+block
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
						(y-0.1, y, y+0.1, y-0.1), color=row3.color)

	ylab.append(row.Sample)
	y+=1
plt.yticks([i for i in range(y)], ylab)
plt.suptitle('Deletion haplotypes')
plt.tight_layout()
pdf.savefig()
plt.close()

# PLot de novo parent haplotypes
fig, ax=plt.subplots()
y=0
ylab=[]
for idx, row in beds.iterrows():
	if row.Sample not in PAR_SAMP:
		continue

	# Get region coordinates
	with open(f'{LOCUS_DIR}/{row.Sample.split('.')[0]}/{row.Sample}.16p12_locus.bed', 'r') as locusfile:
		line=locusfile.readlines()[0].strip().split('\t')
		start=int(line[1])
		end=int(line[2])

	# Plot line for locus
	ax.plot([0, end-start], [y, y], color='k', lw=1)

	# Plot SD blocks and HORs
	bed=pd.read_csv(row.BED, sep='\t', header=None, names=['Chr', 'Start', 'End', 'Block'])
	bed['color']=bed.Block.map({'BP1':'#EB8A90', 'BP2':'#2D82B7', 'BP3':'#42E2B8'})
	for idx2, row2 in bed.iterrows():
		block=row2.Block
		ax.plot([row2.Start, row2.End], [y+0.5, y+0.5], color=row2.color, lw=5)

		pggb_id=row.Sample.replace('.', '#').replace('hap', '')+'#'+block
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
						(y-0.2, y, y+0.2, y-0.2), color=row3.color)
				
	# Add lines connecting related duplicons
	dup=duplicons[(duplicons.Sample.str.contains(row.Sample.replace('.', '#').replace('hap', '')))]
	for bp in ['BP1', 'BP2', 'BP3']:
		dup.loc[dup.Sample.str.contains(bp), 'Start']=dup[dup.Sample.str.contains(bp)].Start+bed[bed.Block==bp].Start.to_list()[0]
		dup.loc[dup.Sample.str.contains(bp), 'End']=dup[dup.Sample.str.contains(bp)].End+bed[bed.Block==bp].Start.to_list()[0]
	for idx4, row4 in dup.iterrows():
		if row4.Strand=='+':
			arrstart=row4.Start
			arrend=row4.End
		elif row4.Strand=='-':
			arrstart=row4.End
			arrend=row4.Start
		sameh=dup[(dup.HOR==row4.HOR) & (dup.index!=idx4)].copy().reset_index(drop=True)
		sameh=sameh[sameh.Strand==row4.Strand]
		if sameh.shape[0]>0:
			for idx5, row5 in sameh.iterrows():
				midpoint=sum([row4.Start, row4.End, row5.Start, row5.End])/4
				ys=(y+0.25, y+0.25, y+0.4, y+0.25)
				ax.fill((arrstart, arrend, midpoint, arrstart), ys, color=row4.color, alpha=0.5)


	ylab.append(row.Sample)
	y+=1
plt.yticks([i for i in range(y)], ylab)
plt.ylim(-1.5, 2.5)
plt.suptitle('Parent haplotypes')
plt.tight_layout()
pdf.savefig()
plt.close()

pdf.close()
