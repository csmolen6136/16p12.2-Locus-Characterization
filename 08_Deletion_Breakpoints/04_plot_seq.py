import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.backends.backend_pdf import PdfPages
import seaborn as sns

plt.rcParams['pdf.fonttype']=42

# PLot local sequence around 16p12.1 deletion breakpoints

# Inputs and outputs
FASTA_DIR='/path/to/input/fasta/directory' # Use output directory from script 03_local_seq.sh

OUTPUT_FIG='/path/to/output/figure/local_seq.pdf'

SAMPLES=['P1C_001', 'FC_001', 'PC_316', 'FC_316', 'P1C_324', 'MC_324', 'PC_315', 'PC_317', 'PC_326']

# Load sequence data from each sample
dat=[]
for samp in SAMPLES:
	fasta=f'{FASTA_DIR}/{samp}.local_seq.fa'
	with open(fasta, 'r') as fa:
		for line in fa.readlines():
			if line[0]=='>':
				ldat=[samp, line.strip()[1:]]
			else:
				# FC_001 and PC_315 haplotypes are reverse strand - manually reverse complement
				if samp in ['FC_001', 'PC_315'] and 'stream' in ldat[1]:
					newstream={'Upstream':'Downstream', 'Downstream':'Upstream'}[ldat[1]]
					ldat[1]=newstream
					nuc_map={'A':'T', 'T':'A', 'C':'G', 'G':'C'}
					ldat+=reversed([nuc_map[i] for i in list(line.strip().upper())])
				else:
					ldat+=list(line.strip().upper())
				dat.append(ldat)

df=pd.DataFrame(dat, columns=['Sample', 'Sequence']+[i for i in range(50)])

# Plot
pdf=PdfPages(OUTPUT_FIG)
for i in range(4):
	fig, ax=plt.subplots()
	seq=['Upstream', 'Deletion_start', 'Deletion_end', 'Downstream'][i]
	subdf=df[df.Sequence==seq].sort_values(by='Sample').reset_index(drop=True)[range(0, 50)]

	colordf=subdf.replace({'A':1, 'C':2, 'T':3, 'G':4})
	nuc_palette=['#F3ABB4', '#BEF9B6', '#B9BEF2', '#FFF9A0']
	cmap=LinearSegmentedColormap.from_list('NACTG', nuc_palette, N=5)

	sns.heatmap(data=colordf, cmap=cmap, square=True, fmt='', linewidths=0, cbar=False, ax=ax,
					annot=subdf, annot_kws={'fontsize':6}, yticklabels=False)
	ax.tick_params(axis='x', which='both', bottom=False, top=False, labelbottom=False)
	ax.yaxis.set_tick_params(labelsize=6)

	plt.title(seq)
	plt.tight_layout()
	pdf.savefig()
	plt.close()

pdf.close()
