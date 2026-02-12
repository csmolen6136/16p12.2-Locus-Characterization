import pandas as pd

import scipy.stats as stats

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.backends.backend_pdf import PdfPages

plt.rcParams['pdf.fonttype']=42

# Plot duplicons for example haplotypes from each cluster

# Input and output
CLUST='/path/to/Pangenome_Graph/Clustering/odgi_clusters.csv'
DUPLICONS='/path/to/Pangenome_Graph/Duplicon/Human_duplicons.csv'
ANC='/path/to/sample/ancestry.txt' # A file with Sample IDs and sample ancestry
BED_FILES='/path/to/list/of/samples/and/SD/block/bedfiles.txt' # A file with two columns - 1st column is Sample ID and 2nd column is SD block bedfile location

OUTPUT_FIG='/path/to/output/Example_clusters_duplicon.pdf'
OUTPUT_STATS='/path/to/output/chisq_ancestry_clust_stats.pdf'

# Load clusters, duplicons, and BEDs
clusters=pd.read_csv(CLUST)
duplicons=pd.read_csv(DUPLICONS)
beds=pd.read_csv(BED_FILES, sep='\t', header=None, names=['Sample', 'BED'])

# Annotate sample ancestry
anc=pd.read_csv(ANC, sep='\t')
anc=anc[['Sample', 'Superpopulation code']]
anc.columns=['Sample_only', 'Superpop']

order=['AFR', 'AMR', 'SAS', 'EUR', 'EAS']
colors=["#18AFA5", "#D11C28", "#F5C626", "#5A43C8", "#97AD3F"]

clusters['Sample_only']=clusters.Sample.str.split('.', expand=True)[0]
df=pd.merge(clusters, anc, on='Sample_only', how='left')

# Plot duplicons from one sample per cluster per breakpoint
maplst=[]
statlst=[]
pdf=PdfPages(OUTPUT_FIG)
for block in ['BP1', 'BP2', 'BP3']:
	fig, axs=plt.subplots(ncols=2, width_ratios=[2, 2], sharey=True)
	# Replace "Singleton" with unique identifier
	bdf=df[~df[block].isnull()].copy()
	bdf.loc[bdf[block]=='Singleton', block]=bdf[bdf[block]=='Singleton'].Sample.to_list()
	bdf[block]=bdf[block].astype(str)
	# Get clusters
	clusts=bdf[block].value_counts().index.to_list()

	# Gather expected frequencies of each ancestry for chisq
	fexp=[]
	for i in range(5):
		fexp.append(bdf[bdf.Superpop==order[i]].shape[0]/bdf.shape[0])

	# Plot representative clusters - choose first sample listed in each cluster
	x=0
	clust_lab=[]
	for clust in clusts:
		samp_full=bdf[bdf[block]==clust].Sample.to_list()[0]
		samp=bdf[bdf[block]==clust].Sample_only.to_list()[0]
		hap=bdf[bdf[block]==clust].Hap_num.to_list()[0]
		clust_lab.append(f'C{x+1}')

		# Get Hap length
		bedfile=beds[beds.Sample==samp_full].BED.to_list()[0]
		bed=pd.read_csv(bedfile, header=None, names=['Chrom', 'Start', 'End', 'Block'], sep='\t')
		bstart=bed[bed.Block==block].Start.to_list()[0]
		bend=bed[bed.Block==block].End.to_list()[0]

		axs[0].plot([0, bend-bstart], [x, x], color='k', zorder=-1, lw=2)

		# Get HORs
		sdup=duplicons[(duplicons.Sample==samp_full) & (duplicons.Block==block)]

		# Plot HORs
		for idx, row in sdup.iterrows():
			if row.Strand=='+':
				arrstart=row.Start-bstart
				arrend=row.End-bstart
			elif row.Strand=='-':
				arrstart=row.End-bstart
				arrend=row.Start-bstart
			# Plot SD
			axs[0].fill((arrstart, arrend, arrstart, arrstart),
						(x-0.25, x, x+0.25, x-0.25),
						facecolor=row.Color, edgecolor='None')

		# Plot counts by ancestry
		bottom=0
		for i in range(5):
			sp=order[i]
			h=bdf[(bdf[block]==clust) & (bdf.Superpop==sp)].shape[0]
			axs[1].barh([x], [h], left=[bottom], color=colors[i])
			bottom+=h
			if i==4:
				n=bdf[bdf[block]==clust].shape[0]
				axs[1].text(bottom+1, x, str(n), color='k', ha='left', va='center')

		# Perform chi-sq test on ancestry proportions in each population
		if bdf[bdf[block]==clust].shape[0]>1:
			fobs=[]
			for i in range(5):
				fobs.append(bdf[(bdf.Superpop==order[i]) & (bdf[block]==clust)].shape[0])
			fexp_adj=[i*bdf[bdf[block]==clust].shape[0] for i in fexp]
			res=stats.chisquare(fobs, fexp_adj)
			statlst.append([block, f'C{x+1}']+fobs+fexp_adj+[res.statistic, res.pvalue])
		x+=1
	
	# Add ticks
	axs[0].set_yticks([i for i in range(x)], clust_lab)
	lo, hi=axs[0].get_xlim()
	xs=[i for i in range(int(lo), int(hi)+1) if i%200000==0]
	axs[0].set_xticks(xs, xs)
	axs[0].grid(which='major', axis='x')

	# Drop borders for barplot
	for a in ['top', 'left', 'right', 'bottom']:
		axs[1].spines[a].set_visible(False)
	axs[1].tick_params(bottom=False, left=False, right=False, top=False)
	axs[1].set_xticks([], [])

	# Invert y axes
	axs[0].invert_yaxis()

	# Clean up plot
	plt.suptitle(block)
	plt.tight_layout(pad=0)
	pdf.savefig()
	plt.close()
pdf.close()
	
# Make a statistics dataframe
statdf=pd.DataFrame(statlst, columns=['Block', 'Cluster']+[f'{i}_Obs' for i in order]+[f'{i}_Exp' for i in order]+['statistic', 'pvalue'])
statdf.to_csv(OUTPUT_STATS, index=False)
