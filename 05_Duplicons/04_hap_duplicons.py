import pandas as pd

import scipy.stats as stats

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

plt.rcParams['pdf.fonttype']=42

# Plot duplicons for example haplotypes showcasing the most common combinations of SD block clusters

# Input and output
CLUST='/path/to/Pangenome_Graph/Clustering/odgi_clusters.csv'
DUPLICONS='/path/to/Pangenome_Graph/Duplicon/Duplicon_units.csv'
ANC='/path/to/sample/ancestry.txt' # A file with Sample IDs and sample ancestry
BED_FILES='/path/to/list/of/samples/and/SD/block/bedfiles.txt' # A file with two columns - 1st column is Sample ID and 2nd column is SD block bedfile location
LOCUS_DIR='/path/to/Subset_ROI/'

OUTPUT_FIG='/path/to/output/Example_haplotypes_duplicon.pdf'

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

# Replace "singleton" blocks with sample IDs
# And rename based on occurence frequency
for block in ['BP1', 'BP2', 'BP3']:
	df.loc[df[block]=='Singleton', block]=df[df[block]=='Singleton'].Sample.to_list()
	df.loc[df[block].isnull(), block]='None'
	df[block]=df[block].astype(str)

	clusts=pd.DataFrame(df[block].value_counts())
	clusts.columns=['count']
	clusts['C']=[f'C{i+1}' for i in range(clusts.shape[0])]
	cdict=clusts.C.to_dict()
	cdict['None']='None'
	df[block]=df[block].map(cdict)

# Get counts of hap configurations
df['Hap']=df.BP1+'.'+df.BP2+'.'+df.BP3
hap_counts=df.Hap.value_counts()
hap_counts=hap_counts[hap_counts>=6]
df=df[df.Hap.isin(hap_counts.index.to_list())]


# Plot example haplotypes
fig, axs=plt.subplots(ncols=2, width_ratios=[2, 2], sharey=True)
haps=hap_counts.index.to_list()
# Plot representative clusters - choose first sample listed in each cluster
x=0
clust_lab=[]
for hap in haps:
	samp_full=df[df.Hap==hap].Sample.to_list()[1]
	samp=df[df.Hap==hap].Sample_only.to_list()[1]
	hap_num=df[df.Hap==hap].Hap_num.to_list()[1]

	# Load locus BED
	locus_bed=pd.read_csv(f'{LOCUS_DIR}/{samp}/{samp_full}.16p12_locus.bed', sep='\t', header=None, names=['Chrom', 'Start', 'End'])
	locus_len=locus_bed.End.to_list()[0]-locus_bed.Start.to_list()[0]

	# Add line for entire haplotype
	axs[0].plot([0, locus_len], [x, x], color='k', zorder=-1, lw=1)

	# Get SD block locations
	bedfile=beds[beds.Sample==samp_full].BED.to_list()[0]
	bed=pd.read_csv(bedfile, header=None, names=['Chrom', 'Start', 'End', 'Block'], sep='\t')

	for idx, row in bed.iterrows():
		axs[0].plot([row.Start, row.End], [x-0.3, x-0.3], color={'BP1':'#EB8A90', 'BP2':'#2D82B7', 'BP3':'#42E2B8'}[row.Block], lw=2)

	# Get duplicons
	sdup=duplicons[duplicons.Sample.str.contains(f'{samp}#{hap_num}#')].copy()
	for block in ['BP1', 'BP2', 'BP3']:
		if block not in bed.Block.to_list():
			continue
		bstart=bed[bed.Block==block].Start.to_list()[0]
		sdup.loc[sdup.Sample.str.contains(block), 'Start']=sdup[sdup.Sample.str.contains(block)].Start+bstart
		sdup.loc[sdup.Sample.str.contains(block), 'End']=sdup[sdup.Sample.str.contains(block)].End+bstart

	# Plot HORs
	for idx, row in sdup.iterrows():
		if row.Strand=='+':
			arrstart=row.Start
			arrend=row.End
		elif row.Strand=='-':
			arrstart=row.End
			arrend=row.Start
		# Plot SD
		axs[0].fill((arrstart, arrend, arrstart, arrstart),
					(x-0.25, x, x+0.25, x-0.25),
					color=row.color)

	# Plot counts by ancestry
	bottom=0
	for i in range(5):
		sp=order[i]
		h=df[(df.Hap==hap) & (df.Superpop==sp)].shape[0]
		axs[1].barh([x], [h], left=[bottom], color=colors[i])
		bottom+=h
		if i==4:
			n=df[df.Hap==hap].shape[0]
			axs[1].text(bottom+1, x, str(n), color='k', ha='left', va='center')

	x+=1

# Add ticks
axs[0].set_yticks([i for i in range(x)], haps)
lo, hi=axs[0].get_xlim()
xs=[i for i in range(int(lo), int(hi)+1) if i%1000000==0]
axs[0].set_xticks(xs, xs)
axs[0].grid(which='major', axis='x', zorder=-2)

# Drop borders for barplot
for a in ['top', 'left', 'right', 'bottom']:
	axs[1].spines[a].set_visible(False)
axs[1].tick_params(bottom=False, left=False, right=False, top=False)
axs[1].set_xticks([], [])

# Invert y axes
axs[0].invert_yaxis()

# Clean up plot
plt.tight_layout(pad=0)
plt.savefig(OUTPUT_FIG)
plt.close()

