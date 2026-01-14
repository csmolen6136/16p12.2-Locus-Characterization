import pandas as pd

import matplotlib.pyplot as plt
plt.rcParams['pdf.fonttype']=42

# Plot the sizes of each SD block in all samples

# Input and output
SAMPLES='/path/to/list/of/samples/and/SD/block/bedfiles.txt' # A file with two columns - 1st column is Sample ID and 2nd column is SD block bedfile location
BED_DIR='/path/to/output/directory/Subset_ROI'
ANC='/path/to/sample/ancestry.txt' # A file with Sample IDs and sample ancestry
OUTPUT_DIR='/path/to/output/directory/'

# Load samples
samps=pd.read_csv(SAMPLES, sep='\t', header=None, names=['Sample', 'BED'])

# Calculate haplotype and SD block length in each sample
df=pd.DataFrame()
for idx, row in samps.iterrows():
	samp=row.Sample
	# Get total length of the region
	regbed=f'{BED_DIR}/{samp.split('.')[0]}/{samp}.16p12_locus.bed'
	with open(regbed, 'r') as bedfile:
		line=bedfile.readlines()[0].strip().split('\t')
		length=int(line[2])-int(line[1])
	
	# Load SD blocks
	sddf=pd.read_csv(row.BED, sep='\t', header=None, names=['Chr', 'Start', 'End', 'Block'])
	sddf['Length']=sddf.End-sddf.Start
	sddf['Sample']=samp
	gdf=sddf.pivot(index='Sample', columns='Block', values='Length')

	# Add to Series
	gdf['Total']=length

	df=pd.concat([df, gdf])

# Clean up
df.fillna(0, inplace=True)
df=df.astype(int)

df['NonBP']=df.Total-df[['BP1', 'BP2', 'BP3']].sum(axis=1)
df['Sample']=df.index.to_list()

# Annotate sample ancestry
anc=pd.read_csv(ANC, sep='\t')
anc=anc[['Sample', 'Superpopulation code']]
anc.columns=['Sample_only', 'Superpop']
anc.drop_duplicates(inplace=True)

df['Sample_only']=df.Sample.str.split('.', expand=True)[0]
df=pd.merge(df, anc, on='Sample_only', how='left')

order=['AFR', 'AMR', 'SAS', 'EUR', 'EAS']
colors=["#18AFA5", "#D11C28", "#F5C626", "#5A43C8", "#97AD3F"]
df.Superpop=pd.Categorical(df.Superpop, order)
df.reset_index(drop=True, inplace=True)

# Save
df.to_csv(f'{OUTPUT_DIR}/block_length.csv', index=False)

# Plot lengths colored by block
df.sort_values(by=['Total', 'NonBP', 'BP1', 'BP2', 'BP3'], inplace=True)
xs=[i for i in range(df.shape[0])]
bottoms=[0]*df.shape[0]
for i in range(4):
	col=['NonBP', 'BP1', 'BP2', 'BP3'][i]
	color=['#AAAAAA', '#EB8A90', '#2D82B7', '#42E2B8'][i]

	heights=df[col].to_list()

	plt.bar(xs, heights, width=1, bottom=bottoms, align='center', color=color)
	bottoms=[a+b for a,b in zip(bottoms, heights)]
plt.ylabel('Length')
plt.xlabel('')
plt.xticks([])
plt.savefig(f'{OUTPUT_DIR}/block_length.pdf')
plt.close()

# Plot length by block and ancestry
# Also gather summary statistics
summlst=[]
df.sort_values(by=['Superpop', 'Total', 'NonBP', 'BP1', 'BP2', 'BP3'], inplace=True)
fig, axs=plt.subplots(nrows=3, figsize=(8, 4))
for i in range(3):
	ax=axs[i]
	block=['BP1', 'BP2', 'BP3'][i]
	subdf=df[['Sample', 'Total', block, 'Superpop']].copy()
	subdf.sort_values(by=['Superpop', block], ascending=True, inplace=True)
	subdf.reset_index(inplace=True, drop=True)
	subdf['x']=subdf.index.to_list()

	shift=10
	for idx, sp in enumerate(order):
		ssub=subdf[subdf.Superpop==sp].copy()
		ssub.x=ssub.x+(shift*idx)
		ax.bar(ssub.x.to_list(), ssub[block].to_list(),
				align='center', width=1, color=colors[idx], alpha=0.8)
		
		# Gather summary statistics
		outlst=[sp, block]
		for i in range(2):
			if i==1:
				ssub=ssub[ssub.Total>1700000]
			n=ssub.shape[0]
			mini=ssub[block].min()
			maxi=ssub[block].max()
			mu=ssub[block].mean()
			med=ssub[block].median()
			sd=ssub[block].std()

			outlst+=[n, mini, maxi, mu, med, sd]
		summlst.append(outlst)

	ax.set_title(block)
	ax.set_xticks([], [])
	ys=[i for i in [0, 200000, 400000, 600000] if i<=ax.get_ylim()[1]]
	ax.set_yticks(ys, ys)
	ax.set_ylabel('')
	ax.set_xlabel('')

axs[1].set_ylabel('Block size (bp)')
axs[2].set_xlabel('Size sorted blocks')
plt.tight_layout(pad=0.1)
plt.savefig(f'{OUTPUT_DIR}/superpop_lengths.pdf')
plt.close()

# Save stats
var=['N', 'Min.', 'Max.', 'Mean', 'Median', 'St. dev.']
summdf=pd.DataFrame(summlst, columns=['Superpopulation', 'Block']+['All_samples_'+i for i in var]+['No_del_'+i for i in var])
summdf.to_csv(f'{OUTPUT_DIR}/superpop_length_summ.csv', index=False)
