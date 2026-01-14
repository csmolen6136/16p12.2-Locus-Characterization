import pandas as pd

import scipy.stats as stats

import matplotlib.pyplot as plt
import matplotlib.colors as mc
import colorsys
plt.rcParams['pdf.fonttype']=42

# Check the clusters and ancestries of inverted haplotypes
INV_BED="/path/to/PAV/inversions/Inversion_16p12.bed"
ANC='/path/to/sample/ancestry.txt' # A file with Sample IDs and sample ancestry
T2T_SDBED='/path/to/CHM13/SD/blocks.bed'
OUTPUT_DIR="/path/to/output/directory"

start=21000000
end=23500000

order=['AFR', 'AMR', 'SAS', 'EUR', 'EAS']
colors=["#18AFA5", "#D11C28", "#F5C626", "#5A43C8", "#97AD3F"]

# Load data
df=pd.read_csv(INV_BED, sep='\t')

anc=pd.read_csv(ANC, sep='\t')
anc=anc[['Sample', 'Superpopulation code']]
anc.columns=['Sample_only', 'Superpop']

# Load SD blocks
bed=pd.read_csv(T2T_SDBED, sep='\t', header=None, names=['Chr', 'Start', 'End', 'Block'])
bed['color']=bed.Block.map({'BP1':'#EB8A90', 'BP2':'#2D82B7', 'BP3':'#42E2B8'})
bed.Start=bed.Start-start
bed.End=bed.End-start

# Annotate inversions with the SD blocks they occur between
df['INV_Reg']=''
for idx1, row1 in bed.iterrows():
	for idx2, row2 in bed.iterrows():
		if idx2<=idx1:
			continue
		df.loc[(df.POS<=row1.End) & (df.POS>=row1.Start) & (df.END>=row2.Start) & (df.POS<=row2.End), 'INV_Reg']=f'{row1.Block}-{row2.Block}'

# Merge
df['Sample']=df.COV_QRY.str.split('.16p12', expand=True)[0]
df['Sample_only']=df.Sample.str.split('.', expand=True)[0]
df=pd.merge(df[['Sample', 'Sample_only', 'INV_Reg']], anc, on='Sample_only', how='left')
df.fillna('None', inplace=True)

# Compare ancestry proportions in samples with/without inversions
ancdf=df.groupby(['INV_Reg', 'Superpop']).agg({'Sample':'count'})
ancdf.reset_index(inplace=True)
ancdf=ancdf.pivot(index='INV_Reg', columns='Superpop', values='Sample')
ancdf.fillna(0, inplace=True)
ancdf=ancdf.astype(int)

# Convert counts to proportions
percdf=ancdf.div(ancdf.sum(axis=1), axis='index')*100

# Plot
fig, ax=plt.subplots()
bottoms=[0]*4
for i in range(5):
	ancestry=order[i]
	color=colors[i]

	ys=percdf[ancestry].to_list()

	plt.bar([0, 1, 2, 3], ys, bottom=bottoms, width=0.8, color=color)

	bottoms=[bottoms[j]+ys[j] for j in range(4)]	

for i in range(4):
	inv_type=percdf.index.to_list()[i]
	n=df[df.INV_Reg==inv_type].shape[0]
	plt.text(i, 100, f'n={n}', color='k', ha='center', va='bottom')

for sp in ['top', 'right']:
	ax.spines[sp].set_visible(False)

plt.ylabel('Percentage of group')

plt.xticks([0, 1, 2, 3], ancdf.index.to_list())
plt.xlabel('Inversion Type')

plt.savefig(f'{OUTPUT_DIR}/inversion_ancestry.pdf')
plt.close()

# Perform a chi-squared test for BP1-BP3 inversions
res=stats.chisquare(ancdf.loc['BP1-BP3'].to_list(), (ancdf.loc['BP1-BP3'].sum(axis=0)*(ancdf.sum(axis=0)/ancdf.sum().sum())).to_list())

with open(f'{OUTPUT_DIR}/ancestry_chi2.csv', 'w') as outfile:
	outfile.write('Test,Inversion_region,Statistic,p\n')
	outfile.write(f'Chi-sqaured,BP1-BP3,{res.statistic},{res.pvalue}\n')

# Estimate prevalence of inversions across ancestries
ancdf=ancdf.div(ancdf.sum(axis=0))

# Make pie charts for all ancestries
fig, axs=plt.subplots(ncols=5, figsize=(6, 1))
for i in range(5):
	ancestry=order[i]
	ax=axs[i]

	ax.pie(ancdf[ancestry].to_list(), colors=['white', 'k', 'white', 'grey'])
	
	for sp in ['top', 'right', 'left', 'bottom']:
		ax.spines[sp].set_visible(False)

	ax.set_title(ancestry)
plt.savefig(f'{OUTPUT_DIR}/inversion_freq.pdf')
plt.close()

