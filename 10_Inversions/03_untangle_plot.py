import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.backends.backend_pdf import PdfPages
plt.rcParams['pdf.fonttype']=42

# Plot the results of untangling the inverted genomes

# Input and output
BEDPE='/path/to/untangled/Pangenome_Graph/Untangled_INV.bedpe'
T2T_SD='/path/to/CHM13/SD/blocks.bed'
BED_FILES='/path/to/list/of/sample/SD/block/files.list'
DUPS='/path/to/duplicon/units/Duplicon_units.csv'
OUTPUT_FIG='/path/to/output/figure/untangled_inversions.pdf'

# Load data
df=pd.read_csv(BEDPE, sep='\t')
df=df[df['#query.name']!='CHM13#1#16p12']

t2tsd=pd.read_csv(T2T_SD, sep='\t', header=None, names=['Chr', 'Start', 'End', 'Block'])
t2tsd.Start=t2tsd.Start-21000000
t2tsd.End=t2tsd.End-21000000

beds=pd.read_csv(BED_FILES, sep='\t', header=None, names=['Sample', 'BED'])
beds['PGGB_ID']=beds.Sample.str.split('.', expand=True)[0]+'#'+beds.Sample.str.split('.', expand=True)[1].map({'hap1':'1', 'hap2':'2', 'pat':'1', 'mat':'2'})

duplicons=pd.read_csv(DUPS)

# Color sequences
df['ref_loc']=df['ref.start'].astype(str)+'-'+df['ref.end'].astype(str)
df['Duplicated']=False
df['Inverted']=(df.inv=='-')
for spec in list(df['#query.name'].unique()):
	refcount=df[df['#query.name']==spec].ref_loc.value_counts()
	refcount=refcount[refcount>1]
	df.loc[(df['#query.name']==spec) & (df.ref_loc.isin(refcount.index.to_list())), 'Duplicated']=True

df['color']='k'
df.loc[(df.Duplicated) & (~df.Inverted), 'color']='#048BA8'
df.loc[(df.Inverted) & (~df.Duplicated), 'color']='#DC602E'
df.loc[(df.Duplicated) & (df.Inverted), 'color']='#88527F'

df['zo']=df.color.map({'k':-1, '#048BA8':0, '#88527F':1, '#DC602E':2})

# Collapse blocks with the same features
df.sort_values(by=['#query.name', 'query.start', 'query.end'], inplace=True)
while True:
	df['qs_shift']=df['query.start'].shift(-1)
	df['qe_shift']=df['query.end'].shift(-1)
	df['rs_shift']=df['ref.start'].shift(-1)
	df['re_shift']=df['ref.end'].shift(-1)

	df['Dup_shift']=df.Duplicated.shift(-1)
	df['Inv_shift']=df.Inverted.shift(-1)
	df['Spec_shift']=df['#query.name'].shift(-1)

	# Check for lines to merge
	df['Merge']=((df.Spec_shift==df['#query.name']) & (df.Dup_shift==df.Duplicated) & (df.Inv_shift==df.Inverted) & (df.qs_shift<=df['query.end']) & (df.rs_shift<=df['ref.end']) & (df.re_shift>=df['ref.end']))
	df['is_merged']=df.Merge.shift(1)
	df.loc[df.is_merged.isnull(), 'is_merged']=False

	if df[df.Merge].shape[0]==0:
		break

	# Merge lines
	df.loc[df.Merge, 'query.end']=df[df.Merge][['qe_shift', 'query.end']].max(axis=1)
	df.loc[df.Merge, 'query.start']=df[df.Merge][['qs_shift', 'query.start']].min(axis=1)
	df.loc[df.Merge, 'ref.end']=df[df.Merge][['re_shift', 'ref.end']].max(axis=1)
	df.loc[df.Merge, 'ref.start']=df[df.Merge][['rs_shift', 'ref.start']].min(axis=1)

	# Drop unneeded lines
	df=df[~((df.is_merged) & (~df.Merge))]
df=df[['#query.name', 'query.start', 'query.end', 'ref.start', 'ref.end', 'inv', 'Duplicated', 'Inverted', 'color', 'zo']]
df['PGGB_ID']=df['#query.name'].str.split('#16p', expand=True)[0]

# For each sample, make a plot relative to T2T
pdf=PdfPages(OUTPUT_FIG)
for samp in sorted(list(df.PGGB_ID.unique())):
	sdf=df[df['#query.name'].str.contains(samp)].copy()
	sdf.reset_index(inplace=True, drop=True)

	fig, ax=plt.subplots(figsize=(4, 2))

	# Plot a line for T2T
	plt.plot([0, 2500000], [1, 1], color='k')
	for idx, row in t2tsd.iterrows():
		plt.plot([row.Start, row.End], [1.05, 1.05], color={'BP1':'#EB8A90', 'BP2':'#2D82B7', 'BP3':'#42E2B8'}[row.Block], lw=3)
	# Plot a line for the query genome
	plt.plot([0, sdf['query.end'].max()], [0, 0], color='k')
	if samp in beds.PGGB_ID.to_list():
		sbed=pd.read_csv(beds[beds.PGGB_ID==samp].BED.to_list()[0], sep='\t', header=None, names=['Chrom', 'Start', 'End', 'Block'])
		sdup=duplicons[duplicons.Sample.str.contains(samp)].copy()
		for idx, row in sbed.iterrows():
			plt.plot([row.Start, row.End], [-.05, -.05], color={'BP1':'#EB8A90', 'BP2':'#2D82B7', 'BP3':'#42E2B8'}[row.Block], lw=3)

			if sdup.shape[0]>0:
				sdup.loc[(sdup.Sample.str.contains(row.Block)), 'Start']=sdup[sdup.Sample.str.contains(row.Block)].Start+row.Start
				sdup.loc[(sdup.Sample.str.contains(row.Block)), 'End']=sdup[sdup.Sample.str.contains(row.Block)].End+row.Start
		
		if sdup.shape[0]>0  :
			for idx, row in sdup.iterrows():
				if row.Strand=='+':
					arrstart=row.Start
					arrend=row.End
				elif row.Strand=='-':
					arrstart=row.End
					arrend=row.Start
				# Plot SD
				plt.fill((arrstart, arrend, arrstart, arrstart), (-0.2, -0.15, -0.1, -0.2), color=row.color)

	# Plot shapes to reflect synteny
	for idx, row in sdf.iterrows():
		if row['query.end']-row['query.start']<5000:
			continue
		rs=(row['ref.start'], 1)
		re=(row['ref.end'], 1)
		qs=(row['query.start'], 0)
		qe=(row['query.end'], 0)

		order=[rs, re, qe, qs]
		if row.Inverted:
			order=[rs, re, qs, qe]

		ax.add_patch(Polygon(order, closed=True, color=row.color, alpha=0.2, zorder=row.zo))
	
	plt.yticks([0, 1], ['#'.join(samp.split('#')[0:2]), 'CHM13'])
	plt.ylim(-0.3, 1.1)
	plt.ylabel('')
	plt.xlabel('')

	plt.title('#'.join(samp.split('#')[0:2]))
	plt.tight_layout()
	pdf.savefig()
	plt.close()
pdf.close()
