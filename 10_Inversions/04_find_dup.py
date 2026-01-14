import pandas as pd

import matplotlib.pyplot as plt
plt.rcParams['pdf.fonttype']=42

# Plot inversion recombinaion events

# Input and output
INV_BED="/path/to/PAV/inversions/Inversion_16p12.bed"
DUPS='/path/to/CHM13/duplicon/units/CHM13_Duplicon.csv'
DUP_COLOR='/path/to/duplicon/units/Duplicon_units.csv'
T2T_SDBED='/path/to/CHM13/SD/blocks.bed'
OUTPUT_FIG="/path/to/output/figure/Inv_recomb.pdf"

start=21000000
end=23500000

# Load inversions
df=pd.read_csv(INV_BED, sep='\t')

# Load duplicons
duplicons=pd.read_csv(DUPS)
dup_col=pd.read_csv(DUP_COLOR)
duplicons=pd.merge(duplicons, dup_col, on='D', how='left')

# Load SD blocks
bed=pd.read_csv(T2T_SDBED, sep='\t', header=None, names=['Chr', 'Start', 'End', 'Block'])
bed['color']=bed.Block.map({'BP1':'#EB8A90', 'BP2':'#2D82B7', 'BP3':'#42E2B8'})
bed.Start=bed.Start-start
bed.End=bed.End-start

# Adjust duplicon locations
for idx, row in bed.iterrows():
	duplicons.loc[duplicons['ref.name'].str.contains(row.Block), 'ref.start']=duplicons[duplicons['ref.name'].str.contains(row.Block)]['ref.start']+row.Start
	duplicons.loc[duplicons['ref.name'].str.contains(row.Block), 'ref.end']=duplicons[duplicons['ref.name'].str.contains(row.Block)]['ref.end']+row.Start

# Annotate inversions with the duplicons they intersect
df['Upstream_DUP']=''
df['Downstream_DUP']=''
for idx, row in duplicons.iterrows():
	df.loc[((df.POS>=row['ref.start']) & (df.POS<=row['ref.end'])), 'Upstream_DUP']=row.D
	df.loc[((df.END>=row['ref.start']) & (df.END<=row['ref.end'])), 'Downstream_DUP']=row.D

# Annotate colors for duplicons
df['color']=df.Upstream_DUP.map(dict(zip(dup_col.D.to_list(), dup_col.color.to_list())))
df.loc[df.color.isnull(), 'color']='#CCCCCC'
df.loc[df.Upstream_DUP!=df.Downstream_DUP, 'color']='#CCCCCC'

df['zo']=1
df.loc[df.color=='#CCCCCC', 'zo']=-1

color_order=sorted(list(df[df.color!='#CCCCCC'].color.unique()))+['#CCCCCC']
df['color']=pd.Categorical(df.color, color_order)

df.sort_values(by=['color', 'POS', 'END'], ascending=False, inplace=True)
df.reset_index(inplace=True, drop=True)

# Plot
fig, ax=plt.subplots(figsize=(4, 2))
ax.plot([0, end-start], [0.5, 0.5], color='k', zorder=-1)

# Plot duplicons
for idx, row in duplicons.iterrows():
	if row.strand=='+':
			arrstart=row['ref.start']
			arrend=row['ref.end']
	elif row.strand=='-':
		arrstart=row['ref.end']
		arrend=row['ref.start']
	# Plot SD
	ax.fill((arrstart, arrend, arrstart, arrstart),
				(0.25, 0.5, 0.75, 0.25), color=row.color)

# Plot SD regions
for idx, row in bed.iterrows():
	ax.plot([row.Start, row.End], [0, 0], color=row.color, lw=5)

# Plot lines for each inversion event
color=''
y=1
for idx, row in df.iterrows():
	if row.color!=color:
		y+=0.2
		color=row.color
	ax.plot([row.POS, (row.POS+row.END)/2, row.END], [0.8, y+(idx/10), 0.8], color=row.color, lw=1, zorder=row.zo)

for sp in ['top', 'bottom', 'left', 'right']:
	ax.spines[sp].set_visible(False)
ticks=[0, 500000, 1000000, 1500000, 2000000, 2500000]
ax.set_xticks(ticks, [i/1000000 for i in ticks])
ax.grid(which='major', alpha=0.5)
ax.set_yticks([], [])

plt.tight_layout()
plt.savefig(OUTPUT_FIG)
plt.close()
