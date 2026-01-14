import pandas as pd

import matplotlib.pyplot as plt
plt.rcParams['pdf.fonttype']=42

# Plot breakpoints of inversions identified in cohort on CHM13

# Input and output
INV_BED="/path/to/PAV/inversions/Inversion_16p12.bed"
DUPS='/path/to/CHM13/duplicon/units/CHM13_Duplicon.csv'
DUP_COLOR='/path/to/duplicon/units/Duplicon_units.csv'
T2T_SDBED='/path/to/CHM13/SD/blocks.bed'
OUTPUT_FIG="/path/to/output/figure/Inv_breakpoints.pdf"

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

# Annotate inversions with the SD blocks they occur between
df['INV_Reg']=''
for idx1, row1 in bed.iterrows():
	for idx2, row2 in bed.iterrows():
		if idx2<=idx1:
			continue
		df.loc[(df.POS<=row1.End) & (df.POS>=row1.Start) & (df.END>=row2.Start) & (df.POS<=row2.End), 'INV_Reg']=f'{row1.Block}-{row2.Block}'

# Add colors for different INV regions
df['color']=df.INV_Reg.map({'BP1-BP2':'#8C86B7', 'BP1-BP3':'#96E2B8', 'BP2-BP3':'#37B2B7'})

df.sort_values(by=['INV_Reg', 'POS', 'END'], inplace=True)
df.reset_index(inplace=True)

df['y']=df.index.to_list()
df.loc[df.INV_Reg=='BP1-BP3', 'y']=df[df.INV_Reg=='BP1-BP3'].y+1
df.loc[df.INV_Reg=='BP2-BP3', 'y']=df[df.INV_Reg=='BP2-BP3'].y+2

# Plot inversions
fig, axs=plt.subplots(nrows=2, sharex=True, figsize=(4, 2), height_ratios=[5, 1])

ax=axs[0]
for idx, row in df.iterrows():
	ax.plot([row.POS, row.END], [row.y, row.y], color=row.color, lw=1)

ticks=[0]
while True:
	val=ticks[-1]
	if val>(end-start):
		break
	ticks.append(val+500000)
ticks=ticks[0:-1]
ax.set_xticks(ticks, ticks)
ax.grid(which='major', alpha=0.5)
ax.set_yticks([], [])

for sp in ['top', 'bottom', 'left', 'right']:
	ax.spines[sp].set_visible(False)

# Plot duplicons
ax=axs[1]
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
	ax.plot([row.Start, row.End], [0, 0], color=row.color, lw=10)

for sp in ['top', 'bottom', 'left', 'right']:
	ax.spines[sp].set_visible(False)
ax.set_xticks(ticks, ticks)
ax.grid(which='major', alpha=0.5)
ax.set_yticks([], [])

plt.tight_layout(pad=0)
plt.savefig(OUTPUT_FIG)
plt.close()
