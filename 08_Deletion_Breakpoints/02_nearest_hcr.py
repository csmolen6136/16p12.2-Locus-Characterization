import pandas as pd

import numpy as np

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
plt.rcParams['pdf.fonttype']=42

# Identify the nearest up and downstream HCR to 16p12.1 breakpoints

# Input and output files
BREAKPOINTS='/path/to/parsed/16p12.1/deletion/pav/calls.txt' # Obtained from script 06_Variant_Detection/02_identify_del.sh
RM='/path/to/chm13/RepeatMasker.bed' # Obtained from UCSC Genome Browser
GENES='/path/to/chm13/RefSeq/genes.gff3.gz' # Obtained from UCSC Genome Browser

OUTPUT_FILE='/path/to/output/directory/nearest_hcr.csv'
OUTPUT_FIG='/path/to/output/directory/HCR_breakpoint.pdf'

PROBANDS=['P1C_001', 'PC_317', 'PC_315', 'P1C_324', 'PC_316', 'PC_326']
BUFFER=1000

# Load data
df=pd.read_csv(BREAKPOINTS, sep='\t', header=None,
				names=['Sample', 'Chr', 'Start', 'End', 'QRY_REGION', 'SVType', 'SVlen', 'GT', 'ID'])

rmdf=pd.read_csv(RM, sep='\t')
rmdf=rmdf[['description']]
rmdf.description=rmdf.description.str.split(',')
rmdf=rmdf.explode('description')
rmdf.description=rmdf.description.str.replace(' +', ' ', regex=True)
cols=['score', 'perc_div', 'perc_del', 'perc_ins', 'chr',
		'query_start', 'query_end', 'query_left', 'strand', 'repeat_name',
		'repeat_class', 'repeat_start', 'repeat_end', 'repeat_left', 'ID', 'star']
rmdf[cols]=rmdf.description.str.split(' ', expand=True)

rmdf['query_start']=rmdf.query_start.astype(int)
rmdf['query_end']=rmdf.query_end.astype(int)

rmdf.sort_values(by=['query_start', 'query_end'], inplace=True)
rmdf.reset_index(inplace=True)

genedf=pd.read_csv(GENES, sep='\t', compression='gzip', comment='#', header=None,
					names=['seqid', 'source', 'type', 'start', 'end', 'score', 'strand', 'phase', 'attributes'])
genedf=genedf[genedf.seqid=='chr16']
genedf=genedf[(genedf.start>=21000000) & (genedf.end<=23500000)]
genedf=genedf[genedf.type.isin(['gene', 'exon'])]
genedf=genedf[(genedf.attributes.str.contains('gene_biotype=protein_coding')) | ((genedf.type=='exon') & (~genedf.attributes.str.contains('pseudogene')))]
genedf['gene_name']=genedf.attributes.str.split(';gene_name=', expand=True)[1].str.split(';', expand=True)[0]

# Restrict data to probands
df=df[df.Sample.isin(PROBANDS)]
df.reset_index(inplace=True, drop=True)

# Identify nearest repeat element
vals=['repeat_name', 'repeat_class', 'query_start', 'query_end', 'strand', 'buffer']
newdat={}
for stream in ['up', 'down']:
	for val in vals:
		newdat[f'{stream}_{val}']=[]

for idx, row in df.iterrows():
	buffer=10
	for i in range(2):
		stream=['up', 'down'][i]
		pos=[row.Start, row.End][i]

		while True:
			lo=pos-buffer
			hi=pos+buffer
			hcr=rmdf[((rmdf.query_start<=lo) & (rmdf.query_end>=lo)) | ((rmdf.query_start<=hi) & (rmdf.query_end>=hi))]
			
			if hcr.shape[0]==0:
				buffer+=1
				continue

			for val in vals:
				if val=='buffer':
					newdat[f'{stream}_{val}'].append(buffer)
					continue
				newdat[f'{stream}_{val}'].append('\n'.join(hcr[val].astype(str).to_list()))
			break

newdf=pd.DataFrame(newdat)
newdf.columns=['up_name', 'up_class', 'up_start', 'up_end', 'up_strand', 'up_buffer',
				'down_name', 'down_class', 'down_start', 'down_end', 'down_strand', 'down_buffer']
df=pd.merge(df, newdf, right_index=True, left_index=True)
df.to_csv(OUTPUT_FILE, index=False)

# Plot breakpoints with repeat elements

# Restrict to repeat elements within 1kb of breakpoints
rmdf['keep']=False
for pro in PROBANDS:
	upstream=df[df.Sample==pro].Start.to_list()[0]
	downstream=df[df.Sample==pro].End.to_list()[0]

	for stream in [upstream, downstream]:
		rmdf.loc[((rmdf.query_start>=(stream-BUFFER)) & (rmdf.query_start<=(stream+BUFFER))), 'keep']=True
		rmdf.loc[((rmdf.query_end>=(stream-BUFFER)) & (rmdf.query_end<=(stream+BUFFER))), 'keep']=True
rmdf=rmdf[rmdf.keep]

# Define colors for repeats
reps=sorted(list(rmdf.repeat_class.unique()))
cmap=plt.colormaps.get_cmap('turbo')
rep_colors=[cmap(x) for x in np.linspace(0, 1, len(reps))]
color_dict=dict(zip(reps, rep_colors))

rmdf['rep_idx']=rmdf.repeat_class.apply(lambda x: reps.index(x))
rmdf['color']=rmdf.repeat_class.map(color_dict)

pdf=PdfPages(OUTPUT_FIG)
fig, axs=plt.subplots(nrows=3, ncols=4, sharey=True)
r=0
c=0
for pro in PROBANDS:
	upstream=df[df.Sample==pro].Start.to_list()[0]
	downstream=df[df.Sample==pro].End.to_list()[0]

	for i in range(2):
		ax=axs[r, c]
		center=[upstream, downstream][i]
		xlab=['Upstream', 'Downstream'][i]
		start=center-BUFFER
		end=center+BUFFER

		# Add a vline for breakpoint
		ax.axvline(center, color='k', ls='--')

		# Add genes
		subgene=genedf[((genedf.start<=start) & (genedf.end>=start)) | ((genedf.start<=end) & (genedf.end>=end)) | ((genedf.start<=end) & (genedf.end>=start))].copy()
		subgene.reset_index(inplace=True, drop=True)
		subgene['y']=rmdf.rep_idx.max()+2+subgene.index.to_list()
		for idx, row in subgene.iterrows():
			if row.gene_name!=None:
				y=row.y
			gstart=row.start
			if row.start<start:
				gstart=start
			gend=row.end
			if row.end>end:
				gend=end
			lw=1
			if row.type=='exon':
				lw=5
			ax.plot([gstart, gend], [y, y], color='k', lw=lw)
			if row.type=='gene':
				ax.text((gstart+gend)/2, row.y+0.7, row.gene_name, ha='center', va='center', fontsize=8)

		# Add repeats
		subrep=rmdf[((rmdf.query_start<=start) & (rmdf.query_end>=start)) | ((rmdf.query_start<=end) & (rmdf.query_end>=end)) | ((rmdf.query_start<=end) & (rmdf.query_end>=start))].copy()
		for idx, row in subrep.iterrows():
			rstart=row.query_start
			rend=row.query_end
			if rstart<start:
				rstart=start
			if rend>end:
				rend=end
			ax.plot([rstart, rend], [row.rep_idx, row.rep_idx], color=row.color, lw=2)

		# Clean up plot
		ax.set_xticks([start, center-(BUFFER/2), center, center+(BUFFER/2), end], [f"-{int(BUFFER/1000)} kb", "", f"{xlab}\nbreakpoint\nchr16:{center}", "", f"+{int(BUFFER/1000)} kb"], fontsize=6)
		ax.grid(which='major', alpha=0.5)
		ax.set_yticks([], [])

		ax.set_xlim(start, end)
		ax.set_ylim(-1, rmdf.rep_idx.max()+5)
		ax.set_title(pro)

		c+=1
		if c==4:
			r+=1
			c=0

plt.tight_layout()
pdf.savefig()
plt.close()

fig, ax=plt.subplots()
leg_lines=[]
rmdf.drop_duplicates(subset=['repeat_class', 'color'], inplace=True)
for idx, row in rmdf.iterrows():
	leg_lines.append(Line2D([0], [0], color=row.color, lw=1))
ax.legend(leg_lines, rmdf.repeat_class.to_list())
pdf.savefig()
plt.close()

pdf.close()
