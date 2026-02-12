import pandas as pd

import matplotlib.pyplot as plt
plt.rcParams['pdf.fonttype']=42

# Plot the results of untangling the primate pangenome

# Input and output
BEDPE='/path/to/untangled/pangenome/output/Untangled_primate_PGG.bedpe'
BED_DIR='/path/to/primate/16p12.2/loci/directory/Subset_ROI'
OUTPUT_FIG='/path/to/output/figure/Primate_dotplot.pdf'
buffer=100000

start=21000000
end=23500000
species=['Chimpanzee', 'Bonobo', 'Gorilla', 'Orangutan_B', 'Orangutan_S', 'Siamang', 'Macaque']

# Load data
df=pd.read_csv(BEDPE, sep='\t')
df=df[df['#query.name']!='T2T#1#16p12.2']

# Convert T2T coordinates to genomic
df['ref.start']=df['ref.start']+start
df['ref.end']=df['ref.end']+start

# Plot
fig, axs=plt.subplots(nrows=2, ncols=3, sharey=True)
r=0
c=0
for i in range(len(species)):
	ax=axs[r, c]
	spec=species[i]

	subdf=df[df['#query.name'].str.contains(spec)].copy()

	# Load coordinates
	with open(f'{BED_DIR}/{spec}/{spec}.16p12_locus.2.bed', 'r') as bedfile:
			line=bedfile.readline().strip().split('\t')
			chrom=line[0]
			start=int(line[1])
			end=int(line[2])

	# Update locus coordinates
	subdf['query.start']=subdf['query.start']+start
	subdf['query.end']=subdf['query.end']+start

	# Plot
	for idx, row in subdf.iterrows():
		if row.inv=='+':
			x1=row['query.start']
			x2=row['query.end']
		elif row.inv=='-':
			x1=row['query.end']
			x2=row['query.start']
		ax.plot([x1, x2], [row['ref.start'], row['ref.end']], color='k', lw=1)
	ax.set_title(spec)
	ax.grid(which='major', alpha=0.5)

	c+=1
	if c>2:
		c=0
		r+=1

plt.tight_layout(pad=0.1)
plt.savefig(OUTPUT_FIG)
plt.close()
