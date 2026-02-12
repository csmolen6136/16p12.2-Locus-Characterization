import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

plt.rcParams['pdf.fonttype']=42

# Plot locations of duplicons in primate chromosomes

# Input and output files
DUP_LOCS="/path/to/primate/duplicons/Duplicon_locations.csv"
GENOME_FEATURE_LOC="/path/to/Genome/feature/files" # Genome features include telomeres and centromeres and were dowloaded from UCSC custom tracks for each genome. Ape data is available here: https://github.com/marbl/T2T-Browser?tab=readme-ov-file. Macaque data is available here: https://github.com/zhang-shilong/T2T-MMU8
BED_LOC="/path/to/16p12.2/syntenic/regions/Subset_ROI"
OUTPUT_PDF="/path/to/output/directory/Chromosome_locations.pdf"

species=['T2T', 'Bonobo', 'Chimpanzee', 'Gorilla', 'Orangutan_B', 'Orangutan_S', 'Siamang', 'Macaque']

# Load data
df=pd.read_csv(DUP_LOCS)

# Map chromosome names
chrom_map={'NC_073267.2':'chr18', 'NC_072416.2':'chr18', 'CP068262.2':'chr16', 'NC_073242.2':'chr18', 'NC_072003.2':'chr18', 'NC_072391.2':'chr18',
			'NC_071999.2':'chr14', 'NC_072387.2':'chr14', 'NC_072433.2':'chr11', 'NC_072440.2':'chr18', 'NC_072383.2':'chr10', 'NC_072404.2':'chr6',
			'NC_073255.2':'chr6', 'NC_071995.2':'chr10', 'NC_073268.2':'chr19', 'CP068260.2':'chr18', 'NC_072417.2':'chr19', 'NC_072415.2':'chr17',
			'NC_073244.2':'chr20', 'NC_073241.2':'chr17', 'NC_072382.2':'chr9', 'NC_071994.2':'chr9', 'NC_133425.1':'chr20'}

# Add colors to duplicons
df['color']=df.Duplicon.map({'D1':'#d82626', 'D2':'#e8b77c', 'D3':'#c8d826', 'D4':'#a3e87c', 'D5':'#26d846', 'D6':'#7ce8ca',
							 'D7':'#26a8d8', 'D8':'#7c90e8', 'D9':'#6726d8', 'D10':'#de7ce8', 'D11':'#d82687'})

# PLot
pdf=PdfPages(OUTPUT_PDF)
for d in range(1, 12):
	dup=f'D{d}'
	fig, axs=plt.subplots(nrows=len(species), ncols=2, figsize=(20, 11), sharey='col', sharex='col', width_ratios=(1, 3))
	maxy=0
	for i in range(len(species)):
		spec=species[i]
		# Get duplicons in that species
		sdf=df[(df.Species==spec) & (df.Duplicon==dup)]
		if sdf.shape[0]==0:
			continue

		# Plot a zoom-in on the 16p12.2 region
		ax=axs[i, 0]
		if spec!='T2T':
			with open(f'{BED_LOC}/{spec}/{spec}.16p12_locus.2.bed', 'r') as bedfile:
				line=bedfile.readline().strip().split('\t')
				chrom_16p=chrom_map[line[0]]
				start_16p=int(line[1])
				end_16p=int(line[2])
		else:
			chrom_16p='chr16'
			start_16p=21000000
			end_16p=23500000
		
		# Plot duplicons in the 16p12.2 region
		sdf_16p=sdf[(sdf.Chrom==chrom_16p) & (sdf.Start>=start_16p) & (sdf.End<=end_16p)].copy()
		sdf_16p.Start=sdf_16p.Start-start_16p
		sdf_16p.End=sdf_16p.End-start_16p
		for idx, row in sdf_16p.iterrows():
			if row.Strand=='+':
				mark='>'
			else:
				mark='<'
			ax.plot((row.Start+row.End)/2, 0, markerfacecolor=row.color, marker=mark, markeredgecolor='k', markersize=10)
		ax.axhline(0, color='k', zorder=-1)
		ax.set_ylim(-0.05, 0.05)
		ax.set_xticks([], [])
		ax.set_yticks([], [])
		ax.set_xlabel('')
		ax.set_ylabel('')


		ax=axs[i, 1]
		# Get genomic features
		fdf=pd.read_csv(f'{GENOME_FEATURE_LOC}/{spec}_features.txt', sep='\t')
		fdf=fdf[fdf.name.isin(['TEL', 'CEN', 'Telo', 'Cen'])]
		fdf.sort_values(by=['#chrom', 'chromStart'], inplace=True)
		fdf['color']=fdf.name.map({'TEL':'#404040', 'CEN':'#b73535', 'Telo':'#404040', 'Cen':'#b73535'})

		chroms=sorted(list(sdf.Chrom.unique()))
		
		y=0
		for chrom in chroms:
			sfdf=fdf[(fdf['#chrom']==chrom) | (fdf['#chrom'].str.contains(f'{chrom}_hap1')) | (fdf['#chrom'].str.contains(f'{chrom}_pat_'))].copy()
			sfdf.reset_index(inplace=True, drop=True)

			# Plot centromeres and telomeres
			for idx, row in sfdf.iterrows():
				start=row.chromStart
				end=row.chromEnd

				if row['name'] in ['Telo', 'TEL']:
					xs=(start, end, end, start)
					ys=(y-0.25, y-0.25, y+0.25, y+0.25)
					ax.fill(xs, ys, facecolor=row.color, edgecolor='k')
				else:
					x1=(start, (start+end)/2, start, start)
					x2=(end, (start+end)/2, end, end)
					ys=(y-0.23, y, y+0.23, y-0.23)

					ax.fill(x1, ys, facecolor=row.color, edgecolor='k')
					ax.fill(x2, ys, facecolor=row.color, edgecolor='k')
				
				if idx<sfdf.index.max():
					start=row.chromEnd
					end=sfdf.iloc[idx+1].chromStart
					xs=(start, end, end, start)
					ys=(y-0.25, y-0.25, y+0.25, y+0.25)
					ax.fill(xs, ys, facecolor='#FFFFFF', edgecolor='k')
			ax.text(end+50000, y, chrom, color='k', ha='left', va='center')
			
			# Plot duplicons in chromosomes
			for idx, row in sdf.iterrows():
				start=row.Start
				end=row.End
				ax.plot([start, end], [y-0.25, y+0.25], color=row.color, lw=2)

			# If 16p chromosome, add box around 16p12.2 region
			if chrom==chrom_16p:
				ax.fill((start_16p, end_16p, end_16p, start_16p), (y-0.3, y-0.3, y+0.3, y+0.3), facecolor='None', edgecolor='k', lw=2)

			y+=1
		if y>maxy:
			maxy=y

		for sp in ['left', 'right', 'top', 'bottom']:
			ax.spines[sp].set_visible(False)

		ax.set_ylim(-0.5, maxy-0.5)
		ax.set_ylabel(spec)
		ax.set_yticks([], [])
		ax.set_xticks([], [])
		ax.set_xlabel('')
		
	pdf.savefig()
	plt.close()

pdf.close()




