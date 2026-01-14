import pandas as pd
import numpy as np

import scipy.cluster.hierarchy as hc
from scipy.spatial.distance import squareform

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

import matplotlib.cm as cm
import matplotlib.colors as col

# Perform hierarchical clustering on distances from pangenome graph

# Input and output
INPUT_DIR='/path/to/Pangenome_Graph/By_Block/'
OUTPUT_DIR='/path/to/Pangenome_Graph/Clustering'

# Run the clustering once to observe the distribution
# Then, decide on where to cut the dendrograms
cutpoints={'BP1':0.017, 'BP2':0.02, 'BP3':0.02}

# Set up output PDFs
pdf=PdfPages(f'{OUTPUT_DIR}/clustering_dendrograms.pdf')

# Set up colors for dendrogram
colors = cm.gist_rainbow(np.arange(0, 1, 0.01)) 
colorlst=[]
for i in range(len(colors)):
    colorlst.append(col.to_hex(colors[i]))
hc.set_link_color_palette(colorlst)

# For each block
outdf=pd.DataFrame({'Sample':[]})
for block in ['BP1', 'BP2', 'BP3']:

	# Load data
	distdf=pd.read_csv(f'{INPUT_DIR}/{block}/{block}.odgi_similarity.tsv', sep='\t')

	# Pivot and make symmetric
	mat=distdf.pivot(index='group.a', columns='group.b', values='jaccard.distance')
	distmat=mat.combine_first(mat.T)
	distmat.fillna(0, inplace=True)

	# Condense
	cond=squareform(distmat)

	# Hierarchical clustering
	clust=hc.average(cond)

	# Cut the tree at chosen values
	clust_cut=hc.cut_tree(clust, height=cutpoints[block])
	
	# Plot
	fig, axs = plt.subplots(nrows=2, ncols=1, figsize=(10, 5))
	for i in range(2):
		dn=hc.dendrogram(clust, color_threshold=cutpoints[block], ax=axs[i],
							no_labels=True, above_threshold_color='k')
		axs[i].grid(visible=True, which='both', axis='y')
		# Plot the cut-points
		axs[i].axhline(y=cutpoints[block], color='k')
	plt.title(block)

	axs[1].set_ylim(0, 0.03)

	pdf.savefig()
	plt.close()

	# Get cluster assignments from dendrogram
	dndf=pd.DataFrame({'idx':dn['leaves'], block:dn['leaves_color_list']})
	dndf[block]=dndf[block].apply(lambda x: str(colorlst.index(x)) if x in colorlst else 'Singleton')
	print(dndf[block].value_counts())

	# Parse samples
	sampdf=pd.read_csv(f'{INPUT_DIR}/{block}_coord.txt', sep='\t', header=None, names=['Sample', 'FASTA', 'Chrom', 'Start', 'End', 'Name'])

	dndf['Sample']=dndf.idx.map(dict(zip([i for i in range(dndf.shape[0])], distmat.index.to_list())))
	dndf['Sample']=dndf.Sample.map(dict(zip(sampdf.Name.to_list(), sampdf.Sample.to_list())))

	# Add to dataframe
	outdf=pd.merge(outdf, dndf[['Sample', block]], on='Sample', how='outer')
pdf.close()

# Save cluster assignments
outdf.to_csv(f'{OUTPUT_DIR}/odgi_clusters.csv', index=False)
