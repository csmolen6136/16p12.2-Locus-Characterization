import pandas as pd
import numpy as np

import scipy.cluster.hierarchy as hc
from scipy.spatial.distance import squareform

import seaborn as sns
import matplotlib.pyplot as plt

plt.rcParams['pdf.fonttype']=42

# Perform hierarchical clustering on distances from ODGI

# Input and output
SIM='/path/to/Pangenome_Graph/All_blocks/odgi_similarity.tsv'
OUTPUT_FIG='/path/to/output/figure/distance_dendrogram.pdf'

# Load Similarity scores
distdf=pd.read_csv(SIM, sep='\t')
# Pivot and make symmetric
mat=distdf.pivot(index='group.a', columns='group.b', values='jaccard.distance')
distmat=mat.fillna(10)
# Extract labels
block_lab=pd.DataFrame({'MASHID':distmat.index.to_list()})
block_lab['Block']=block_lab.MASHID.str.split('#', expand=True)[2].str.split('P', expand=True)[1].astype(int)

# Cluster
cond=squareform(distmat)
clust=hc.average(cond)

fig, axs=plt.subplots(nrows=2, figsize=(9, 3), height_ratios=[10, 1])
dn=hc.dendrogram(clust, no_labels=True, ax=axs[0], link_color_func=lambda x: 'k')
order=[distmat.index[i] for i in dn['leaves']]

block_lab=block_lab.loc[order]

sns.heatmap(block_lab[['Block']].T, cmap=['#EB8A90', '#2D82B7', '#42E2B8'], linewidths=0, cbar=False, ax=axs[1],
			xticklabels=False, yticklabels=False)

for a in ['top', 'left', 'right', 'bottom']:
	axs[1].spines[a].set_visible(False)
for a in ['top', 'right', 'bottom']:
	axs[0].spines[a].set_visible(False)

plt.tight_layout(pad=0)
plt.savefig(OUTPUT_FIG, dpi=1000)
plt.close()
