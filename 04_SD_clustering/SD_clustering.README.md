Scripts in this folder create pangenome graphs of SD block sequences identified in 03_SD_Blocks

# Scripts
_01_PGGB.sh_: Creates pangenome graphs from the SD block sequences identified in 03_SD_Blocks and uses ODGI to calculate distances between pairs of sequences. <br>
_02_clustering.py_: Perform hierarchical clustering on distances from 01_PGGB.sh to identify clusters of SD block architecture. <br>
_03_PGGB_all.sh_: Creates a pangenome graph for all SD block sequences and uses ODGI to calculate distances between pairs of sequences. <br>
_04_block_dendorgram.py_: Perform hierarchical clustering on the similarity distances from ODGI and generate a dendrogram. <br>

# Files
_EXAMPLE_BP1_coord.txt_: An example file containing the input data needed for script 01_PGGB.sh
