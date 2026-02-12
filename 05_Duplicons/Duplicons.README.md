Scripts in this folder create pangenome graphs of SD block sequences identified in 03_SD_Blocks

# Scripts
_01_PGGB.sh_: Creates pangenome graphs from all SD block sequences and uses ODGI to untangle the pangenome to identify blocks of >=20kb shared across haplotypes <br>
_02_find_duplicons.py_: Identify duplicons present in multiple copies in CHM13 from the untangles pangenome <br>
_03_duplicon_msa.sh_: Extract duplicon sequence and generate a multiple sequence alignmnet of each duplicon with MAFFT <br>
_04_parse_MSA.py_: From the MSA for each duplicon, extract the longest sequence with total gaps less than 500 bp <br>
_05_duplicon_consensus.sh_: Identify a core consensus sequence for each duplicon using EMBOSS cons <br>
_06_consensus_align.sh_: Align the duplicon consensus sequences to human 16p12.2 regions <br>
_07_parse_alignment.py_: Extract duplicon mappings with 95% sequence identity and gather summary statistics <br>
_08_plot_duplicons.py_: Plot duplicons in example SD blocks from each cluster identified in 04_SD_clustering. Related to Fig. 2C. <br>
_09_hap_duplicons.py_: Plot duplicons in entire haplotypes showcasing the most common SD block cluster combinations. Related to Fig. 2D. <br>
_10_deletion_duplicons.py_: Plot duplicons in 16p12.1 deletion haplotypes and parent of origin haplotypes. Related to Fig. 3A and 3C. <br>

