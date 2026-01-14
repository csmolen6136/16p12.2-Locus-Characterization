Scripts in this folder create pangenome graphs of SD block sequences identified in 03_SD_Blocks

# Scripts
_01_PGGB.sh_: Creates pangenome graphs from all SD block sequences and uses ODGI to untangle the pangenome to identify blocks of >=20kb shared across haplotypes <br>
_02_find_duplicons.py_: Identify duplicons present in multiple copies in CHM13 from the untangles pangenome <br>
_03_plot_duplicons.py_: Plot duplicons in example SD blocks from each cluster identified in 04_SD_clustering. Related to Fig. 2B. <br>
_04_hap_duplicons.py_: Plot duplicons in entire haplotypes showcasing the most common SD block cluster combinations. Related to Fig. 2C. <br>
_05_deletion_duplicons.py_: Plot duplicons in 16p12.1 deletion haplotypes and parent of origin haplotypes. Related to Fig. 3A-B. <br>
_06_T2T_fasta.py_: Extract duplicon sequence from CHM13 as FASTA. <br>
