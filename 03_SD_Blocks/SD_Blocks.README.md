Scripts in this folder identify SD blocks in the 16p12.2 sequences identified in 02_Identify_Region and assigns them labels based on SD blocks in CHM13.

# Scripts
_01_ref_blocks.py_: Identifies SD blocks in the CHM13 reference based on segmental duplications identified by Vollger et al. _Science_ 2022 <br>
_02_sd2fasta.sh_: Converts SD block coordinates in CHM13 to FASTA sequence <br>
_03_self_aln.sh_: Identifies SD blocks in 16p12.2 loci extracted from haplotype-phased assemblies and assigns identities based on CHM13 blocks <br>
_04_block_len.py_: Calculate block and haplotype lengths and summarize by ancestry. Related to Fig 2A-B. <br>
<br>
helper_scripts/ <br>
&nbsp;&nbsp; _parse_paf.R_: Uses SVbyEye to filter the haplotype self alignment and identify SD block coordinates. <br>
&nbsp;&nbsp; _parse_SD_aln.py_: Parses the results of aligning haplotype SD blocks to CHM13 SD blocks to assign SD block identities. <br>
&nbsp;&nbsp; _mash_parse.py_: Assigns SD blocks identities based on the Jaccard distance between them and the CHM13 blocks calculated by mash. <br>
&nbsp;&nbsp; _check_assignments.py_: Assigns SD block identities based on proximity of SD blocks to one another and checks the assignments from the three SD block assignment methods and reports the assignments agreed on by at least two methods. If no two methods agree, the script flags the blocks for manual assignment. <br>
