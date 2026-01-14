Scripts in this folder describe the process for haplotype-phased whole genome assembly using hifiasm from PacBio HiFi reads for 16p12.1 deletion families.

# Scripts
_01_hifiasm.sh_: Uses hifiasm and yak to generate haplotype-phased whole genome assemblies. These are the primary assemblies used in the paper. <br>
_02_ragtag_scaffold.sh_: Scaffolds genome assemblies using RagTag. These assemblies are used only for analysis of 16p12.1 deletion breakpoints. <br>
_03_align.sh_: Uses Winnowmap to align HiFi reads to the CHM13 reference genome. <br>

