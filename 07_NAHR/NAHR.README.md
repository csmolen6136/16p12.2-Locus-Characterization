Scripts in this folder identify recombination events in 16p12.1 deletion probands.

# Scripts
_01_filter_PAV.sh_: Identifies haplotype-informative SNPs/SNVs in 16p12.1 deletion proband 16p12.2 locus haplotypes. <br>
_02_LRPhase.sh_: Use LRPhase to assign reads to each haplotype in probands. <br>
_03_parent_filter.sh_: Identify haplotype-informative SNPs/SNVs in parents of origin for the 16p12.1 deletion allele. <br>
_04_LRPgase_parent.sh_: Use LRPhase to assign proband 16p12.1 deletion haplotype reads to parental haplotypes. <br>
_05_align_reads.sh_: Align parental haplotype-assigned reads to the 16p12.2 locus in probands. <br>
_06_plot_reads.py_: Plot aligned reads. <br>
