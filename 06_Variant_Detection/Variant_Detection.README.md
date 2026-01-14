Scripts in this folder run PAV on either whole genome assemblies or identified 16p12.2 loci to identify variants.

# Scripts
_01_PAV_whole_genome.sh_: Runs PAV on genome assemblies from 16p12.1 deletion families to identify variants, including the 16p12.1 deletion. <br>
_02_identify_del.sh_: Extract 16p12.1 deletion calls from PAV outputs from 16p12.1 deletion family genomes. <br>
_03_PAV_loci.sh_: Runs PAV on extracted 16p12.2 loci to identify variants, particularly inversions. <br>
_04_find_inv.sh_: Extract 16p12.2 locus inversions from PAV outputs from extracted 16p12.2 loci. <br>

# Files
files/ <br>
&nbsp;&nbsp; _config.json_: Config file provided to PAV. The only paramter is the location and name of the reference genome file, adjusted for use with singularity. <br>
&nbsp;&nbsp; _assemblies.tsv_: Example assembly file provided to PAV. For scaffolded genomes, both haplotypes would be provided for each sample. For 16p12.2 loci, each haplotype was treated as a separate sample. <br>
