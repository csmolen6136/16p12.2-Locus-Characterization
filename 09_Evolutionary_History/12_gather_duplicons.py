import pandas as pd

# Load locations of duplicons across all species

# Inputs and outputs
DATA_LOC="/path/to/MSA/directory/Species_MSA"
KAR_BED='/path/to/CHM13/cytobands/chm13v2.0_cytobands_allchrs.bed.gz' # File was downloaded from http://t2t.gi.ucsc.edu/chm13/hub/t2t-chm13-v2.0/download/chm13v2.0_cytobands_allchrs.bed.gz
OUTPUT="/path/to/output/directory/Duplicon_locations.csv"

dups=[f'D{i}' for i in range(1, 12)]
species=['T2T', 'Bonobo', 'Chimpanzee', 'Gorilla', 'Orangutan_B', 'Orangutan_S', 'Siamang', 'Macaque']

# Load data
df=pd.DataFrame()
for dup in dups:
	for spec in species:
		filename=f'{DATA_LOC}/{dup}/{spec}.{dup}.bed'
		sdf=pd.read_csv(filename, sep='\t', header=None, names=['Chr', 'Start', 'End', 'Strand', 'Num'])
		sdf['Species']=spec
		sdf['Duplicon']=dup
		sdf['DID']=spec+'_'+dup+'_'+sdf.Num.astype(str) # Duplicon ID in the MSA and phylogenetic tree
		df=pd.concat([df, sdf])

# Clean up annotations
df.Species=pd.Categorical(df.Species, species)
df.Duplicon=pd.Categorical(df.Duplicon, dups)

chrom_map={'NC_073267.2':'chr18', 'NC_072416.2':'chr18', 'CP068262.2':'chr16', 'NC_073242.2':'chr18', 'NC_072003.2':'chr18', 'NC_072391.2':'chr18',
			'NC_071999.2':'chr14', 'NC_072387.2':'chr14', 'NC_072433.2':'chr11', 'NC_072440.2':'chr18', 'NC_072383.2':'chr10', 'NC_072404.2':'chr6',
			'NC_073255.2':'chr6', 'NC_071995.2':'chr10', 'NC_073268.2':'chr19', 'CP068260.2':'chr18', 'NC_072417.2':'chr19', 'NC_072415.2':'chr17',
			'NC_073244.2':'chr20', 'NC_073241.2':'chr17', 'NC_072382.2':'chr9', 'NC_071994.2':'chr9', 'NC_133425.1':'chr20'}
df['Chrom']=df.Chr.map(chrom_map)

# Annotate cytobands for human duplicons
kbed=pd.read_csv(KAR_BED, sep='\t', compression='gzip', header=None, names=['Chrom', 'Start', 'End', 'Cytoband', 'Stain'])
df['Cytoband']=''
for idx, row in kbed.iterrows():
	df.loc[(df.Chrom==row.Chrom) & (df.Start>=row.Start) & (df.End<=row.End) & (df.Species=='T2T'), 'Cytoband']=row.Cytoband
# Manually correct one missing
df.loc[(df.Species=='T2T') & (df.Cytoband==''), 'Cytoband']='p11.2'

# Assign IDs based on location
df.sort_values(by=['Duplicon', 'Species', 'Chrom', 'Start', 'End'], inplace=True)
df.reset_index(inplace=True, drop=True)

df['Species_code']=df.Species.map({'T2T':'HSA', 'Bonobo':'PPA', 'Chimpanzee':'PTR', 'Gorilla':'GGO',
								   	'Orangutan_S':'PAB', 'Orangutan_B':'PPY', 'Siamang':'SSY', 'Macaque':'MMU'})

df['rel_cols']=df.Species.astype(str)+'_'+df.Chrom+df.Cytoband+'_'+df.Duplicon.astype(str)
rc_map={}
for rc in list(df.rel_cols.unique()):
	rc_map[rc]=df[df.rel_cols==rc].index.min()
df['group_min']=df.rel_cols.map(rc_map)
df['group_len']=df.rel_cols.map(df.rel_cols.value_counts().to_dict())
df['Num']=1+(df.index-df.group_min)

df['Dupcode']=df.Species_code.astype(str)+'_'+df.Chrom+df.Cytoband+'_'+df.Num.astype(str) # Duplicon ID in the figures and tables
df.loc[df.Species=='T2T', 'Dupcode']=df[df.Species=="T2T"].Dupcode.str.replace('chr', '')
df.loc[df.group_len==1, 'Dupcode']=df[df.group_len==1].Dupcode.str.replace('_1$', '', regex=True)

df=df[['Species', 'Chrom', 'Start', 'End', 'Strand', 'Duplicon', 'Dupcode', 'DID']]

# Save
df.to_csv(OUTPUT, index=False)

