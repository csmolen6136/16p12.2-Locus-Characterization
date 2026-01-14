import pandas as pd

import colorsys

import matplotlib.pyplot as plt
plt.rcParams['pdf.fonttype']=42

# Identify duplicons present multiple times in CHM13
# And find their locations in all haplotypes

# Input and output
LEN=20000
BEDPE=f'/path/to/Pangenome_Graph/All_blocks/Untangled_PGG_{LEN}.bedpe'
OUTPUT_DIR='/path/to/Pangenome_Graph/Duplicon'

# Load regions
bedpe=pd.read_csv(BEDPE, sep='\t')

# Find regions of self-alignment in T2T#1#BP1
sbed=bedpe[bedpe['#query.name'].str.contains('T2T#1#')]

sbed['qid']=sbed['#query.name']+':'+sbed['query.start'].astype(str)+'-'+sbed['query.end'].astype(str)
sbed['rid']=sbed['ref.name']+':'+sbed['ref.start'].astype(str)+'-'+sbed['ref.end'].astype(str)

bedpe=bedpe[(bedpe['nth.best']==1) & (~bedpe['#query.name'].str.contains('T2T#1#'))]
df=pd.DataFrame(bedpe[['ref.name', 'ref.start', 'ref.end']].value_counts())
df.reset_index(inplace=True)

# Collapse any repeats that overlap with one another in T2T BP1
sbed=pd.merge(sbed, df, on=['ref.name', 'ref.start', 'ref.end'], how='inner')
sbed.sort_values(by=['count', 'ref.start'], inplace=True)
sbed.reset_index(inplace=True, drop=True)

groups=[]
for idx, row in sbed.iterrows():
	rname=row['ref.name']
	rs=row['ref.start']
	re=row['ref.end']
	qname=row['#query.name']
	qs=row['query.start']
	qe=row['query.end']

	over=sbed[((sbed['ref.name']==rname) & (sbed['ref.start']==rs) & (sbed['ref.end']==re)) | ((sbed['#query.name']==qname) & (sbed['query.start']==qs) & (sbed['query.end']==qe))  | ((sbed['ref.name']==qname) & (sbed['ref.start']==qs) & (sbed['ref.end']==qe)) | ((sbed['#query.name']==rname) & (sbed['query.start']==rs) & (sbed['query.end']==re))]
	groups.append('|'.join(sorted([str(i) for i in list(over.index.unique())])))
sbed['groups']=groups

final_groups=[]
for g1 in set(groups):
	outlst=[]
	for g2 in set(groups):
		gl1=set(g1.split('|'))
		gl2=set(g2.split('|'))
		if len(gl1.intersection(gl2))>0:
			outlst+=(list(gl1)+list(gl2))
	outlst=sorted(list(set(outlst)))
	if outlst in final_groups:
		continue
	else:
		final_groups.append([int(i) for i in outlst])

# Assign duplicon IDs based on groups
sbed['Duplicon']=''
i=1
for fg in final_groups:
	sbed.loc[fg, 'Duplicon']=f'R{i}'
	i+=1

# Define orientation of duplicons
rev_map={'-':'+', '+':'-'}
sbed.sort_values(by=['count', 'ref.name', 'ref.start', 'ref.end'], ascending=[False, True, True, True], inplace=True)

id_map={}
for idx, row in sbed.iterrows():
	rid=row.rid
	qid=row.qid
	if qid in id_map.keys():
		continue
	if rid not in id_map.keys() and qid not in id_map.keys():
		id_map[rid]='+'
		id_map[qid]=row.inv
	elif rid in id_map.keys():
		rinv=id_map[rid]
		if row.inv=='-':
			rinv=rev_map[rinv]
		id_map[qid]=rinv

# Parse duplicon regions
ddf=pd.DataFrame({'DID':sbed.qid.to_list()+sbed.rid.to_list(), 'Duplicon':sbed.Duplicon.to_list()+sbed.Duplicon.to_list()})
ddf['strand']=ddf.DID.map(id_map)
ddf.drop_duplicates(inplace=True)
ddf.sort_values(by=['DID', 'strand'], inplace=True)

# Restrict to Duplicons found multiple times in T2T
dups=ddf.Duplicon.value_counts()
dups=dups[dups>=2]
ddf=ddf[ddf.Duplicon.isin(dups.index.to_list())]

# Annotate all haplotypes
ddf['Duplicon']=ddf.Duplicon+ddf.strand

ddf['ref.name']=ddf.DID.str.split(':', expand=True)[0]
ddf['ref.start']=ddf.DID.str.split(':', expand=True)[1].str.split('-', expand=True)[0].astype(int)
ddf['ref.end']=ddf.DID.str.split(':', expand=True)[1].str.split('-', expand=True)[1].astype(int)

# Calc length
ddf['Length']=ddf['ref.end']-ddf['ref.start']

bedpe=pd.merge(bedpe, ddf, on=['ref.name', 'ref.start', 'ref.end'], how='left')
bedpe=bedpe[~bedpe.Duplicon.isnull()]

# Flip the strand on any negative Duplicon and rename Duplicon
bedpe.loc[bedpe.Duplicon.str.contains('-'), 'inv']=bedpe[bedpe.Duplicon.str.contains('-')].inv.map({'-':'+', '+':'-'})
bedpe.Duplicon=bedpe.Duplicon.str.replace('[-+]', '', regex=True)

# Order units by frequency
df=pd.DataFrame(bedpe.Duplicon.value_counts())
df.reset_index(inplace=True)

# Define colors for Duplicon
n=df.shape[0]
colors = []
for i in range(n):
	hue = i/n
	saturation=0.7
	lightness=0.7
	if i%2==0:
		saturation=0.7
		lightness=0.5
		
	r, g, b = colorsys.hls_to_rgb(hue, lightness, saturation)
	hex_color = '#%02x%02x%02x' % (int(r * 255), int(g * 255), int(b * 255))
	colors.append(hex_color)
df['color']=colors
df['D']=[f'D{i+1}' for i in df.index.to_list()]

# Update BEDPE file to replace Duplicon units with unit identifiers
bedpe=pd.merge(bedpe, df, on=['Duplicon'], how='left')

ddf=pd.merge(ddf, bedpe[['ref.name', 'ref.start', 'ref.end', 'D']], on=['ref.name', 'ref.start', 'ref.end'], how='left')
ddf.drop_duplicates(inplace=True)

# Save
bedpe=bedpe[['#query.name', 'query.start', 'query.end', 'inv', 'D', 'color']]
bedpe.drop_duplicates(inplace=True)
bedpe.columns=['Sample', 'Start', 'End', 'Strand', 'Duplicon', 'color']

bedpe.to_csv(f'{OUTPUT_DIR}/Duplicon_units.csv', index=False)

# Save the base units
lens=[]
for d in df.D.to_list():
	l=ddf[ddf.D==d].Length.mean()
	lens.append(l)
df['Length']=lens
df=df[['D', 'color', 'Length']]
df.to_csv(f'{OUTPUT_DIR}/Duplicons.csv', index=False)

# Save the duplicon locations in CHM13
ddf[['ref.name', 'ref.start', 'ref.end', 'strand', 'D']].to_csv(f'{OUTPUT_DIR}/CHM13_Duplicon.csv', index=False)

