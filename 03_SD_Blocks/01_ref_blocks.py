import pandas as pd

# Define SD blocks from the T2T CHM13 annotations in the 16p12 region
# Do this by identifying runs of SDs separated by less than 100bp

# Input and output
SD_ANNO="/path/to/CHM13/segmental/duplications.bed" # SDs identified by Vollger et al. Science 2022 and available from the UCSC Genome Browser
OUTPUT='/path/to/output/SD/blocks/bedfile.bed'
START_POS=int(21000000)
END_POS=int(23500000)
gap=int(100)

# Load data
df=pd.read_csv(SD_ANNO, sep='\t', header=None, names=['Chr', 'Start', 'End', 'SDname', 'score', 'strand', 'thickStart', 'thickEnd', 'itemRgb'])
df.Start=df.Start.astype(int)
df.End=df.End.astype(int)
print(df.shape)

# Filter annotations to those in the 16p12 locus
df=df[df.Chr=='chr16']
df=df[(df.Start>=START_POS) | ((df.End>=START_POS) & (df.Start<START_POS))]
df=df[(df.End<=END_POS) | ((df.End>END_POS) & (df.Start<=END_POS))]

# Collapse blocks by collapsing blocks separated by less than gap
df.sort_values(by=['Start', 'End'], inplace=True)
df.reset_index(inplace=True, drop=True)

df['num_SDs']=1

while True:
	# Shift data
	df['start_shift']=df.Start.shift(-1)
	df['end_shift']=df.End.shift(-1)

	# Define overlaps
	df['overlap']=((df.start_shift-gap)<=df.End)
	df['is_overlapped']=df.overlap.shift(1)
	df.loc[df.is_overlapped.isnull(), 'is_overlapped']=False

	# Check if overlaps still exist
	# If not, exit
	if df[df.overlap].shape[0]==0:
		break

	# Resolve overlaps
	df.loc[df.overlap, 'Start']=df[df.overlap][['Start', 'start_shift']].min(axis=1)
	df.loc[df.overlap, 'End']=df[df.overlap][['End', 'end_shift']].max(axis=1)
	df.loc[df.overlap, 'num_SDs']=df[df.overlap].num_SDs+1
	
	# Drop unneeded columns
	df=df[~((df.is_overlapped) & (~df.overlap))]

# Restrict to blocks with multiple SDs
df=df[df.num_SDs>1]

# Finalize the SD blocks and give names
df=df[['Chr', 'Start', "End"]]
df.reset_index(inplace=True, drop=True)
df['Block']=[f'BP{i+1}' for i in range(df.shape[0])]

# Change Chr to match downloaded genome
df['Chr']='CP068262.2'

print(df)

# Save
df.to_csv(OUTPUT, sep='\t', header=None, index=False)
