import pandas as pd
import sys

# Check if alignments from PAF represent single contiguous sequence
# If they do, return a BED file with coordinates
paf_file=sys.argv[1]
outfile=sys.argv[2]
species=sys.argv[3]

# Load PAF file and check sequences
paf=pd.read_csv(paf_file, header=None, sep='\t',
                names=['Chr', 'len', 'start', 'end', 'strand',
                        'QChr', 'Qlen', 'Qstart', 'Qend',
                        'nres', 'block_len', 'mapq', 'opt1', 'cigar'])

# Ensure sequence is only from one contig
chroms=paf.Chr.value_counts()
chrom=chroms.index.to_list()[0]

paf=paf[paf.Chr==chrom]

# For primates, take the largest contiguous sequence with gap<500kb
gap=500000

paf.sort_values(by=['start', 'end'], inplace=True)
paf.reset_index(inplace=True, drop=True)

while True:
	# Shift data
	paf['start_shift']=paf.start.shift(-1)
	paf['end_shift']=paf.end.shift(-1)

	# Define overlaps
	paf['overlap']=((paf.start_shift-gap)<=paf.end)
	paf['is_overlapped']=paf.overlap.shift(1)
	paf.loc[paf.is_overlapped.isnull(), 'is_overlapped']=False

	# Check if overlaps still exist
	# If not, exit
	if paf[paf.overlap].shape[0]==0:
		break

	# Resolve overlaps
	paf.loc[paf.overlap, 'start']=paf[paf.overlap][['start', 'start_shift']].min(axis=1)
	paf.loc[paf.overlap, 'end']=paf[paf.overlap][['end', 'end_shift']].max(axis=1)
	
	# Drop unneeded columns
	paf=paf[~((paf.is_overlapped) & (~paf.overlap))]

# Find longest sequence
paf['Length']=paf.end-paf.start
print(paf[['Chr', 'start', 'end', 'Length']])

maxlen=paf.Length.max()
paf=paf[paf.Length==maxlen]

# For Orangutans, add 500kb to end
if "Orangutan" in species:
	paf.end=paf.end+500000

# Save
paf[['Chr', 'start', 'end']].to_csv(outfile, sep='\t', index=False, header=False)
