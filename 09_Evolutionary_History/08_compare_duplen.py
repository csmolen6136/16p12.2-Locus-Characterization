import pandas as pd

import matplotlib.pyplot as plt
plt.rcParams['pdf.fonttype']=42

# Characterize amount of duplicated region in each species

# Input and output
DUP_DIR='/path/to/parsed/DupMasker/Parsed_RM'
BED_DIR='/path/to/16p12.2/loci/Subset_ROI'
OUTPUT_DIR='/path/to/output/directory/'

species=['T2T', 'Chimpanzee', 'Bonobo', 'Gorilla', 'Orangutan_B', 'Orangutan_S', 'Siamang', 'Macaque']

# Calculate duplicated and unique sequence
lenlst=[]
for spec in species:
	# Get total length of the region
	if spec!='T2T':
		regbed=f'{BED_DIR}/{spec}/{spec}.16p12_locus.2.bed'
		with open(regbed, 'r') as bedfile:
			line=bedfile.readlines()[0].strip().split('\t')
			length=int(line[2])-int(line[1])
	else:
		length=2500000

	# Load data
	dupdf=pd.read_csv(f'{DUP_DIR}/{spec}.DM.parsed.csv')

	# Because of the region of consideration was expanded in orangutan cut the last 500000kb from the orangutan locus
	if 'Orangutan' in spec:
		length=length-500000
		end=int(line[2])
		dupdf=dupdf[dupdf.end<=end]

	# Calculate length of duplications
	dupdf['Length']=dupdf.end-dupdf.start
	dup_len=dupdf.Length.sum()
	
	lenlst.append([spec, length, dup_len])

lendf=pd.DataFrame(lenlst, columns=['Species', 'Haplen', 'Duplen'])
lendf['Unique_len']=lendf.Haplen-lendf.Duplen
lendf.to_csv(f'{OUTPUT_DIR}/25_dup_uniq_seq.csv', index=False)

# Make a plot of the unique and duplicated sequence in each species
# Plot length
lendf.sort_values(by=['Duplen'], inplace=True)
lendf.reset_index(inplace=True, drop=True)
xs=lendf.index.to_list()
for i in range(2):
	col=['Unique_len', 'Duplen'][i]
	color=['#CCCCCC', '#555555'][i]
	plt.bar(xs, lendf[col].to_list(), width=1, align='center', color=color)

	if i==0:
		xs=[i+9 for i in xs]

plt.ylabel('Length')
plt.xlabel('')
plt.xticks([i-9 for i in xs]+xs, lendf.Species.to_list()+lendf.Species.to_list(), rotation=90)
plt.savefig(f'{OUTPUT_DIR}/Dup_length.pdf')
plt.close()
