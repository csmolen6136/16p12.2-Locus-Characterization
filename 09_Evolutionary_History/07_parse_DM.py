import pandas as pd

import colorsys
import random

# Parse DupMasker outputs for all species

# Input and output
DM_DIR='/path/to/input/directory/RepeatMasker'
OUTPUT_DIR='/path/to/output/directory/Parsed_RM'

species=['T2T', 'Chimpanzee', 'Bonobo', 'Gorilla', 'Orangutan_B', 'Orangutan_S', 'Siamang', 'Macaque']

# Parse by species
specstat=pd.DataFrame({'SDID':[]})
for spec in species:
	# Load SD duplicons
	dm=pd.read_csv(f'{DM_DIR}/{spec}/{spec}.16p12.fa.masked.duplicons', sep='\s+', header=None,
					names=['SW_score', 'perc_div', 'pec_del', 'perc_ins', 'q_name', 'start', 'end', 'left', 'C', 'SDID', 'sdid_start', 'sdid_end', 'sdid_left', 'opt'])
	# Parse forward and reverse orientations
	invdm=dm[dm.C=='C']
	invdm.columns=['SW_score', 'perc_div', 'pec_del', 'perc_ins', 'q_name', 'start', 'end', 'left', 'C', 'SDID', 'sdid_left', 'sdid_end', 'sdid_start', 'opt']
	dm=dm[dm.C!='C']
	dm.columns=['SW_score', 'perc_div', 'pec_del', 'perc_ins', 'q_name', 'start', 'end', 'left', 'SDID', 'sdid_start', 'sdid_end', 'sdid_left', 'opt', 'EMPTY']
 
	invdm['strand']='-'
	dm['strand']='+'

	dm=pd.concat([dm, invdm])
	dm=dm[['q_name', 'start', 'end', 'SDID', 'strand', 'SW_score', 'perc_div', 'pec_del', 'perc_ins']]

	# Parse SDID
	dm.SDID=dm.SDID.str.extract('SD(\d{1,})|')

	# Sort
	dm.sort_values(by=['start', 'end'], inplace=True)

	# Save parsed output
	dm.to_csv(f'{OUTPUT_DIR}/{spec}.DM.parsed.csv', index=False)

