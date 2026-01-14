import pandas as pd
import sys

# Check if alignments from PAF represent single contiguous sequence
# If they do, return a BED file with coordinates
paf_file=sys.argv[1]
outfile=sys.argv[2]

threshold=50000

# Load PAF file and check sequences
paf=pd.read_csv(paf_file, header=None, sep='\t',
                names=['Chr', 'len', 'start', 'end', 'strand',
                        'QChr', 'Qlen', 'Qstart', 'Qend',
                        'nres', 'block_len', 'mapq', 'opt1', 'cigar'])

paf.sort_values(by=['start', 'end'], inplace=True)
paf.reset_index(inplace=True)

# Check for overlaps between sequences
# Count sequences as overlapping if they are separated by a gap < 100bp
paf['start_shift']=paf.start.shift(-1)

paf['overlap']=(paf.start_shift<=(paf.end+100))
paf.loc[paf.start_shift.isnull(), 'overlap']=True

if paf[~paf.overlap].shape[0]>0:
    print('PAF overlaps are not a contiguous sequence')
    exit()

# Check if all alignments are within 50kb of contig ends
paf['Start_check']=paf.start>=threshold
paf['End_check']=paf.end<=(paf.len-threshold)
paf['Contig_ends']=paf[['Start_check', 'End_check']].all(axis=1)

if paf[~paf.Contig_ends].shape[0]>0:
    print('Sequences occur too close to contig ends')
    exit()

chrom=paf.Chr.to_list()[0]
start=paf.start.min()
end=paf.end.max()
with open(outfile, 'w') as output:
    output.write(f'{chrom}\t{start}\t{end}\n')


