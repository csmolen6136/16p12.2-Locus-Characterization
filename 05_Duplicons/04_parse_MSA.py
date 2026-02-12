import pandas as pd

# Parse MSA per duplicon
# To identify the longest segment with gaps < 500 bp

# Inputs and outputs
MSA_LOC="/path/to/MSA/directory"

GAP_LEN=500
SEGLEN=1000
GAP_PROP=0.1

# Parse per duplicon
for i in range(1, 12):
    dup=f'D{i}'
    msa=f'{MSA_LOC}/{dup}/{dup}.MSA.fa'
    dat={}
    seq=''
    with open(msa, 'r') as infile:
        for line in infile.readlines():
            line=line.rstrip()
            if line[0]=='>':
                if seq!='':
                    dat[name]=list(seq)
                name=line.replace('>', '')
                seq=''
            else:
                seq+=line
    dat[name]=list(seq)

    df=pd.DataFrame(dat)
    
    # Identify lengths with no gaps
    seqs=df.columns.to_list()
    df['Gap_col']=((df[seqs]=='-').any(axis=1)).astype(int)

    df['Group']=df.Gap_col.ne(df.Gap_col.shift()).cumsum()
    df=df.groupby(['Group', 'Gap_col'], as_index=False).agg(''.join)
    
    df['Gap_len']=df[seqs[0]].str.len()
    df.loc[df.Gap_col==0, 'Gap_len']=0
    df['Length']=df[seqs[0]].str.len()

    # Walk through sequences to identify the longest sequence with total gaps < 500 bp
    segdat=[]
    for idx, row in df.iterrows():
        if row.Gap_col==1:
            continue
        seqlen=row.Length
        gaplen=row.Gap_len

        nextidx=idx+1
        while True:
            if nextidx>=df.shape[0]:
                segdat.append([idx, nextidx-1, seqlen, gaplen])
                break
            newgap=df.iloc[nextidx].Gap_len
            newseq=df.iloc[nextidx].Length
        
            if gaplen+newgap>GAP_LEN:
                segdat.append([idx, nextidx-1, seqlen, gaplen])
                break

            seqlen+=newseq
            gaplen+=newgap

            nextidx+=1
    segdf=pd.DataFrame(segdat, columns=['Start_idx', 'End_idx', 'Length', 'Gap_length'])
    segdf['Gap_prop']=segdf.Gap_length/segdf.Length
    segdf.sort_values(by=['Length', 'Gap_prop'], ascending=False, inplace=True)
    segdf.reset_index(inplace=True, drop=True)

    # Restrict to segments > 1kb where gaps are less than 40% of the length
    segdf=segdf[segdf.Length>=SEGLEN]
    segdf=segdf[segdf.Gap_prop<=GAP_PROP]

    # Identify all non-overlapping segments
    keep=[]
    taken_idx=[]
    for idx, row in segdf.iterrows():
        sidx=row.Start_idx
        eidx=row.End_idx

        skip=False
        for ti in taken_idx:
            if sidx>=ti[0] and sidx<=ti[1]:
                skip=True
                break
            if eidx>=ti[0] and eidx<=ti[1]:
                skip=True
                break

        if skip:
            keep.append(False)
        else:
            keep.append(True)
            taken_idx.append([sidx, eidx])
    segdf['keep']=keep
    segdf=segdf[keep]
    segdf.reset_index(inplace=True, drop=True)

    print(segdf)
    # Save FASTA of all copies of each segment
    for idx, row in segdf.iterrows():
        if segdf.shape[0]>1:
            segname=f'{dup}_S{idx}'
        else:
            segname=dup
        sdf=df.iloc[row.Start_idx:row.End_idx+1]
        with open(f'{MSA_LOC}/{dup}/{segname}.gapmin.fa', 'w') as outfile:
            for seq in seqs:
                outfile.write('>'+seq+'\n')
                sequence=''.join(sdf[seq].to_list())
                start=0
                end=start+100
                while end<len(sequence):
                    outfile.write(sequence[start:end]+'\n')
                    start+=100
                    end+=100
                outfile.write(sequence[start:len(sequence)+1]+'\n')






