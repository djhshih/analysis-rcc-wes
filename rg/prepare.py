#!/usr/bin/env python3

# Prepare read-group files for each sample

import os
import json
import pandas as pd

# ---

infname = '../annot/fastq-info.tsv'

fastq_pd = pd.read_csv(infname, sep='\t')

# ----

# organize dataframe by sample and
# create a list of list
# top level: by sample
# second level: by library
samples = []
for _, x in fastq_pd.groupby('sample_id'):
    rgs = [
        {
            'SM': x['sample_id'].iloc[i],
            'PL': 'ILLUMINA',
            'PU': x['platform_unit'].iloc[i],
            'ID': x['library'].iloc[i],
            'LB': x['library'].iloc[i],
        }
        for i in range(len(x.index))
        # only use read1
        if 'R1_001.fastq.gz' in x['fastq_file'].iloc[i]
    ]
    # use only first read group annotation
    samples.append(rgs)

# write read-groups file for each sample
for sample in samples:
    out_fname = sample[0]['SM'] + '.rg.txt'
    with open(out_fname, 'w') as outf:
        # use only the first read group
        lib = sample[0]
        print(lib)
        # each library has a read group entry
        rgs = [
            '@RG',
            'ID:' + lib['ID'],
            'SM:' + lib['SM'],
            'PL:' + lib['PL'],
            'PU:' + lib['PU'],
            'LB:' + lib['LB'],
        ]
        # write read group entry
        # add escape so that that tab and new-line characters
        # are printed literally (required by bwa mem -R)
        outf.write('\\t'.join(rgs))
    
