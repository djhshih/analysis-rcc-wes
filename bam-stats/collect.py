#!/usr/bin/env python3

import os
import pandas as pd
import glob

indir = '.'

# list all .txt files
files = glob.glob('*.bam.txt')

stats = []
fields = None
samples = []
for x in files:
    samples.append(x.split('.')[0])
    table = pd.read_csv(os.path.join(indir, '%s' % x), sep ='\t', header = None, usecols=[0, 1], dtype={0:'str', 1:'object'})
    if fields is None:
        # save field names
        fields = table.iloc[:,0].tolist()
    # save stats
    stats.append(table.iloc[:,1].tolist())

# sanitize the field names
fields = [x.replace(' ', '_').strip(':').replace('(', '').replace(')', '') for x in fields]

merged = pd.DataFrame(stats, columns=fields)
merged.index = samples
merged.index.names = ['sample_id']

merged.to_csv("bam-stats-summary.tsv", sep="\t", header=True)

