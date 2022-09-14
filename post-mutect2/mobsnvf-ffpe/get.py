#!/usr/bin/env python3

import glob
import json
import csv
import re
import os

outdir = '.'


# dict mapping from uuid to sample_id
sids_d = {}
with open('../../submit/vcf_filter_mobsnvf_ffpe/uuids.tsv') as csvfile:
    reader = csv.reader(csvfile, delimiter='\t')
    # skip header row
    next(reader)
    for row in reader:
        sids_d[row[1]] = row[0]

# read workflow output jsons
jsons = glob.glob('json/*.json')

# get uuids list
p = re.compile('.*/(.*).json')
uuids = [p.search(j).group(1) for j in jsons]

for i in range(len(uuids)):
    u = uuids[i]

    # convert uuids to sample ids
    if u in sids_d:
        sid = sids_d[u]
    else:
        continue

    # try to read JSON output (may be empty)
    try:
        output = json.load(open(jsons[i]))
    except:
        continue

    spath = os.path.join(outdir, sid)
    if not os.path.exists(spath):
        os.makedirs(spath)
    for k, v in output.items():
        if v is not None:
            dest = os.path.join(spath, os.path.basename(v))
            if not os.path.exists(dest):
                os.link(v, dest)

