#!/usr/bin/env python3

# Prepare json input files for WDL vcf_rm_filtered workflow 

import os
import json
import pandas as pd

# ---

# absolute path is required in the json input files for WDL

root = '../..'

vcf_root = os.path.join(root, 'mutect2')
bam_root = os.path.join(root, 'bam')
ref_root = os.path.join(root, 'ref')
infname = os.path.join(root, 'annot/rcc-wes_sample-info_stage1.tsv')

ref_fname = 'Homo_sapiens_assembly38'

out_dir = 'inputs'

if not os.path.exists(out_dir):
    os.makedirs(out_dir)

sample_pd = pd.read_csv(infname, sep='\t')

samples = []
for sample_id in sample_pd['sample_id']:
    if not sample_id[0:2] == "BC":
        samples.append(
            {
                'sample_id': sample_id,
                'bam': sample_id + '.bam',
                'bai': sample_id + '.bai',
                'vcf': sample_id + '-filtered.vcf',
                'snv': sample_id + '.snv'
            }
        )

vcf_fpath = os.path.abspath(vcf_root)
bam_fpath = os.path.abspath(bam_root)
ref_fpath = os.path.abspath(os.path.join(ref_root, ref_fname))

# base wdl input
base = {}

# write wdl input json file for each sample
for x in samples:
    out = base.copy()
    out['vcf_rm_filtered.sample_id'] = x['sample_id']
    out['vcf_rm_filtered.vcf'] =  os.path.join(vcf_fpath, x['vcf'])
    out['vcf_rm_filtered.vcf_index'] =  os.path.join(vcf_fpath, x['vcf'] + '.idx')
    out_path = os.path.join(out_dir, x['sample_id'] + '.inputs')
    with open(out_path, 'w') as outf:
        outf.write(json.dumps(out, indent=True, sort_keys=True))

