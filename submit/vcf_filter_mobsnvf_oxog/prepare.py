#!/usr/bin/env python3

# Prepare json input files for WDL vcf_filter_mobsnvf workflow 

import os
import json
import pandas as pd

# ---

# absolute path is required in the json input files for WDL

root = '../..'

vcf_root = os.path.join(root, 'post-mutect2', 'rm-filtered')
bam_root = os.path.join(root, 'bam')
ref_root = os.path.join(root, 'ref')
wdl_root = os.path.join(root, 'wdl')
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
                'vcf': sample_id + '_selected.vcf',
                'snv': sample_id + '.snv'
            }
        )

wdl_fpath = os.path.abspath(wdl_root)
vcf_fpath = os.path.abspath(vcf_root)
bam_fpath = os.path.abspath(bam_root)
ref_fpath = os.path.abspath(os.path.join(ref_root, ref_fname))

# base wdl input
base = {
        'vcf_filter_mobsnvf.damage_type': 'oxog',
        'vcf_filter_mobsnvf.snv_fdr_filter.rscript': wdl_fpath + '/' + 'fdr-failed.R',
        'vcf_filter_mobsnvf.snv_fdr_filter.fp_cut': 1e-8,
        'vcf_filter_mobsnvf.bam_phi_estimation.ref': ref_fpath + '.fasta',
}

# write wdl input json file for each sample
for x in samples:
    out = base.copy()
    out['vcf_filter_mobsnvf.sample_id'] = x['sample_id']
    out['vcf_filter_mobsnvf.vcf'] =  os.path.join(vcf_fpath, x['sample_id'], x['vcf'])
    out['vcf_filter_mobsnvf.bam'] = os.path.join(bam_fpath, x['bam'])
    out['vcf_filter_mobsnvf.bai'] =  os.path.join(bam_fpath, x['bai'])
    out_path = os.path.join(out_dir, x['sample_id'] + '.inputs')
    with open(out_path, 'w') as outf:
        outf.write(json.dumps(out, indent=True, sort_keys=True))

