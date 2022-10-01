#!/usr/bin/env python3

import argparse

p = argparse.ArgumentParser('Count mutations')
p.add_argument('target', help='input directory')

argv = p.parse_args()


import io
import os
import pandas as pd

def read_vcf(path):
    with open(path, 'r') as f:
        lines = [l for l in f if not l.startswith('##')]
        return pd.read_csv(
                io.StringIO(''.join(lines)),
                dtype={'#CHROM': str, 'POS': int, 'ID': str, 'REF': str, 'ALT': str,
                    'QUAL': str, 'FILTER': str, 'INFO': str},
                sep='\t'
        ).rename(columns={'#CHROM': 'CHROM'})

infname = '../annot/rcc-wes_sample-info_stage0.tsv'

before_indir = argv.target
after_indir = argv.target
outdir = argv.target

sample_pd = pd.read_csv(infname, sep='\t')

vcf_mutation_counts = []

for sample_id in sample_pd['sample_id']:
    if not sample_id[0:2] == "BC":
        vcf_kept_path = os.path.join(before_indir, sample_id, sample_id + '_selected.vcf')
        if not os.path.exists(vcf_kept_path):
            print("Not found: ", vcf_kept_path)
            continue

        vcf_kept_df_org = read_vcf(vcf_kept_path)
        idx = ((vcf_kept_df_org['FILTER'] == 'PASS') | (vcf_kept_df_org['FILTER'] == '.')) \
            & (vcf_kept_df_org['REF'].str.len() == 1) & (vcf_kept_df_org['ALT'].str.len() == 1)
        # only keep the mutation type
        vcf_kept_df = vcf_kept_df_org[['REF', 'ALT']][idx]
        vcf_kept_df['mut_type'] = vcf_kept_df[['REF', 'ALT']].agg('>'.join, axis=1)
        vcf_kept_bymut = vcf_kept_df.groupby(['mut_type'])[vcf_kept_df.columns[0]].agg(['count'])

        vcf_removed_path = os.path.join(after_indir, sample_id, sample_id + '_removed.vcf')
        vcf_removed_df = read_vcf(vcf_removed_path)
        # only keep the mutation type
        vcf_removed_df = vcf_removed_df[['REF', 'ALT']]
        vcf_removed_df['mut_type'] = vcf_removed_df[['REF', 'ALT']].agg('>'.join, axis=1)
        vcf_removed_bymut = vcf_removed_df.groupby(['mut_type'])[vcf_removed_df.columns[0]].agg(['count'])

        mutation_counts = pd.merge(vcf_kept_bymut, vcf_removed_bymut, how='left', on='mut_type')
        mutation_counts = mutation_counts.rename({'count_x': 'n_kept', 'count_y': 'n_removed'}, axis=1)
        mutation_counts.insert(0, 'sample_id', sample_id)
        mutation_counts['n_removed'] = mutation_counts['n_removed'].fillna(0).astype('int')
        vcf_mutation_counts.append(mutation_counts)

        
mutation_summary_df = pd.concat(vcf_mutation_counts)
mutation_summary_df.insert(1, 'mut_type', mutation_summary_df.index)
mutation_summary_df.to_csv(os.path.join(outdir, 'counts_mut-types.tsv'), sep='\t', index=False)

