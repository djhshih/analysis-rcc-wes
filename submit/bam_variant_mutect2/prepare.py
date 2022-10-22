#!/usr/bin/env python3

# Prepare json input files for WDL mutect2 workflow 

import os
import json
import pandas as pd
import numpy as np

# ---

# absolute path is required in the json input files for WDL
ref_root = '../../ref'
ref_fname = 'Homo_sapiens_assembly38'
vcf_root = "../../res/gatk-best-practices/somatic-hg38"
bundle_root = "../../res/gatk-test-data/mutect2"
intervals_root = "../../res/target"
infname = '../../annot/rcc-wes_sample-info_stage1.tsv'

out_dir = 'inputs'

if not os.path.exists(out_dir):
    os.makedirs(out_dir)

ref_fpath = os.path.abspath(os.path.join(ref_root, ref_fname))
vcf_path = os.path.abspath(vcf_root)
bundle_path = os.path.abspath(bundle_root)
intervals_path = os.path.abspath(intervals_root)

pheno = pd.read_csv(infname, sep='\t')

# base wdl input
base = {
    'bam_variant_mutect2.run_funcotator': False,
    'bam_variant_mutect2.intervals': os.path.join(intervals_path, 'Twist_Exome_Core_Covered_Targets_hg38.interval_list'),
    'bam_variant_mutect2.ref_fasta': ref_fpath + '.fasta',
    'bam_variant_mutect2.ref_fai': ref_fpath + '.fasta.fai',
    'bam_variant_mutect2.ref_dict': ref_fpath + '.dict',
    'bam_variant_mutect2.pon': os.path.join(vcf_path, '1000g_pon.hg38.vcf.gz'),
    'bam_variant_mutect2.pon_idx': os.path.join(vcf_path, '1000g_pon.hg38.vcf.gz.tbi'),
    'bam_variant_mutect2.gnomad': os.path.join(vcf_path, 'af-only-gnomad.hg38.vcf.gz'),
    'bam_variant_mutect2.gnomad_idx': os.path.join(vcf_path, 'af-only-gnomad.hg38.vcf.gz.tbi'),
    'bam_variant_mutect2.variants_for_contamination':  os.path.join(vcf_path, 'small_exac_common_3.hg38.vcf.gz'),
    'bam_variant_mutect2.variants_for_contamination_idx': os.path.join(vcf_path, 'small_exac_common_3.hg38.vcf.gz.tbi'),
    'bam_variant_mutect2.realignment_index_bundle': os.path.join(bundle_path, 'Homo_sapiens_assembly38.index_bundle'),
    'bam_variant_mutect2.m2_extra_args': '--downsampling-stride 20 --max-reads-per-alignment-start 6 --max-suspicious-reads-per-alignment-start 6',
    'bam_variant_mutect2.scatter_count': 50,
    'bam_variant_mutect2.gatk_docker': 'broadinstitute/gatk:4.2.2.0'
}

# ----

pheno.index = pheno['sample_id']

for i in pheno.index:
    sample_type = pheno['sample_type'][i]
    if sample_type == 'normal':
        continue

    bam = pheno['bam_file'][i]
    bai = bam.replace('.bam', '.bai')
    normal = pheno['normal_id'][i]

    print(i)
    if type(normal) != str:
        print("Skipped: no matched normal")        
        continue

    normal_bam = pheno['bam_file'][normal]
    normal_bai = normal_bam.replace('.bam', '.bai')

    # write wdl input json file for each sample
    out = base.copy()
    out['bam_variant_mutect2.tumor_bam'] = bam
    out['bam_variant_mutect2.tumor_bai'] = bai
    out['bam_variant_mutect2.normal_bam'] = normal_bam
    out['bam_variant_mutect2.normal_bai'] = normal_bai
    out_path = os.path.join(out_dir, i + '.inputs')
    with open(out_path, 'w') as outf:
        outf.write(json.dumps(out, indent=True, sort_keys=True))
    
