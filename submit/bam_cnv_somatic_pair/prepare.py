#!/usr/bin/env python3

# Prepare json input files for WDL fastq_aligned_paired workflow 

import os
import json
import pandas as pd

# ---

# absolute path is required in the json input files for WDL
ref_root = '../../ref'
ref_fname = 'Homo_sapiens_assembly38'
sites_root = '../../res/gatk-test-data/cnv/somatic'
sites_fname = 'somatic-hg38_af-only-gnomad.hg38.AFgt0.02.interval_list'
black_root = '../../res/gatk-best-practices/somatic-hg38'
black_fname = 'CNV_and_centromere_blacklist.hg38liftover.list'
intervals_root = '../../res/target'
intervals_fname = 'Twist_Exome_Core_Covered_Targets_hg38.interval_list'
pon_root = '../../cnv/pon'
pon_fname = 'twist_human-exome-core_rcc-wes_gc.pon.hdf5'
pheno_fpath = '../../annot/rcc-wes_sample-info_stage1.tsv'
out_dir = 'inputs'

ref_fpath = os.path.abspath(os.path.join(ref_root, ref_fname))
sites_fpath = os.path.abspath(os.path.join(sites_root, sites_fname))
intervals_fpath = os.path.abspath(os.path.join(intervals_root, intervals_fname))
pon_fpath = os.path.abspath(os.path.join(pon_root, pon_fname))
black_fpath = os.path.abspath(os.path.join(black_root, black_fname))


if not os.path.exists(out_dir):
    os.makedirs(out_dir)

pheno = pd.read_csv(pheno_fpath, sep='\t')

# ----

# base wdl input
base = {
    'bam_cnv_somatic_pair.blacklist_intervals': black_fpath,
    'bam_cnv_somatic_pair.read_count_pon': pon_fpath,
    'bam_cnv_somatic_pair.ref_fasta': ref_fpath + '.fasta',
    'bam_cnv_somatic_pair.ref_fasta_fai': ref_fpath + '.fasta.fai',
    'bam_cnv_somatic_pair.ref_fasta_dict': ref_fpath + '.dict',
    'bam_cnv_somatic_pair.intervals': intervals_fpath,
    'bam_cnv_somatic_pair.common_sites': sites_fpath,
    'bam_cnv_somatic_pair.mem_gb_for_collect_allelic_counts': 32,
    'bam_cnv_somatic_pair.gatk_docker': 'broadinstitute/gatk:4.2.2.0'
}

for i in pheno.index:
    sample = pheno['sample_id'][i]
    print(sample)
    bam = pheno['bam_file'][i]
    bai = bam.replace('.bam', '.bai')

    out = base.copy()
    out['bam_cnv_somatic_pair.tumor_bam'] = bam
    out['bam_cnv_somatic_pair.tumor_bam_idx'] = bai

    # write output json
    out_path = os.path.join(out_dir, sample + '.inputs')
    with open(out_path, 'w') as outf:
        outf.write(json.dumps(out, indent=True, sort_keys=True))

