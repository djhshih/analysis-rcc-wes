#!/usr/bin/env python3

import os, json

indir = os.path.abspath('../..')

base = {
 'bam_cnv_somatic_panel.intervals': os.path.join(indir, 'res/target/Twist_Exome_Core_Covered_Targets_hg38.interval_list'),
 'bam_cnv_somatic_panel.blacklist_intervals': os.path.join(indir, 'res/gatk-best-practices/somatic-hg38/CNV_and_centromere_blacklist.hg38liftover.list'),
 'bam_cnv_somatic_panel.ref_fasta': os.path.join(indir, 'ref/Homo_sapiens_assembly38.fasta'),
 'bam_cnv_somatic_panel.ref_fasta_fai': os.path.join(indir, 'ref/Homo_sapiens_assembly38.fasta.fai'),
 'bam_cnv_somatic_panel.ref_fasta_dict': os.path.join(indir, 'ref/Homo_sapiens_assembly38.dict'),
 'bam_cnv_somatic_panel.pon_entity_id': 'twist_human-exome-core_rcc-wes_gc',
 'bam_cnv_somatic_panel.do_explicit_gc_correction': True,
 'bam_cnv_somatic_panel.gatk_docker': 'broadinstitute/gatk:4.2.2.0'
}

with open('../../annot/normals.vtr') as infile:
    normal_bams = []
    for line in infile:
        normal_bams.append(line.rstrip())

normal_bais = [x.replace('.bam', '.bai') for x in normal_bams]

base['bam_cnv_somatic_panel.normal_bams'] = normal_bams
base['bam_cnv_somatic_panel.normal_bais'] = normal_bais

with open('pon.inputs', 'w') as outfile:
    outfile.write(json.dumps(base, indent=True, sort_keys=True))

