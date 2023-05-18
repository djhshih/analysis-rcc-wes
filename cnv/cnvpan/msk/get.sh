#!/bin/bash
# 

set -euo pipefail
IFS=$'\n\t'

ln -s ../../../cbioportal/msk_impact_2017/data_cna_hg19.seg msk-impact-2017_hg19.seg
ln -s ../../../cbioportal/msk_all_2021/data_cna_hg19.seg msk-all-2021_hg19.seg
