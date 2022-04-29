#!/bin/bash

infp=$1

fname=${infp##*/}
fstem=${fname%%.*}

outfp=${fstem}.hsmetrics

gatk CollectHsMetrics \
	-I $infp \
	-O $outfp \
	-R ../ref/Homo_sapiens_assembly38.fasta \
	-BI ../res/target/Twist_Exome_Core_Covered_Targets_hg38.interval_list \
	-TI ../res/target/Twist_Exome_Core_Covered_Targets_hg38.interval_list

