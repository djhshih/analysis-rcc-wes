#!/bin/bash

#infname=MDA_7_BM_selected.vcf
#outfname=MDA_7_BM_annot.maf

indir=$1
tag=$2
sample=$3

infname=${indir}/${sample}/${sample}${tag}.vcf

outfname=out/${sample}/${sample}.maf

mkdir -p ${outfname%/*}

gatk Funcotator \
	-V $infname \
	-R ~/data/ref/Homo_sapiens_assembly38.fasta \
	--ref-version hg38 \
	--data-sources-path ~/data/res/broad-public-datasets/funcotator/funcotator_dataSources.v1.7.20200521s/ \
	--annotation-default Center:mdacc \
	--annotation-default Tumor_Sample_Barcode:$sample \
	--output-file-format MAF \
	--output $outfname

sed -i '/^#/d;s/__UNKNOWN__/NA/g' $outfname
