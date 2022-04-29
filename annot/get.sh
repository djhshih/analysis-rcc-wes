#!/bin/bash

# Generate annotation file for FASTQ files

mkdir -p tmp/fq1

find ../fastq/ -name *.fastq.gz > tmp/all-fq.vtr
sed -E 's|.*/||' tmp/all-fq.vtr > tmp/filenames.vtr
sed -E 's|.*/fastq/([^/]+)/.*|\1|' tmp/all-fq.vtr > tmp/samples.vtr
sed -E 's|(.*_L[0-9]+).*|\1|' tmp/filenames.vtr > tmp/units.vtr
sed -E 's|_L[0-9]+||' tmp/units.vtr > tmp/libraries.vtr

#for f in $(cat tmp/all-fq.vtr); do
#	fname=${f##*/}
#	fstem=${fname%%.*}
#	zcat $f | head -n 4 > tmp/fq1/$fname.fq1
#done


#uniq -c tmp/samples.vtr

(
for x in $(cat tmp/all-fq.vtr); do
	readlink -f $x
done
) > tmp/filepaths.vtr

echo -e "fastq_file\tsample_id\tplatform_unit\tlibrary" > fastq-info.tsv
paste tmp/filepaths.vtr tmp/samples.vtr tmp/units.vtr tmp/libraries.vtr \
	>> fastq-info.tsv

