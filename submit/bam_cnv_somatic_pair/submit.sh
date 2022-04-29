#!/bin/bash

njobs=96

indir=inputs
workflow=../../wdl/bam_cnv_somatic_pair.wdl

function fstem {
	sed -E 's|.*/||;s|[.].*||'
}

# update hard links to output files
#(cd ../../cnv && ./get.sh)

# find pending samples that still need to be processed
#comm -2 -3 <(ls -1 $indir/*.inputs | fstem) <(ls -1 ../bam/*.bam | fstem) \
#	> pending.vtr

# number of pending samples
npending=$(wc -l pending.vtr | cut -d ' ' -f 1)
echo "number of samples pending: $npending" >&2

if (( $npending > 0 )); then

	for input in $(head -n $njobs pending.vtr); do
		echo $input
		cromwell submit -i $indir/${input}.inputs $workflow
	done

fi
