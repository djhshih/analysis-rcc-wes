#!/bin/bash

njobs=100

indir=inputs
workflow=../../wdl/vcf_filter_mobsnvf.wdl
logdir=log

mkdir -p $logdir

function fstem {
	sed -E 's|.*/||;s|[.].*||'
}

#comm -2 -3 \
#	<(ls -1 ../../mutect2/*.vcf | fstem | sed 's/-filtered//') \
#	<(ls -1 .) \
#	> pending.vtr

# number of pending samples
npending=$(wc -l pending.vtr | cut -d ' ' -f 1)
echo "number of samples pending: $npending" >&2

if (( $npending > 0 )); then

	for input in $(head -n $njobs pending.vtr); do
		echo $input
		cromwell submit -i $indir/${input}.inputs $workflow | tee $logdir/${input}.log
	done

fi
