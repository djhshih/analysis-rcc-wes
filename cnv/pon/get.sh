#!/bin/bash

indirs=../../cromwell/cromwell-executions/bam_cnv_somatic_panel/*/call-counts_create_read_count_panel_of_normals/execution
target=twist_human-exome-core_rcc-wes_gc.pon.hdf5

for f in $indirs/$target; do
	if [[ -f $target ]]; then
		if test $f -nt $target; then
			# source is newer than target: replace
			rm $target
			ln $f $target
		fi
	else
		ln $f $target
	fi
done
