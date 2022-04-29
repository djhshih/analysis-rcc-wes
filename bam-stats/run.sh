#!/bin/bash

for x in ../bam/*.bam; do
	# check if output exists already; if so, skip
        if [ ! -f "${x##*/}.txt" ]; then
		echo ${x##*/}
		samtools stats $x | grep ^SN | cut -f 2-  > ${x##*/}.txt
	fi
done
