#!/bin/bash

outf=counts.tsv

function count_snvs {
	grep -v '^#' $1 | wc -l
}

printf "sample\tn_kept\tn_removed\n" > $outf
for s in *; do
	if [[ -f ${s}/${s}.vcf ]]; then
		kept=$(count_snvs ${s}/${s}_selected.vcf)
		removed=$(count_snvs ${s}/${s}_removed.vcf)
		printf "${s}\t${kept}\t${removed}\n" >> $outf
	fi
done
