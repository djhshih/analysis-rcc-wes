#!/bin/bash
# Count mutations in VCF files

if [[ $# < 1 ]]; then
	echo "usage: ${0##*/} <target-dir>" >&2;
	exit 1
fi

target=$1
outf=$target/counts.tsv
tags=(_selected _removed)

function count_snvs {
	grep -v '^#' $1 | wc -l
}

printf "sample\tn_kept\tn_removed\n" > $outf
for d in $target/*; do
	if [[ -d $d ]]; then 
		s=${d##*/}
		if [[ -f $target/${s}/${s}_selected.vcf ]]; then
			echo $s
			kept=$(count_snvs $target/${s}/${s}${tags[0]}.vcf)
			removed=$(count_snvs $target/${s}/${s}${tags[1]}.vcf)
			printf "${s}\t${kept}\t${removed}\n" >> $outf
		fi
	fi
done
