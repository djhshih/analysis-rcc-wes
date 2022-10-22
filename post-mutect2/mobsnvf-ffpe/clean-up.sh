#!/bin/bash

for d in *; do
	if [[ -d $d ]]; then
		if [[ -f $d/${d}_selected.vcf ]]; then
			echo $d/$d.vcf
			rm -f $d/*
		fi
	fi
done
