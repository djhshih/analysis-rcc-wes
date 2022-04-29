#!/bin/bash

for f in *.bam; do
	if ! samtools quickcheck $f; then
		echo "Failed: $f"
	fi
done
