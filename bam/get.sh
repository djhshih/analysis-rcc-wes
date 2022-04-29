#!/bin/bash

src_dirs=../cromwell/cromwell-executions/fastq_align_paired/*/call-bam_sort_coord/execution

for dir in $src_dirs; do
	if samtools quickcheck $dir/*.bam; then
		ln $dir/*.{bam,bai} .
	fi
done
