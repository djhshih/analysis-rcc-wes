#!/bin/bash
# 

rsync -auv --include='*.bam' --include='*.bai' --exclude='*' \
	. nas-aeh:/volume1/dshihlab/ehasanov/rcc-wes/bam/
