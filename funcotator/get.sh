#!/bin/bash

indir=../post-mutect2/mobsnvf-ffpe/
ls -1 $indir | grep -E '(HCTP)|(MDA)' > samples.vtr

djobs samples.vtr ./funcotate.sh $indir _selected
