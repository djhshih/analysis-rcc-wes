#!/bin/bash

set -euo pipefail

# Extract output files from workflow


# Create hard links to workflow log

logdir=log
mkdir -p $logdir
for f in ../../cromwell/cromwell-workflow-logs/*.log; do
	ln $f $logdir || true
done

# Get json outputs from workflow log

outdir=json
mkdir -p $outdir

function get_json() {
	sed '1,/Final Outputs:/ d' $1
}

for f in $logdir/*.log; do
	fname=${f##*/}
	fstem=${fname%.*}
	uuid=${fstem#*.}
	get_json $f > $outdir/$uuid.json
done

# Create hard link to files

./get.py

