#!/bin/bash

# Get workflow UUIDs for each sample

printf 'sample_id\tworkflow_uuid\n' > uuids.tsv

grep -Eo 'Workflow ([^ ]+)' log/*.log | 
	sed -E 's|.*/([^.]+)\.log:Workflow (.*)+|\1\t\2|' \
	>> uuids.tsv
