#!/bin/bash

vcf=$1

# delete columns after INFO are deleted
grep '^#' $1 | sed 's/INFO\t.*/INFO/' > vcf-header 


