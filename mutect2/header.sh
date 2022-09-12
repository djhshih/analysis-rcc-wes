#!/bin/bash

vcf=$1

grep '^#' $1 > vcf-header

# delete columns after INFO are deleted
sed -i 's/INFO\t.*/INFO/' vcf-header 

