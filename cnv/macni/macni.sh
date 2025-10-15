#!/bin/bash

input=$1

Rscript macni.R --sample ${input} --ediv_weight 0
Rscript macni.R --sample ${input} --ediv_weight 30

