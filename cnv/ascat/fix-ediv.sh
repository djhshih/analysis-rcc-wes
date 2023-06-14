#!/bin/bash

fix_format() {
	sed -i 's/ /\t/g' $1
}

for f in */*.ediv.tsv; do
	echo $f
	fix_format $f;
done
