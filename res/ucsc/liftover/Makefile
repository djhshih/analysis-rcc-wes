all: hg19ToHg38.over.chain
	
hg19ToHg38.over.chain:
	curl https://hgdownload.cse.ucsc.edu/goldenpath/hg19/liftOver/$@.gz | gunzip -c > $@
