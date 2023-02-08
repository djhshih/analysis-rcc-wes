library(ASCAT)
library(io)

sample.id <- "MDA_35_KTF";
normal.id <- "MDA_35_KNF";

cr_to_logr <- function(in.fn, out.fn) {
	t.cr <- qread(in.fn, comment="@");
	colnames(t.cr) <- tolower(colnames(t.cr));
	t.cr$position <- floor((t.cr$start + t.cr$end)/2);
	t.cr$contig <- sub("chr", "", t.cr$contig);
	t.logr <-  t.cr[, c("contig", "position", "log2_copy_ratio")];
	write.table(t.logr, out.fn, sep="\t", col.names=TRUE, row.names=TRUE, quote=FALSE);
}

het_to_baf <- function(in.fn, out.fn, min.alt = 10) {
	t.hets <- qread(in.fn, comment="@");
	colnames(t.hets) <- tolower(colnames(t.hets));
	t.hets$contig <- sub("chr", "", t.hets$contig);
	t.hets$baf <- with(t.hets, alt_count / (ref_count + alt_count));
	idx <- t.hets$alt_count >= min.alt;
	t.baf <- t.hets[idx, c("contig", "position", "baf")];
	write.table(t.baf, out.fn, sep="\t", col.names=TRUE, row.names=TRUE, quote=FALSE);
}

cr_to_logr(sprintf("../counts/%s.denoisedCR.tsv", sample.id), "tumor-logr.tsv");
het_to_baf(sprintf("../model/%s.hets.tsv", sample.id), "tumor-baf.tsv");

cr_to_logr(sprintf("../counts/%s.denoisedCR.tsv", normal.id), "normal-logr.tsv");
het_to_baf(sprintf("../model/%s.hets.tsv", normal.id), "normal-baf.tsv");

ascat.prepareHTS
ascat.getBAFsAndLogRs
ascat.synchroniseFiles

bc <- ascat.loadData("tumor-logr.tsv", "tumor-baf.tsv", "normal-logr.tsv", "normal-baf.tsv", genomeVersion="hg38");
ascat.plotRawData(bc);
bc <- ascat.aspcf(bc);
ascat.plotSegmentedData(bc);
out <- ascat.runAscat(bc);

qwrite(bc, "ascat-bc.rds");
qwrite(out, "ascat.rds");

