library(ASCAT)
library(io)
library(GenomicRanges)

sample.id <- "MDA_35_KTF";
normal.id <- "MDA_35_KNF";

df_to_gr <- function(d) {
	if (!is.null(d$start) && !is.null(d$end)) {
	} else if (!is.null(d$position)) {
		GRanges(d$contig, IRanges(d$position, d$position), d[, 3:ncol(d)])
	}
}

prepare_data <- function(cr.fn, het.fn, out.logr.fn, out.baf.fn, min.alt=10) {
	# cf
	t.cr <- qread(cr.fn, comment="@");
	colnames(t.cr) <- tolower(colnames(t.cr));
	t.cr$position <- floor((t.cr$start + t.cr$end)/2);
	t.cr$contig <- sub("chr", "", t.cr$contig);
	g.cr <- with(t.cr, GRanges(contig, IRanges(start, end), "+", log2_copy_ratio));
	# baf
	t.hets <- qread(het.fn, comment="@");
	colnames(t.hets) <- tolower(colnames(t.hets));
	t.hets$contig <- sub("chr", "", t.hets$contig);
	t.hets$baf <- with(t.hets, alt_count / (ref_count + alt_count));
	idx <- t.hets$alt_count >= min.alt;
	t.hets <- t.hets[idx, ];
	g.hets <- with(t.hets, GRanges(contig, IRanges(position, position), "+", baf));
	# find overlap
	hits <- findOverlaps(g.hets, g.cr);
	# synchronize baf with cr data
	t.cr$baf <- NA;
	t.cr$baf[hits@to] <- g.hets$baf[hits@from];
	t.cr$position_snp <- NA;
	t.cr$position_snp[hits@to] <- t.hets$position[hits@from];
	# select
	t.logr <-  t.cr[, c("contig", "position", "log2_copy_ratio")];
	t.baf <- t.cr[, c("contig", "position", "baf")];
	# write output
	write.table(t.logr, out.logr.fn, sep="\t", col.names=TRUE, row.names=TRUE, quote=FALSE);
	write.table(t.baf, out.baf.fn, sep="\t", col.names=TRUE, row.names=TRUE, quote=FALSE);
}

cr.fn <- sprintf("../counts/%s.denoisedCR.tsv", sample.id);
het.fn <- sprintf("../model/%s.hets.tsv", sample.id);

prepare_data(
	sprintf("../counts/%s.denoisedCR.tsv", sample.id),
	sprintf("../model/%s.hets.tsv", sample.id), 
	"tumor-logr.tsv", "tumor-baf.tsv"
);

prepare_data(
	sprintf("../counts/%s.denoisedCR.tsv", normal.id),
	sprintf("../model/%s.hets.tsv", normal.id), 
	"normal-logr.tsv", "normal-baf.tsv"
);

# sanity check that all data have same coordinates

tumour.logr <- qread("tumor-logr.tsv");
tumour.baf <- qread("tumor-baf.tsv");
normal.logr <- qread("normal-logr.tsv");
normal.baf <- qread("normal-baf.tsv");

all(tumour.logr$position == tumour.baf$position)
all(tumour.logr$position == normal.logr$position)
all(tumour.baf$position == normal.baf$position)

# ascat has functions for preparing input from sequencing data
# ascat.prepareHTS
# ascat.getBAFsAndLogRs
# ascat.synchroniseFiles

bc <- ascat.loadData("tumor-logr.tsv", "tumor-baf.tsv", "normal-logr.tsv", "normal-baf.tsv", genomeVersion="hg38");
ascat.plotRawData(bc);
bc <- ascat.aspcf(bc);
ascat.plotSegmentedData(bc);
out <- ascat.runAscat(bc);

qwrite(bc, "ascat-bc.rds");
qwrite(out, "ascat.rds");

