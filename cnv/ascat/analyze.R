library(ASCAT)
library(io)
library(GenomicRanges)
library(parallel)
source("ascat.R")

options(mc.cores=8);

genome <- "hg38";

pheno <- qread("../../annot/rcc-wes_sample-info_stage1.tsv");

pheno.f <- dplyr::filter(pheno, !is.na(normal_id));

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

run_ascat <- function(sample.id, normal.id, ...) {

	message(sample.id);

	out.fn <- filename(sample.id, path=sample.id, date=NA);
	make_path(out.fn);

	cr.fn <- sprintf("../counts/%s.denoisedCR.tsv", sample.id);
	het.fn <- sprintf("../model/%s.hets.tsv", sample.id);

	t.lr.fn <- tag(out.fn, ext=c("tumour-logr", "tsv"));
	t.baf.fn <- tag(out.fn, ext=c("tumour-baf", "tsv"));

	n.lr.fn <- tag(out.fn, ext=c("normal-logr", "tsv"));
	n.baf.fn <- tag(out.fn, ext=c("normal-baf", "tsv"));

	prepare_data(
		sprintf("../counts/%s.denoisedCR.tsv", sample.id),
		sprintf("../model/%s.hets.tsv", sample.id),
		t.lr.fn,
		t.baf.fn
	);

	prepare_data(
		sprintf("../counts/%s.denoisedCR.tsv", normal.id),
		sprintf("../model/%s.hets.tsv", normal.id), 
		n.lr.fn,
		n.baf.fn
	);

	# sanity check that all data have same coordinates

	# tumour.logr <- qread(t.lr.fn);
	# tumour.baf <- qread(t.baf.fn);
	# normal.logr <- qread(n.lr.fn);
	# normal.baf <- qread("n.baf.fn);

	# all(tumour.logr$position == tumour.baf$position)
	# all(tumour.logr$position == normal.logr$position)
	# all(tumour.baf$position == normal.baf$position)

	bc <- ascat.loadData(t.lr.fn, t.baf.fn, n.lr.fn, n.baf.fn, genomeVersion=genome);
	bc$samples <- sample.id;
	ascat.plotRawData(bc, img.dir=sample.id);
	bc <- ascat.aspcf(bc, out.dir=sample.id);
	ascat.plotSegmentedData(bc, img.dir=sample.id);
	out <- ascat.runAscat(bc, img.dir=sample.id);
	out <- ascat.minEv(bc, out, img.dir=sample.id, ...);

	qwrite(out, tag(out.fn, ext=c("ascat", "rds")));
}

# amplicon
#run_ascat("MDA_2_BMF", "MDA_2_ECMN");
#x <- qread("MDA_2_BMF/MDA_2_BMF.ascat.rds");

# amplicon
#run_ascat("MDA_7_KTF", "MDA_7_KNF");
#x <- qread("MDA_7_KTF/MDA_7_KTF.ascat.rds");

#run_ascat("MDA_58_BMF", "MDA_58_ECMNF");
#x <- qread("MDA_58_BMF/MDA_58_BMF.ascat.rds");

#run_ascat("MDA_58_BMF", "MDA_58_ECMNF");
#x <- qread("MDA_58_BMF/MDA_58_BMF.ascat.rds");

#run_ascat("MDA_43_BMF", "MDA_43_KNF");
#x <- qread("MDA_43_BMF/MDA_43_BMF.ascat.rds");


res <- with(pheno.f, mcmapply(run_ascat, sample_id, normal_id));

# override solution
run_ascat("MDA_41_BMF", "MDA_41_KNF", min_rho=0.2);
x <- qread("MDA_41_BMF/MDA_41_BMF.ascat.rds");

run_ascat("MDA_43_KTF", "MDA_43_KNF", min_rho=0.2);
x <- qread("MDA_43_KTF/MDA_43_KTF.ascat.rds");

run_ascat("MDA_24_BMF", "MDA_24_KNF", max_rho=0.9);
x <- qread("MDA_24_BMF/MDA_24_BMF.ascat.rds");

