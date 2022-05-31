library(io)
library(copynumber)
library(cngpld)

out.fn <- filename("rcc-wes");

qc <- qread("../summary.tsv");
pheno <- qread("../../annot/rcc-wes_sample-info_stage0.tsv");
sort.by <- "";
#sort.by <- "sample_type";

fnames <- list_files("../model", pattern=".*\\.modelFinal\\.seg", full.names=TRUE);
samples <- gsub(".*/([^.]+)\\..*", "\\1", fnames);
names(fnames) <- samples;

read_gatk_seg <- function(x) {
	d <- read.table(x, sep="\t", comment="@", header=TRUE);
	colnames(d) <- tolower(colnames(d));
	d
}

segs0 <- lapply(fnames, read_gatk_seg);

seg0 <- do.call(
	rbind,
	mapply(
		function(s, seg) {
			data.frame(
				sample = s,
				seg[, c("contig", "start", "end", "num_points_copy_ratio", "log2_copy_ratio_posterior_50")]	
			)
		},
		names(segs0),
		segs0,
		SIMPLIFY = FALSE
	)
);
rownames(seg0) <- NULL;

qwrite(seg0, insert(out.fn, tag="cr", ext="seg"));

format_as_pcf <- function(seg) {
	colnames(seg) <- c("sample", "chromosome", "start", "end", "nprobes", "logr");
	seg$chromosome <- sub("chr", "", seg$chromosome);
	seg.s <- split_chromosome_arm_seg(seg, genome="hg38");
	seg.s$arm <- sub("\\d+", "", seg.s$chromosome);
	seg.s$chromosome <- sub("p|q", "", seg.s$chromosome);
	seg.s <- seg.s[, c("sample", "chromosome", "arm", "start", "end", "nprobes", "logr")];
	colnames(seg.s) <- c("sampleID", "chrom", "arm", "start.pos", "end.pos", "n.probes", "mean");

	seg.s
}

seg <- format_as_pcf(seg0);

seg <- seg[seg$chrom != "X", ];

samples.use <- intersect(qc$sample_id[qc$cn_qc == "pass"], pheno$sample_id[pheno$sample_type != "normal"]);

#sample.nums <- as.integer(gsub("[^0-9]+([0-9]+)[^0-9]+", "\\1", samples.use));
#samples.use <- samples.use[order(sample.nums, samples.use)];
samples.use <- sort(samples.use);

fn.tag <- NULL;
if (sort.by == "sample_type") {
	pheno2 <- pheno[match(samples.use, pheno$sample_id), ];
	samples.use <- samples.use[order(pheno2$sample_type)];
	fn.tag <- "sort-by-sample-type";
}

seg <- seg[seg$sampleID %in% samples.use, ];
seg$sampleID <- factor(seg$sampleID, levels=rev(samples.use));
seg <- with(seg, seg[order(sampleID, chrom, start.pos), ]);

qdraw(
	{
		plotHeatmap(
			seg, upper.lim=1, colors=c("dodgerblue", "white", "firebrick"),
			main = "Exome copy-number profiles",
			sample.line = 0,
			sample.cex = 0.3
		);
	},
	width = 8, height = 8,
	file = insert(out.fn, tag=c("cr", fn.tag), ext="pdf"),
	device = pdf
)

qdraw(
	{
		plotAberration(
			seg, thres.gain=0.1,
			colors=c("dodgerblue", "firebrick"),
			main = "Exome copy-number aberrations",
			sample.line = 0,
			sample.cex = 0.3
		)
	},
	width = 8, height = 8,
	file = insert(out.fn, tag=c("cna", fn.tag), ext="pdf"),
	device = pdf
)

qwrite(seg[, ! colnames(seg) %in% "arm"], insert(out.fn, tag=c("cr", "qc"), ext="seg"));

