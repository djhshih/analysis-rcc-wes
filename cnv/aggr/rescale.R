library(io)

in.fn <- as.filename("rcc-wes_cr_qc.seg");
out.fn <- insert(in.fn, "rescaled");

seg <- qread(in.fn);
pheno <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");
stats <- qread("../ascat-unmatched/rcc-wes_ascat-unmatched_stats.tsv");

colnames(seg) <- c("sample", "chromosome", "start", "end", "nprobes", "logr");

samples <- stats$sample_id[stats$ascat_qc == "pass"];

seg.f <- seg[seg$sample %in% samples & seg$nprobes >= 10, ];

rescaled_cn <- function(r, ploidy, purity) {
	ploidy * r + 2*(1 - purity)/purity * (r - 1)
}

copy_ratio <- function(s, ploidy, purity) {
	v <- 2 * (1 - purity);
	(s * purity + v) / (ploidy * purity + v);
}

segs <- split(seg.f, seg.f$sample);
idx <- match(names(segs), stats$sample_id);
stats <- stats[idx, ];
stopifnot(stats$sample_id == names(segs));

segs.r <- mapply(
	function(seg, ploidy, purity) {
		seg$rescaled_cn <- pmax(rescaled_cn(2^(seg$logr), ploidy, purity), 0.2);
		seg$logr_raw <- seg$logr;
		seg$logr <- log2(seg$rescaled_cn / ploidy);
		# duplicate the rescaled logr for igv, which uses the last column
		seg$logr_igv <- seg$logr;
		seg
	},
	segs, stats$ploidy, stats$purity,
	SIMPLIFY = FALSE
);
seg.r <- do.call(rbind, segs.r);

summary(seg.r$logr)
summary(seg.r$logr_raw)

qwrite(seg.r, insert(out.fn))

