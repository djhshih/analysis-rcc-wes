library(io)
library(dplyr)

pheno <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");
samples <- pheno$sample_id[pheno$cn_qc == "pass" & pheno$sample_type != "normal"];

ascats <- lapply(samples,
	function(s) {
		qread(s, pattern=".ascat.rds")[[1]];
	}
);

purities <- unlist(lapply(ascats, function(x) x$purity));
ploidies <- unlist(lapply(ascats, function(x) x$ploidy));

d <- data.frame(
	sample_id = samples,
	purity = purities,
	ploidy = ploidies
);

segs.raw <- lapply(ascats, function(x) x$segments_raw);

rescaled_cn <- function(r, ploidy, purity) {
	ploidy * r + 2*(1 - purity)/purity * (r - 1)
}

copy_ratio <- function(s, ploidy, purity) {
	v <- 2 * (1 - purity);
	(s * purity + v) / (ploidy * purity + v);
}

segs.lgr <- mapply(
	function(seg, ploidy, purity) {
		# total copy-number state
		s <- seg$nAraw + seg$nBraw;
		#s <- seg$nMajor + seg$nMinor;
		# lower bound by 0.01 to avoid NaN after log transformation
		seg$log_r <- log2(pmax(s / ploidy, 0.01));
		seg
	},
	segs.raw, d$ploidy, d$purity,
	SIMPLIFY = FALSE
);
seg.lgr <- do.call(rbind, segs.lgr);

pheno2 <- left_join(select(pheno, sample_id, patient_id), d, by="sample_id");
pheno2[order(pheno2$patient_id), ]

d$ascat_qc <- ifelse(d$purity >= 1.00, "fail", "pass");
d$purity[d$ascat_qc != "pass"] <- NA;
d$ploidy[d$ascat_qc != "pass"] <- NA;

samples.pass <- unique(d$sample_id[which(d$ascat_qc == "pass")]);
length(samples.pass)
seg.lgr.f <- seg.lgr[seg.lgr$sample %in% samples.pass, ];

# HCTP_5_BM failed due to error while running ASCAT:
# [1] "Error in startpos2:endpos2 : NA/NaN argument\n" 

# NB The following tumour pairs have very different CN profiles:
#    HCTP_1_KT and HCTP_1_BM
#    HCTP_17_KT and HCTP_17_BM
#    MDA_15_BMF and MDA_15_ECMF

qwrite(seg.lgr.f, "rcc-wes_ascat-unmatched.lgr.seg");
qwrite(segs.raw, "rcc-wes_ascat-unmatched_seg-raw.rds");
qwrite(d, "rcc-wes_ascat-umatched_stats.tsv");

