library(io)
library(dplyr)

pheno <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");
samples <- pheno$sample_id[pheno$cn_qc == "pass" & pheno$sample_type != "normal" & !is.na(pheno$normal_id)];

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

segs <- lapply(ascats, function(x) x$segments);
segs.raw <- lapply(ascats, function(x) x$segments_raw);

pheno2 <- left_join(select(pheno, sample_id, patient_id), d, by="sample_id");
pheno2[order(pheno2$patient_id), ]

# NB The following pairs have very different CN profiles:
#    HCTP_1_BM and HCTP_1_KT
#    MDA_15_BMF and MDA_15_ECMF

qwrite(segs, "rcc-wes_ascat_seg.rds");
qwrite(segs.raw, "rcc-wes_ascat_seg-raw.rds");
qwrite(d, "rcc-wes_ascat.tsv");

