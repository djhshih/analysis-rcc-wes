library(io)

genome <- "hg38";

lodds.cut <- 3;

out.fn <- filename("rcc-wes", tag=c("cngpld", "bm", "vs", "msk-rcc-ecmet"));
pdf.fn <- insert(out.fn, ext="pdf");

pheno <- qread("../../../annot/rcc-wes_sample-info_stage2.tsv");
seg.ref <- qread("../../cnvpan/msk/msk-impact-2017_rcc_ecmet.seg");


#seg0 <- qread("../ascat-unmatched/rcc-wes_ascat-unmatched.lgr.seg");
#seg <- seg0[, c("sample", "chr", "startpos", "endpos")];
#seg$nprobes <- seg$endpos - seg$startpos + 1;

#seg$logr <- seg0$logr;

seg <- qread("../../aggr/rcc-wes_cr_qc_rescaled.seg");
samples.bm <- pheno$sample_id[pheno$sample_type == "brain met"];
seg <- seg[seg$sample %in% samples.bm, ];

length(unique(seg$sample))

# add BM samples from MSK-IMPACT
seg.add <- qread("../../cnvpan/msk/msk-impact-2017_rcc_bmet.seg");
colnames(seg.add) <- colnames(seg)[1:6];

seg <- rbind(
	seg[, 1:6],
	seg.add[, 1:6]
);

length(unique(seg$sample))

source("../run.R");

