library(io)

genome <- "hg38";

lodds.cut <- 3;

out.fn <- filename("rcc-wes", tag=c("cngpld", "bm", "vs", "msk-rcc-prim"));
pdf.fn <- insert(out.fn, ext="pdf");

pheno <- qread("../../../annot/rcc-wes_sample-info_stage2.tsv");
seg.ref <- qread("../../cnvpan/msk/msk-impact-2017_rcc_prim_hg38.seg");

samples.bm <- pheno$sample_id[pheno$sample_type == "brain met"];

#seg0 <- qread("../ascat-unmatched/rcc-wes_ascat-unmatched.lgr.seg");
#seg <- seg0[, c("sample", "chr", "startpos", "endpos")];
#seg$nprobes <- seg$endpos - seg$startpos + 1;

#seg$logr <- seg0$logr;

seg <- qread("../../aggr/rcc-wes_cr_qc_rescaled.seg");

seg <- seg[seg$sample %in% samples.bm, ];

source("../run.R");

