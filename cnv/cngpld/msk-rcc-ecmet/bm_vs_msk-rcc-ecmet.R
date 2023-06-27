library(io)

genome <- "hg38";

lodds.cut <- 3;

out.fn <- filename("rcc-wes", tag=c("cngpld", "bm", "vs", "msk-rcc-ecmet"));
pdf.fn <- insert(out.fn, ext="pdf");

pheno <- qread("../../../annot/rcc-wes_sample-info_stage2.tsv");
seg.ref <- qread("../../cnvpan/msk/msk-all-2021_rcc_ecmet_msk-met-2021.seg");

seg <- qread("../../aggr/rcc-wes_cr_qc_rescaled.seg");
samples.bm <- pheno$sample_id[pheno$sample_type == "brain met"];
seg <- seg[seg$sample %in% samples.bm, ];

vplot.labs <- c("extracranial met", "brain met");

length(unique(seg$sample))

source("../run.R");

