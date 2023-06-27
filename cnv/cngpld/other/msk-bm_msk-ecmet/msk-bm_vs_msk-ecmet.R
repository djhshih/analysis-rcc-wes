library(io)

genome <- "hg38";

lodds.cut <- 3;

out.fn <- filename("rcc-wes", tag=c("cngpld", "msk-bm", "vs", "msk-ecmet"));
pdf.fn <- insert(out.fn, ext="pdf");

pheno <- qread("../../../annot/rcc-wes_sample-info_stage2.tsv");
seg.ref <- qread("../../cnvpan/msk/msk-all-2021_ecmet.seg");

seg <- qread("../../cnvpan/msk/msk-all-2021_bmet.seg");

vplot.labs <- c("extracranial met", "brain met");

length(unique(seg$sample))

source("../run.R");

