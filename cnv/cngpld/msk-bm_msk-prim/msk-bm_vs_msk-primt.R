library(io)

genome <- "hg38";

lodds.cut <- 3;

out.fn <- filename("rcc-wes", tag=c("cngpld", "msk-bm", "vs", "msk-prim"));
pdf.fn <- insert(out.fn, ext="pdf");

pheno <- qread("../../../annot/rcc-wes_sample-info_stage2.tsv");

#seg.ref <- qread("../../cnvpan/msk/msk-all-2021_prim.seg");
#seg <- qread("../../cnvpan/msk/msk-all-2021_bmet.seg");

seg.ref <- qread("../../cnvpan/msk/msk-all-2021_cem_prim.seg");
seg <- qread("../../cnvpan/msk/msk-all-2021_cem_bmet.seg");

vplot.labs <- c("primary", "brain met");

length(unique(seg$sample))


source("../run.R");

#fit <- fits$del[["9p"]];
#gpldiff::find_sig_regions(fit$model, fit$data, direction=1, process=FALSE, lodds.cut=5)

