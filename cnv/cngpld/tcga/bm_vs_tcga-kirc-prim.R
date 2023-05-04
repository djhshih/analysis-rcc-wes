library(io)

genome <- "hg38";

lodds.cut <- 5;

out.fn <- filename("rcc-wes", tag=c("cngpld", "bm", "vs", "tcga-kirc-prim"));
pdf.fn <- insert(out.fn, ext="pdf");

pheno <- qread("../../../annot/rcc-wes_sample-info_stage2.tsv");
seg.ref <- qread("../../cnvpan/tcga/tcga-kirc_hg38.seg");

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

