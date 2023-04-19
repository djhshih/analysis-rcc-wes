library(io)
library(cngpld)
library(dplyr)

genome <- "hg38";

out.fn <- filename("rcc-wes", tag="cngpld");
pdf.fn <- insert(out.fn, ext="pdf");

pheno <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");
seg.ref <- qread("../cnvpan/msk/msk-impact-2017_rcc_prim_hg38.seg");

samples.bm <- pheno$sample_id[pheno$sample_type == "brain met"];

#seg0 <- qread("../ascat-unmatched/rcc-wes_ascat-unmatched.lgr.seg");
#seg <- seg0[, c("sample", "chr", "startpos", "endpos")];
#seg$nprobes <- seg$endpos - seg$startpos + 1;
#seg$logr <- seg0$logr;

seg <- qread("../aggr/rcc-wes_cr_qc_rescaled.seg");

seg <- seg[seg$sample %in% samples.bm, ];

clean_seg <- function(seg) {
	seg.colnames <- c("sample", "chromosome", "start", "end", "nprobes", "logr");
	idx <- 1:length(seg.colnames);
	colnames(seg)[idx] <- seg.colnames;
	seg <- seg[seg$chromosome %in% as.character(1:22), ];
	seg
}

seg <- clean_seg(seg);
seg.ref <- clean_seg(seg.ref);

hist(seg$logr, breaks=100)
hist(seg.ref$logr, breaks=100)

options(mc.cores=8);
fits <- cngpld::compare_segs(seg, seg.ref, genome=genome, cn.res=1000);

# check for failures
print(which(unlist(lapply(fits$del, function(x) ! is(x$model, "gpldiff")))));

# regions enriched in brain met
regions.bm <- summary(fits, genome=genome, lodds.cut=3);
if (!is.null(regions.bm)) {
	print(filter(regions.bm, end - start + 1 > 1e6, abs(ldiff) > 0.20, fdr < 0.05))
}

qdraw(
	{
		with(fits$amp[["12q"]],  # MDM2
			plot(model, data, which=c("response", "latent", "odds"), xlab="position (Mbp)")
		)
	},
	width = 5, height = 10,
	file = insert(pdf.fn, c("12q-amp"))
)

qdraw(
	{
		with(fits$del[["9p"]],   # CDKN2A/B
			plot(model, data, which=c("response", "latent", "odds"), xlab="position (Mbp)")
		)
	},
	width = 5, height = 10,
	file = insert(pdf.fn, c("9p-del"))
)


qdraw(
	{
		with(fits$del[["2q"]],    # unknown
			plot(model, data, which=c("response", "latent", "odds"), xlab="position (Mbp)")
		)
	},
	width = 5, height = 10,
	file = insert(pdf.fn, c("2q-del"))
)

qdraw(
	{
		with(fits$del[["1p"]],    # likely CNV
			plot(model, data, which=c("response", "latent", "odds"), xlab="position (Mbp)")
		)
	},
	width = 5, height = 10,
	file = insert(pdf.fn, c("2q-del"))
)

# regions enriched in primary
regions.prim <- summary(fits, direction=-1, genome=genome, lodds.cut=3);
print(regions.prim)

