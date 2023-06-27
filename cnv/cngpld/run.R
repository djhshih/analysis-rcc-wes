library(io)
library(cngpld)
library(dplyr)

library(ggplot2)
library(ggrepel)
library(scales)  # trans_new

# variables to be defined

# genome <- "hg38";

# out.fn <- filename("rcc-wes", tag="cngpld");
# pdf.fn <- insert(out.fn, ext="pdf");
# seg.ref <- qread("../../cnvpan/tcga/tcga-kirc_hg38.seg");
# seg <- qread("../../aggr/rcc-wes_cr_qc_rescaled.seg");
# lodds.cut <- 0.3;

fdr.cut <- 0.1;

clean_seg <- function(seg) {
	seg.colnames <- c("sample", "chromosome", "start", "end", "nprobes", "logr");
	idx <- 1:length(seg.colnames);
	colnames(seg)[idx] <- seg.colnames;
	seg <- seg[seg$chromosome %in% as.character(1:22), ];
	seg <- seg[seg$nprobes >= 10, ];
	seg$logr[seg$logr < -5] <- -5;
	seg$logr[seg$logr >  5] <-  5;
	seg
}

seg <- clean_seg(seg);
seg.ref <- clean_seg(seg.ref);

hist(seg$logr, breaks=600, xlim=c(-3, 3))
hist(seg.ref$logr, breaks=600, xlim=c(-3, 3))

options(mc.cores=8)
fits <- fits0 <- cngpld::compare_segs(seg, seg.ref, genome=genome, cn.res=100);

# remove failed chromosome arms
rm_failed <- function(xs) {
	idx <- which(unlist(lapply(xs, function(x) ! is(x$model, "gpldiff"))));
	if (length(idx) > 0) {
		message("failed: ", paste(names(xs)[idx], collapse=" "));
		xs[-idx]
	} else {
		xs
	}
}

fits$amp <- rm_failed(fits$amp);
fits$del <- rm_failed(fits$del);

# regions enriched in brain met
regions.case <- summary(fits, genome=genome, lodds.cut=lodds.cut);
regions.case.lenient <- summary(fits, genome=genome, lodds.cut=0);
if (!is.null(regions.case)) {
	regions.case.f <- filter(regions.case, end - start + 1 > 0.9e6, abs(ldiff) > 0.20, fdr < fdr.cut);
	print(regions.case.f)
} else {
	regions.case.f <- NULL;
}

qwrite(regions.case.f, insert(out.fn, c("bm", "sig-regions"), ext="csv"));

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
		with(fits$del[["2q"]],    # XRCC5, NHEJ1
			plot(model, data, which=c("response", "latent", "odds"), xlab="position (Mbp)")
		)
	},
	width = 5, height = 10,
	file = insert(pdf.fn, c("2q-del"))
)

qdraw(
	{
		with(fits$del[["8q"]],    # real but not biologically significant
			plot(model, data, which=c("response", "latent", "odds"), xlab="position (Mbp)")
		)
	},
	width = 5, height = 10,
	file = insert(pdf.fn, c("8q-del"))
)

qdraw(
	{
		with(fits$del[["1p"]],    # likely CNV
			plot(model, data, which=c("response", "latent", "odds"), xlab="position (Mbp)")
		)
	},
	width = 5, height = 10,
	file = insert(pdf.fn, c("1p-del"))
)

qdraw(
	{
		with(fits$del[["3q"]],    # not significant
			plot(model, data, which=c("response", "latent", "odds"), xlab="position (Mbp)")
		)
	},
	width = 5, height = 10,
	file = insert(pdf.fn, c("3q-del"))
)

qdraw(
	{
		with(fits$amp[["8q"]],    # not significant
			plot(model, data, which=c("response", "latent", "odds"), xlab="position (Mbp)")
		)
	},
	width = 5, height = 10,
	file = insert(pdf.fn, c("8q-amp"))
)

# qdraw(
# 	{
# 		with(fits$del[["3p"]],    # VHL
# 			plot(model, data, which=c("response", "latent", "odds"), xlab="position (Mbp)")
# 		)
# 	},
# 	width = 5, height = 10,
# 	file = insert(pdf.fn, c("3p-del"))
# )

# regions enriched in control (none)
regions.control <- summary(fits, direction=-1, genome=genome, lodds.cut=lodds.cut);
print(regions.control)
regions.control.f <- regions.control;
regions.control.lenient <- summary(fits, direction=-1, genome=genome, lodds.cut=0);

# ---

revlog_trans <- function(base = exp(1)) {
	trans <- function(x) -log(x, base)
	inv <- function(x) base^(-x)
	trans_new(paste0("reverselog-", format(base)), trans, inv, 
						log_breaks(base = base), 
						domain = c(1e-100, Inf))
}

# add lenient segments so that the volcano plot has data points
regions.all <- rbind(
	data.frame(regions.case, group="case"),
	data.frame(regions.case.lenient, group="case"),
	#data.frame(regions.control, group="control"),
	data.frame(regions.control.lenient, group="control")
);
regions.all$group <- factor(regions.all$group, levels=c("control", "case", "NS"));
idx <- with(regions.all, end - start + 1 > 0.9e6 & abs(ldiff) > 0.20 & fdr < fdr.cut);
regions.all$keep <- 0.75;
regions.all$keep[idx] <- 1.0;
regions.all$group[!idx] <- "NS";
regions.all$type[!idx] <- "NS";

# remove the chromosome splitting artifact
idx <- with(regions.all, chromosome == "8q" & group == "case" & type == "Del");
regions.all <- regions.all[!idx, ];

# remove the CNV
idx <- with(regions.all, chromosome == "1p" & group == "case" & type == "Del");
regions.all <- regions.all[!idx, ];

# remove duplicated region
idx <- with(regions.all, chromosome == "9p" & group == "case" & type == "Del" &
	start_idx == 2 & end_idx == 62);
regions.all <- regions.all[!idx, ];

# annotate genes
regions.all$gene <- NA;
regions.all$gene[
	with(regions.all, chromosome == "12q" & group == "case" & type == "Amp")
] <- "12q15";     # MDM2
regions.all$gene[
	with(regions.all, chromosome == "9p" & group == "case" & type == "Del")
] <- "9p21.3";  # CDKN2A/B
regions.all$gene[
	with(regions.all, chromosome == "2q" & group == "case" & type == "Del")
] <- "2q35"; # XRCC5/NHEJ1 ?

qdraw(
	ggplot(regions.all, aes(x=ldiff, y=fdr, alpha=keep, colour=type, label=gene)) + theme_classic() +
		geom_point(show.legend=FALSE) +
		geom_text_repel(show.legend=FALSE, nudge_y=0.1, nudge_x=0.04) +
		geom_vline(xintercept=0) +
		geom_vline(xintercept=c(0.10, -0.10), linetype=3, colour="grey60") +
		geom_hline(yintercept=fdr.cut, linetype=3, colour="grey60") +
		scale_y_continuous(trans=revlog_trans(10), sec.axis = dup_axis(name=NULL)) +
		scale_colour_manual(values=c(Del="#0073C2FF", Amp="firebrick3", NS="#333333FF")) +
		xlim(-1.1, 1.1) +
		xlab("latent difference") + ylab("false discovery rate") +
		annotate("text", label=vplot.labs, x=c(-0.7, 0.7), y=0.3)
	,
	width = 6, height = 3, 
	file = insert(pdf.fn, "volcano")
);

