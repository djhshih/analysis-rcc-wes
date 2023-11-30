# Compare the CNA frequency of chromosomes among groups

library(io)
library(ggplot2)
library(tidyverse)
library(ggpubr)

source("../../R/config.R");
source("validation/compare.R");

pheno <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");
cna.case <- qread("rcc-wes_cna.mtx");
cna.control <- qread("tcga-kirc_cna.mtx");
cna.control2 <- qread("msk-all-2021-rcc-ecmet_cna.mtx");

out.fn <- filename("rcc-wes", tag="broad-cna-freq");
pdf.fn <- insert(out.fn, ext="pdf");
tsv.fn <- insert(out.fn, ext="tsv");

events <- qread("group/rcc-wes_cna_diff_nc.csv");

q.cut <- 0.1;

# ---

events.sig <- filter(events, q < q.cut);

event.names <- paste(events.sig$event, events.sig$region, sep="_");
names(event.names) <- event.names;

pheno.m <- data.frame(
	sample_id = c(colnames(cna.control), colnames(cna.control2), colnames(cna.case)),
	group = factor(
		c(
			rep("primary", ncol(cna.control)), 
			rep("extracranial met", ncol(cna.control2)),
			rep("brain met", ncol(cna.case))
		),
		levels = c("primary", "extracranial met", "brain met")
	)
)

cna.m <- cbind(cna.control, cna.control2, cna.case);

events.mat <- mapply(
	function(region, event) {
		as.integer(cna.m[region, ] == ifelse(event == "loss", -1, 1))
	},
	events.sig$region, events.sig$event
);

names(event.names) <- event.names;
colnames(events.mat) <- event.names;

d <- data.frame(
	group = pheno.m$group, 
	weight = 1,
	events.mat
);
qwrite(d, insert(tsv.fn, "data"));

ref <- "brain met";
res <- compare_props(d, event.names, ref);
#res$sig$q <- p.adjust(res$sig$p, "bonferroni");

qwrite(res$sig, insert(tsv.fn, "p-values"));
qwrite(res$est, insert(tsv.fn, "estimates"));

qdraw(
	plot_props(res, ylim=c(0, 0.7)),
	width = 8, height = 3,
	file = insert(pdf.fn, "bars")
)

