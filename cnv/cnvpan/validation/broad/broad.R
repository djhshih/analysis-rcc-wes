# Analyze the CNA frequency of chromosomes

library(io)
library(ggplot2)
library(tidyverse)
library(ggpubr)

source("../../../../R/config.R");
source("../compare.R");

pheno.m <- qread("../../msk/msk-all-2021_cem_weights.tsv");
cna <- qread("../../msk-all-2021_cna.mtx");

events <- qread("../../group/rcc-wes_cna_diff_nc.csv");

event.control <- 6;

events.sig <- events[c(event.control, which(events$q < 0.05)), ];

out.fn <- filename("broad-cna-freq", tag=c("msk-all"));
pdf.fn <- insert(out.fn, ext="pdf");
tsv.fn <- insert(out.fn, ext="tsv");

cna.m <- cna[, match(pheno.m$sample_id, colnames(cna))];

table(cna["8p", ], cna["8q", ], useNA="always")

events.mat <- mapply(
	function(region, event) {
		as.integer(cna.m[region, ] == ifelse(event == "loss", -1, 1))
	},
	events.sig$region, events.sig$event
);
event.names <- paste0(events.sig$event, "_", events.sig$region);
names(event.names) <- event.names;
colnames(events.mat) <- event.names;

d <- data.frame(
	group = factor(pheno.m$group,
		levels=c("prim", "emet", "bmet"),
		labels=c("primary", "extracranial met", "brain met")
	),
	cancer_type = pheno.m$cancer_type,
	weight = pheno.m$weight,
	weight_norm = pheno.m$weight_norm,
	events.mat
);
qwrite(d, insert(tsv.fn, "data"));

ref <- "brain met";
res <- compare_props(d, event.names, ref);

qwrite(res$sig, insert(tsv.fn, "p-values"));
qwrite(res$est, insert(tsv.fn, "estimates"));

qdraw(
	plot_props(res, ylim=c(0, 0.7)),
	width = 8, height = 3,
	file = insert(pdf.fn, "bars")
)

