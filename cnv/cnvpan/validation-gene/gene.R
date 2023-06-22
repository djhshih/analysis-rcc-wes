# Analyze the CNA frequency of specific genes

library(io)
library(ggplot2)
library(tidyverse)

source("../../../R/config.R");
source("../validation-broad/compare.R");

pheno.m <- qread("../msk/msk-all-2021_cem_weights.tsv");
cna <- qread("../../../cbioportal/msk_all_2021/data_cna_gene.mtx");

out.fn <- filename("cna-freq", tag=c("msk-all"));
pdf.fn <- insert(out.fn, ext="pdf");
tsv.fn <- insert(out.fn, ext="tsv");

cna.m <- cna[, match(pheno.m$sample_id, colnames(cna))];

table(cna["CDKN2A", ], cna["CDKN2B", ], useNA="always")
table(cna["CDKN2A", ], cna["MTAP", ], useNA="always")

d <- data.frame(
	group = factor(pheno.m$group, levels=c("prim", "emet", "bmet"), labels=c("primary", "extracranial met", "brain met")),
	cancer_type = pheno.m$cancer_type,
	del_cdkn2a = as.integer(cna.m["CDKN2A", ] == -2),
	del_cdkn2b = as.integer(cna.m["CDKN2B", ] == -2),
	amp_mdm2 = as.integer(cna.m["MDM2", ] == 2),
	amp_myc = as.integer(cna.m["MYC", ] == 2),
	weight = pheno.m$weight,
	weight_norm = pheno.m$weight_norm
);
qwrite(d, insert(tsv.fn, "data"));

qdraw(
	ggplot(d, aes(x=cancer_type, fill=group)) +
		theme_classic() +
		facet_grid(. ~ group, scales="free_x") +
		geom_bar() + coord_flip() +
		scale_fill_manual(values=group.cols) +
		ylab("frequency") +
		xlab("") +
		theme(strip.background = element_blank())
	,
	width = 7, height = 3,
	file = insert(pdf.fn, c("cancer-type", "before-matching"))
)

freq.ct <- group_by(d, group, cancer_type) %>%
	summarize(weight = sum(weight_norm));

qdraw(
	ggplot(freq.ct, aes(x=cancer_type, y=weight, fill=group)) +
		theme_classic() +
		facet_grid(. ~ group, scales="free_x") +
		geom_col() + coord_flip() +
		scale_fill_manual(values=group.cols) +
		ylab("weight-adjusted frequency") +
		xlab("") +
		theme(strip.background = element_blank())
	,
	width = 7, height = 3,
	file = insert(pdf.fn, c("cancer-type", "after-matching"))
)

event.names <- c("amp_mdm2", "del_cdkn2a");

ref <- "brain met";
res <- compare_props(d, event.names, ref);

qwrite(res$sig, insert(tsv.fn, "p-values"));
qwrite(res$est, insert(tsv.fn, "estimates"));

rename_event <- function(event) {
	new.names <- unlist(lapply(
		strsplit(as.character(unique(event)), "_"),
		function(ss) {
			paste(toupper(ss[2]), ss[1])
		}
	));
	factor(event, levels=as.character(unique(event)), labels=new.names)
}

qdraw(
	plot_props(res, ylim=c(0, 0.3), bracket.y.step=0.05, tick.y.step=0.1),
	width = 3, height = 3,
	file = insert(pdf.fn, "bars")
)

