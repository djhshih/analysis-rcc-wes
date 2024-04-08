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

events.paired.loss <- qread("../../rcc-wes_cna_paired-enrich_loss.tsv");
events.paired.gain <- qread("../../rcc-wes_cna_paired-enrich_gain.tsv");

q.cut <- 0.1;

# ---

events.paired.sig <- rbind(
	filter(events.paired.loss, q < q.cut) %>% mutate(event = "loss"),
		# remove 14 since 14q is included; same for 4 and 10
		#filter(!feature %in% c("14", "10", "4"))
	filter(events.paired.gain, q < q.cut) %>% mutate(event = "gain")
		# remove 7p and 7q since 7 is signifcant
		#filter(!feature %in% c("7p", "7q"))
) %>% select(region = feature, event, odds_ratio, p, q) %>%
	mutate(analysis = "paired");



events.sig.all <- rbind(
	filter(events, q < q.cut) %>% mutate(analysis = "case-control"),
	events.paired.sig
);

# only include events that are significant in both analyses
events.sig <- group_by(events.sig.all, region, event) %>%
	summarize(n = n()) %>% ungroup() %>%
	filter(n > 1) %>% select(-n) %>% 
	arrange(
		factor(event, levels=c("loss", "gain")),
		as.integer(sub("p|q", "", region))
	);

# add 8p loss
events.sig <- rbind(
	events.sig,
	c("8p", "loss")
);

# event.control <- 23;

# events.sig <- rbind(
# 	select(events[event.control, ], region, event) %>%
# 		mutate(type = "control"),
# 	mutate(events.sig, type = "significant")
# );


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
res$sig$q <- p.adjust(res$sig$p, "bonferroni");

qwrite(res$sig, insert(tsv.fn, "p-values"));
qwrite(res$est, insert(tsv.fn, "estimates"));

qdraw(
	plot_props(res, ylim=c(0, 0.7)),
	#width = 8, height = 3,
	width = 4, height = 3,
	file = insert(pdf.fn, "bars")
)

