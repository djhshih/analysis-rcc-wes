# Assess mutual exlcusivity of significant CNA events

library(io)
library(dplyr)

source("mut-excl.R")

#pheno0 <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");
cna <- qread("rcc-wes_cna.mtx");

out.fn <- filename("rcc-wes", tag=c("cna", "mut-excl"));

enrich.gain <- qread("rcc-wes_cna_paired-enrich_gain.tsv");
enrich.loss <- qread("rcc-wes_cna_paired-enrich_loss.tsv");
# data-set specific parameter
features.redundant <- c("7p", "7q", "10", "14", "4");

fdr <- 0.1;
features.gain <- enrich.gain$feature[which(enrich.gain$q < fdr)];
features.loss <- enrich.loss$feature[which(enrich.loss$q < fdr)];
features.gain <- setdiff(features.gain, features.redundant);
features.loss <- setdiff(features.loss, features.redundant);

has.cna <- cna_to_events(cna, features.gain, features.loss);
res.d <- find_mut_excl_pairs(has.cna);

fdr <- 0.1;
res.d[res.d$q < fdr, ]

qwrite(list(gain=features.gain, loss=features.loss), insert(out.fn, tag="features", ext="rds"));
qwrite(res.d, insert(out.fn, ext="tsv"));

