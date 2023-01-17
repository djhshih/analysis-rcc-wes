# Assess mutual exlcusivity of significant CNA events

library(io)
library(dplyr)

source("mut-excl.R")

pheno <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");
cna0 <- qread("rcc-wes_cna.mtx");

samples.sel <- pheno$sample_id[pheno$sample_type == "brain met"];
cna <- cna0[, colnames(cna0) %in% samples.sel];
#cna <- cna0;

out.fn <- filename("rcc-wes", tag=c("cna", "mut-excl"));

enrich.gain <- qread("rcc-wes_cna_paired-enrich_gain.tsv");
enrich.loss <- qread("rcc-wes_cna_paired-enrich_loss.tsv");
# data-set specific parameter
features.redundant <- c("7", "7p", "10", "14", "4");

fdr <- 0.1;
#features.gain <- enrich.gain$feature[which(enrich.gain$q < fdr)];
#features.loss <- enrich.loss$feature[which(enrich.loss$q < fdr)];
#features.gain <- setdiff(features.gain, features.redundant);
#features.loss <- setdiff(features.loss, features.redundant);


features.gain <- c("8q");
features.loss <- c("9p", "14q");

features <- list(gain=features.gain, loss=features.loss);

has.cna <- cna_to_events(cna, features$gain, features$loss);
res.d <- find_mut_excl_pairs(has.cna);

fdr <- 0.25;
res.d[res.d$q < fdr, ]

# --- Assess coverage

has.any.sig.cna <- apply(has.cna[unlist(features), ], 2, any);
table(has.any.sig.cna)
prop.table(table(has.any.sig.cna))

has.8q.or.14q <- apply(has.cna[c("8q", "14q"), ], 2, any);
table(has.8q.or.14q)
prop.table(table(has.8q.or.14q))

has.8q.or.14q.or.9p <- apply(has.cna[c("8q", "14q", "9p"), ], 2, any);
table(has.8q.or.14q.or.9p)
prop.table(table(has.8q.or.14q.or.9p))

colSums(has.cna[c("8q", "14q", "9p"), ])

# ---

qwrite(features, insert(out.fn, tag="features", ext="rds"));
qwrite(res.d, insert(out.fn, ext="tsv"));

