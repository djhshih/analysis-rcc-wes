library(io)
library(dplyr)

source("../cnv/cnvpan/mut-excl.R");

pheno <- qread("../annot/rcc-wes_sample-info_stage2.tsv");
pheno.sc <- qread("./rcc-sc_sample-info.rds");

cna.sc <- qread("rcc-sc_cna.rds");
samples <- colnames(cna);

features <- list(
	gain = c("8q", "1q", "7q"),
	loss = c("14q", "4q", "10q")
);

has.cna.sc <- cna_to_events(cna.sc, features$gain, features$loss);
res.sc.d <- find_mut_excl_pairs(has.cna.sc);

res.sc.d

# --- Look at 8q and 14q 

# identify samples with both 8q gain and 14 loss by exome-seq
cna <- qread("../cnv/cnvpan/rcc-wes_cna.mtx");
both.8q.14q <- cna["8q", ] > 0 & cna["14q", ] < 0;
samples.both <- colnames(cna)[both.8q.14q];

intersect(samples.both, pheno.sc$sample_id)
pheno.sc.f <- filter(pheno.sc, sample_id %in% samples.both);

has.cna.sc.f <- has.cna.sc[, pheno.sc.f$id];

mut_excl_test(has.cna.sc.f["8q", ], has.cna.sc.f["14q", ])$ct

# identify samples with both 8q gain and 14 loss by scRNA-seq
both.8q.14q.sc <- cna.sc["8q", ] > 0 & cna.sc["14q", ] < 0;
clones.both <- colnames(cna.sc)[both.8q.14q.sc];

filter(pheno.sc, id %in% clones.both)

cna[c("8q", "14q"), "MDA_71_BMF"]

