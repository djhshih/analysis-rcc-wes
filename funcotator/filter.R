library(io)
library(dplyr)

library(tidyr)
library(ggplot2)

pheno <- qread("../annot/rcc-wes_sample-info_stage1.tsv");

table(pheno$matched)

#mut <- qread("../funcotator/rcc-wes_mut_w-matched-normal.pq");
mut <- qread("../funcotator/rcc-wes_mut.pq");

out.fn <- filename("rcc-wes", tag=c("mut"));

n.samples <- length(unique(mut$Tumor_Sample_Barcode));
print(n.samples)

mut <- mutate(mut,
	t_vaf = t_alt_count / (t_alt_count + t_ref_count),
	n_vaf = n_alt_count / (n_alt_count + n_ref_count)
);

with(mut, plot(n_alt_count, t_alt_count))

with(mut, plot(n_vaf, t_vaf))


