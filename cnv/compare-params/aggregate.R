library(io)
library(dplyr)

out.fn <- filename("rcc-wes", tag="cnv-model");

pheno <- qread("../../annot/rcc-wes_sample-info_stage1.tsv");
samples <- pheno$sample_id[pheno$sample_type != "normal"];

qc <- qread("../summary.tsv");
qc.f <- qc[qc$sample_id %in% samples, ];

ascat.u <- qread("../ascat-unmatched/rcc-wes_ascat-unmatched_stats.tsv");
ascat <- qread("../ascat/rcc-wes_ascat_stats.tsv");
hatchet.wgs <- qread("../hatchet/run_hatchet/hatchet_result.tsv");
colnames(hatchet.wgs)[1] <- "sample_id";

d <- left_join(qc.f, ascat.u, by="sample_id") %>%
	full_join(ascat, by="sample_id", suffix=c("", "_ascat")) %>%
	full_join(hatchet.wgs, by="sample_id", suffix=c("", "_hatchet"));

with(d, cor(purity, purity_ascat, use="complete.obs"))
with(d, cor(purity, purity_hatchet, use="complete.obs"))
with(d, cor(ploidy, ploidy_hatchet, use="complete.obs"))

d.f <- filter(d, cn_qc == "pass", ascat_qc == "pass");

with(d.f, cor(purity, purity_ascat, use="complete.obs"))
with(d.f, cor(purity, purity_hatchet, use="complete.obs"))
with(d.f, cor(ploidy, ploidy_hatchet, use="complete.obs"))

qwrite(d, insert(out.fn, tag="params", ext="tsv"));

