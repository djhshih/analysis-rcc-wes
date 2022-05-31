library(io)
library(dplyr)

in.fname <- as.filename("rcc-wes_sample-info_stage1.tsv");
out.fname <- insert(in.fname, tag="stage2", replace=TRUE);
pheno0 <- qread(in.fname);

cn.qc <- qread("../cnv/summary.tsv");

pheno <- left_join(pheno0, select(cn.qc, sample_id, cn_qc));

qwrite(pheno, out.fname);

