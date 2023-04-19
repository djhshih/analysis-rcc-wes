library(io)
library(cngpld)
library(dplyr)

genome <- "hg38";

pheno <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");
seg0 <- qread("rcc-wes_ascat-unmatched.lgr.seg");
seg.ref <- qread("../cnvpan/msk/msk-impact-2017_rcc_prim_hg38.seg");

samples.bm <- pheno$sample_id[pheno$sample_type == "brain met"];

seg <- seg0[, c("sample", "chr", "startpos", "endpos")];
seg$nprobes <- seg$endpos - seg$startpos + 1;
seg$logr <- seg0$logr;
seg <- seg[seg$sample %in% samples.bm, ];

seg.colnames <- c("sample", "chromosome", "start", "end", "nprobes", "logr");
colnames(seg) <- seg.colnames;
colnames(seg.ref) <- seg.colnames;

options(mc.cores=8);
fits <- cngpld::compare_segs(seg, seg.ref);

# check for failures
print(which(unlist(lapply(fits$del, function(x) ! is(x$model, "gpldiff")))));

# enriched regions
regions.bm <- summary(fits, genome=genome, lodds.cut=3);
print(filter(regions.bm, end - start + 5 > 1e6, abs(ldiff) > 0.10, fdr < 0.1, n_obs > 10))

