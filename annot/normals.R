library(io)

pheno <- qread("rcc-wes_sample-info_stage1.tsv");
normals <- pheno$sample_id[pheno$sample_type == "normal"];
normal.bams <- sprintf("%s.bam", normals);

paths <- normalizePath(list_files("../bam", pattern=".*\\.bam", full=TRUE));
fnames <- list_files("../bam", pattern=".*\\.bam", full=FALSE);
normal.idx <- fnames %in% normal.bams;

normal.paths <- paths[normal.idx];
qwrite(normal.paths, "normals.vtr");

matched <- pheno$sample_id[!is.na(pheno$normal_id) & pheno$sample_type != "normal"];
qwrite(matched, "matched.vtr");

unmatched <- pheno$sample_id[is.na(pheno$normal_id) & pheno$sample_type != "normal"];
qwrite(unmatched, "unmatched.vtr");

