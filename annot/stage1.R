library(io)

# add normal samples
in.fn <- as.filename("rcc-wes_sample-info_stage0.tsv");
pheno <- qread(in.fn);

# match normal samples to each sample
pheno$normal_id <- unlist(lapply(1:nrow(pheno),
	function(i) {
		if (pheno$sample_type[i] == "normal") {
			NA
		} else {
			idx <- pheno$patient_id == pheno$patient_id[i];
			pheno.sel <- pheno[idx, ];
			normals <- pheno.sel$sample_id[pheno.sel$sample_type == "normal"];
			normals[1]
		}
	}
));

pheno$matched <- pheno$sample_type != "normal" & !is.na(pheno$normal_id);
pheno$matched[pheno$sample_type == "normal"] <- NA;

paths <- normalizePath(list_files("../bam", pattern=".*\\.bam", full=TRUE));
fnames <- list_files("../bam", pattern=".*\\.bam", full=FALSE);
samples <- sub(".bam$", "", fnames);
idx <- match(pheno$sample_id, samples);
pheno$bam_file <- paths[idx];

qwrite(pheno, insert(in.fn, "stage1", replace=TRUE));

qwrite(pheno$sample_id, "samples.vtr");
