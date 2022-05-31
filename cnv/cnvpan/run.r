# ==============================================================================
# PURPOSE
# Copy-number event frequency analysis and plotting

# ==============================================================================
# PREAMBLE
# 

library(io)
library(RColorBrewer)
library(ggplot2)
library(MASS)
library(RSQLite)
library(dplyr)
library(cnvpan)

cytoband <- qread("data/ucsc/hg38/cytoBand.rds");
genesDb.fname <- "data/ucsc/hg38/refGene.db";

input.fnames <- c(case="rcc-wes_cna.mtx", control="tcga-kirc_cna.mtx", control2="msk-impact-2017-rcc-prim_cna.mtx");

pheno.case.fname <- "../../annot/rcc-wes_sample-info_stage2.tsv";

output.fstem <- "rcc-wes_cna";

chrom.arms.only <- TRUE;
rm.chrX <- TRUE;


# ==============================================================================
# INPUT
# 

Xs <- lapply(input.fnames, qread);

pheno.case <- qread(pheno.case.fname);

X.case <- Xs$case[,
	pheno.case$sample_id[
		pheno.case$sample_type == "brain met" & 
		pheno.case$cn_qc == "pass"
	]
];

stopifnot(rownames(X.case) == rownames(Xs$control));
stopifnot(rownames(X.case) == rownames(Xs$control2));

X <- cbind(X.case, Xs$control, Xs$control2);
# NB use of "-" gets converted to '.', which causes problems in
# chrom_freq_tests
pheno <- data.frame(
	sample_id = c(colnames(X.case), colnames(Xs$control), colnames(Xs$control2)),
	group = factor(c(
			rep("RCC_BM", ncol(X.case)),
			rep("TCGA_RCC_P", ncol(Xs$control)),
			rep("MSK_RCC_P", ncol(Xs$control2))
		),
		levels = c("RCC_BM", "TCGA_RCC_P", "MSK_RCC_P")
	)
);

chroms <- rownames(X);

if (chrom.arms.only) {
	# remove whole chromosomes
	chroms <- grep("p|q", chroms, value=TRUE);
}

if (rm.chrX) {
	# remove the X chromosome
	chroms <- chroms[chroms != "Xp" & chroms != "Xq" & chroms != "X"];
}

chrom.arms.df <- cytoband$chrom.arms;
rownames(chrom.arms.df) <- with(chrom.arms.df, paste(chromosome, arm, sep=""));

chrom.ngenes <- cnvpan:::count_genes_on_chroms(chrom.arms.df[chroms, ],  genesDb.fname);

wchroms <- as.character(1:22);


options(filenamer.path.timestamp=0);
options(filenamer.timestamp=0);


partitions <- colnames(pheno)[-1];

for (partition in partitions) {

	message(partition);

	path <- file.path(sub("_", "", partition));

	groups <- pheno %>%
		select(sample_id, group=starts_with(partition));

	#groups$group <- with(groups, TODO);

	cl <- factor(groups$group[match(colnames(X), groups$sample_id)]);

	output.fname <- filename(path=path, output.fstem);
	cnvpan:::run_pipeline(X, cl, output.fname, chroms, wchroms, chrom.ngenes);

	graphics.off();

}
