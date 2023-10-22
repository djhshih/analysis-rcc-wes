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

load_all("~/projects/r/cnvpan")

cytoband <- qread("../../res/ucsc/hg38/cytoBand.rds");
genesDb.fname <- "../../res/ucsc/hg38/refGene.db";

input.fnames <- c(
	case = "rcc-wes_cna.mtx",
	control = "tcga-kirc_cna.mtx",
	control2 = "msk-all-2021-rcc-ecmet_cna.mtx"
);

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
#X <- cbind(X.case, Xs$control);
# NB use of "-" gets converted to '.', which causes problems in
# chrom_freq_tests
pheno <- data.frame(
	sample_id = c(colnames(X.case), colnames(Xs$control), colnames(Xs$control2)),
	#sample_id = c(colnames(X.case), colnames(Xs$control)),
	group = factor(c(
			rep("RCC_BM", ncol(X.case)),
			rep("TCGA_RCC_P", ncol(Xs$control)),
			rep("MSK_RCC_EM", ncol(Xs$control2))
		),
		levels = c("TCGA_RCC_P", "MSK_RCC_EM", "RCC_BM")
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
partition <- partitions[1];

# identitfy significant CNAs within each group

path <- file.path(sub("_", "", partition));

groups <- pheno %>%
	select(sample_id, group=starts_with(partition));

#groups$group <- with(groups, TODO);

cl <- factor(groups$group[match(colnames(X), groups$sample_id)]);

output.fname <- filename(path=path, output.fstem);
freq.stats <- cnvpan:::run_pipeline(X, cl, output.fname, chroms, wchroms, chrom.ngenes);

graphics.off();

# compare frequency of events across groups

sig.eventss <- lapply(freq.stats,
	function(stats) {
		d <- stats$summary;
		list(
			loss = as.character(d$chrom[d$status == "Loss"]),
			gain = as.character(d$chrom[d$status == "Gain"])
		)
	}
);

cn.types <- list(loss = -1, gain = 1);

# get events that are significant within at least one cohort
# sig.events <- lapply(names(cn.types),
# 	function(event) {
# 		Reduce(union, lapply(sig.eventss, function(x) x[[event]]))
# 	}
# );
# names(sig.events) <- names(cn.types);

# get events that are significant in the case cohort (last group)
sig.events <- lapply(names(cn.types),
	function(event) {
		sig.eventss[[length(sig.eventss)]][[event]]
	}
);
names(sig.events) <- names(cn.types);


groups <- levels(cl);
names(groups) <- groups;
counts <- lapply(cn.types,
	function (typev) {
		lapply(groups, function(group) apply(extreme(X[chroms, cl == group], typev), 1, sum));
	}
);

contrast <- c(RCC_BM=1, TCGA_RCC_P=-1, MSK_RCC_EM=-1);
contrast <- contrast[groups];

# competitive comparison
enrich.dfs <- lapply(names(cn.types),
	function(event) {

		counts.ref <- rowSums(data.frame(counts[[event]][contrast < 0]));
		counts.test <- rowSums(data.frame(counts[[event]][contrast > 0]));

		regions <- names(counts.test);

		enrich.res <- lapply(regions,
			function(region) {
				ct <- matrix(
					c(
						sum(counts.ref[names(counts.ref) != region]),
						sum(counts.test[names(counts.test) != region]),
						sum(counts.ref[names(counts.ref) == region]),
						sum(counts.test[names(counts.test) == region])
					),
					nrow=2
				);
				fisher.test(ct, alternative="greater")
			}
		);

		enrich.or <- unlist(lapply(enrich.res, function(h) h$estimate));
		enrich.p <- unlist(lapply(enrich.res, function(h) h$p.value));
		enrich.q <- rep(NA, length(enrich.p));
		idx <- regions %in% sig.events[[event]];
		enrich.q[idx] <- p.adjust(enrich.p[idx], method="BH");

		enrich.df <- data.frame(
			region = regions,
			event = event,
			odds_ratio = enrich.or,
			p = enrich.p,
			q = enrich.q
		)

		enrich.df
	}
);

enrich.df <- Reduce(rbind, enrich.dfs);

enrich.df[which(enrich.df$q < 0.10), ]

qwrite(enrich.df, tag(output.fname, tag="diff", ext="csv"));


ns <- lapply(cn.types,
	function (typev) {
		lapply(groups, function(group) apply(!is.na(X[chroms, cl == group]), 1, sum));
	}
);


# non-competitive enrichment analysis of copy-number events
noncompetitive_enrichment <- function(event, contrast) {
		counts.ref <- rowSums(data.frame(counts[[event]][contrast < 0]));
		counts.test <- rowSums(data.frame(counts[[event]][contrast > 0]));
		ns.ref <- rowSums(data.frame(ns[[event]][contrast < 0]));
		ns.test <- rowSums(data.frame(ns[[event]][contrast > 0]));

		regions <- names(counts.test);

		enrich.res <- lapply(regions,
			function(region) {
				idx <- names(counts.ref) == region;
				x.ref <- sum(counts.ref[idx]);
				n.ref <- sum(ns.ref[idx]);

				idx <- names(counts.test) == region;
				x.test <- sum(counts.test[idx]);
				n.test <- sum(ns.test[idx]);

				ct <- matrix(
					c(
						n.ref - x.ref,
						x.ref,
						n.test - x.test,
						x.test
					),
					nrow=2
				);
				fisher.test(ct, alternative="greater")
			}
		);

		enrich.or <- unlist(lapply(enrich.res, function(h) h$estimate));
		enrich.p <- unlist(lapply(enrich.res, function(h) h$p.value));
		enrich.q <- rep(NA, length(enrich.p));
		idx <- regions %in% sig.events[[event]];
		enrich.q[idx] <- p.adjust(enrich.p[idx], method="BH");
		#enrich.q <- p.adjust(enrich.p, method="BH");

		enrich.df <- data.frame(
			region = regions,
			event = event,
			odds_ratio = enrich.or,
			p = enrich.p,
			q = enrich.q
		)

		enrich.df
}

# non-competitive comparison
enrich.nc.dfs <- lapply(names(cn.types),
	noncompetitive_enrichment, contrast=contrast
);
enrich.nc.df <- Reduce(rbind, enrich.nc.dfs);
enrich.nc.df[which(enrich.nc.df$q < 0.10), ]

qwrite(enrich.nc.df, tag(output.fname, tag=c("diff", "nc"), ext="csv"));

contrast.bm.vs.prim <- c(RCC_BM=1, TCGA_RCC_P=-1, MSK_RCC_EM=0);
enrich.nc.bm.vs.prim.df <- Reduce(rbind, lapply(names(cn.types),
	noncompetitive_enrichment, contrast=contrast.bm.vs.prim
));
enrich.nc.bm.vs.prim.df[which(enrich.nc.bm.vs.prim.df$q < 0.10), ]

qwrite(enrich.nc.bm.vs.prim.df, tag(output.fname, tag=c("diff", "nc", "bm-vs-pr"), ext="csv"));

contrast.bm.vs.em <- c(RCC_BM=1, TCGA_RCC_P=0, MSK_RCC_EM=-1);
enrich.nc.bm.vs.em.df <- Reduce(rbind, lapply(names(cn.types),
	noncompetitive_enrichment, contrast=contrast.bm.vs.em
));
enrich.nc.bm.vs.em.df[which(enrich.nc.bm.vs.em.df$q < 0.10), ]

qwrite(enrich.nc.bm.vs.em.df, tag(output.fname, tag=c("diff", "nc", "bm-vs-em"), ext="csv"));

# TODO draw dot plot of odds ratio and q value

