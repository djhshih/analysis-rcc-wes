# Assess mutual exlcusivity of significant CNA events

library(io)
library(dplyr)

pheno0 <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");
cna <- qread("rcc-wes_cna.mtx");

out.fn <- filename("rcc-wes", tag=c("cna", "mut-excl"));

enrich.gain <- qread("rcc-wes_cna_paired-enrich_gain.tsv");
enrich.loss <- qread("rcc-wes_cna_paired-enrich_loss.tsv");
# data-set specific parameter
features.redundant <- c("7p", "7q", "10", "14", "4");

fdr <- 0.1;

features.gain <- enrich.gain$feature[which(enrich.gain$q < fdr)];
features.loss <- enrich.loss$feature[which(enrich.loss$q < fdr)];

# assume that the same feature is not both gained and lost
stopifnot(length(intersect(features.gain, features.loss)) == 0)

features <- c(
	features.gain, features.loss
);

directions <- c(rep(1, length(features.gain)), rep(-1, length(features.loss)));
names(directions) <- features;

# remove redundant features; need to update directions as well
idx <- ! features %in% features.redundant;
features <- features[idx];
directions <- directions[idx];


# convert from integer CNA to binary gain/loss-specific CNA
# apply operation per column (NB matrix is in column-major order)
has.cna <- cna[features, ] == directions;

# check has.cna is correct for the first event
stopifnot(has.cna[features[1], ] == (cna[features[1], ] == directions[1]))
stopifnot(
	has.cna[features[length(features)], ] == 
		(cna[features[length(features)], ] == directions[length(directions)])
)

feature.pairs <- list();
for (i in 1:(length(features)-1)) {
	for (j in (i+1):length(features)) {
		f1 <- features[i];
		f2 <- features[j];
		feature.pairs[[length(feature.pairs)+1]] <- c(f1, f2);
	}
}


# Test whether two events are mutually exclusive
# @params e1  a binary vector indicating whether event 1 occured
# @params e2  a binary vector indicating whether event 2 occured
mut_excl_test <- function(e1, e2) {
	ct <- matrix(
		c(
			sum(!e1 & !e2),
			sum(e1 & !e2),
			sum(!e1 & e2),
			sum(e1 & e2)
		),
		nrow=2,
	);
	h <- fisher.test(ct);
	h$ct <- ct;
	h
}

me.res <- lapply(feature.pairs,
	function(pair) {	
		e1 <- has.cna[pair[1], ];
		e2 <- has.cna[pair[2], ];
		mut_excl_test(e1, e2)
	}
);


me.ps <- vapply(me.res, function(h) h$p.value, 0);
me.ors <- vapply(me.res, function(h) h$estimate, 0);

me.cts <- lapply(me.res, function(h) h$ct);
ct.d <- data.frame(
	e00 = vapply(me.cts, function(x) x[1, 1], 0),
	e10 = vapply(me.cts, function(x) x[2, 1], 0),
	e01 = vapply(me.cts, function(x) x[1, 2], 0),
	e11 = vapply(me.cts, function(x) x[2, 2], 0)
);

# construct results table
res.d <- data.frame(
	feature1 = vapply(feature.pairs, function(x) x[1], ""),
	feature2 = vapply(feature.pairs, function(x) x[2], "")
);
res.d$dir1 <- directions[res.d$feature1];
res.d$dir2 <- directions[res.d$feature2];
res.d <- cbind(res.d, ct.d);
res.d$odds_ratio <- me.ors;
res.d$p <- me.ps;
res.d$q <- p.adjust(res.d$p, "BH");
res.d <- res.d[order(res.d$p), ];

fdr <- 0.1;
res.d[res.d$q < fdr, ]

mut_excl_test( has.cna["8q", ], has.cna["14q", ] )$ct
mut_excl_test( has.cna["7", ], has.cna["14q", ] )$ct
mut_excl_test( has.cna["1q", ], has.cna["14q", ] )$ct

qwrite(res.d, insert(out.fn, ext="tsv"));

