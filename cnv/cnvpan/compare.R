# Perform pair-matched analysis on copy-number profiles
# of brain met vs. non-brain met comparments

library(io)
library(dplyr)
library(exact2x2)  # mcnemar.exact
library(binom)

library(reshape2)
library(ggplot2)
library(ggsci)

# mid-p McNemar exact conditional test
mcnemar_exact <- function(ct, b=NULL, c=NULL, alternative = "two.sided", ...) {
	if (!is.null(ct)) {
		b <- ct[1, 2];
		c <- ct[2, 1];
	}
	if (b + c == 0) {
		structure(
			list(p.value = 1, estimate = NA, statistic = b, conf.int = c(0, 1), parameter = b + c),
			class = "htest"
		)
	} else {
		exactci::binom.exact(b, b + c, p = 0.5, alternative = alternative, midp = TRUE, ...)
	}
}

pheno0 <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");
cna <- qread("rcc-wes_cna.mtx");

out.fn <- filename("rcc-wes", tag=c("cna", "paired-enrich"));
tsv.fn <- insert(out.fn, ext="tsv");
rds.fn <- insert(out.fn, ext="rds");
pdf.fn <- insert(out.fn, ext="pdf");

features <- rownames(cna);

with(pheno0, table(cn_qc))

pheno <- filter(pheno0, cn_qc == "pass", sample_type != "normal");

bm.d <- group_by(pheno, patient_id) %>%
	summarize(
		bm_matched = "brain met" %in% sample_type & 
		any(c("primary", "extracranial met")  %in% sample_type)
	);

nrow(pheno)
with(pheno, table(sample_type))
with(pheno, length(unique(patient_id)))
with(bm.d, length(unique(patient_id)))
with(bm.d, table(bm_matched))

ncol(cna)

idx <- match(colnames(cna), pheno$sample_id);
idx <- idx[!is.na(idx)];
patients.bm.matched <- bm.d$patient_id[bm.d$bm_matched];
patients.all <- unique(sort(intersect(pheno$patient_id[idx], patients.bm.matched)));

samples <- intersect(colnames(cna), pheno$sample_id[pheno$patient_id %in% patients.all]);
length(patients.all)
length(samples)


# construct array with copy-number status for each chromosome / chromosome arm
# in each compartment (BM vs. non-BM)
# within each patient
bm.m <- array(0, dim=c(length(patients.all), 2, length(features)));
dimnames(bm.m) <- list(
	patient_id = patients.all,
	sample_type = c("not_bm", "bm"),
	feature = features
);

idx <- match(samples, pheno$sample_id);
idx <- idx[!is.na(idx)];
stypes <- ifelse(pheno$sample_type[idx] == "brain met",
	"bm", "not_bm"
);
patients <- pheno$patient_id[idx];
for (i in 1:length(samples)) {
	bm.m[patients[i], stypes[i], features] <- cna[features, samples[i]];
}

bm.m[, , "8p"]
bm.m[, , "8q"]

# check that a specific sample is annotated correctly
cna["8p", c("MDA_2_BMF", "MDA_2_ECMF")]
bm.m["MDA_2", , "8p"]


# construct contingency table from copy-number aberration matrix
mut_mat_to_ct <- function(mat, val=1) {
	matrix(c(
			sum(mat[,1] == 0 & mat[,2] == 0),
			sum(mat[,1] %in% val & mat[,2] == 0),
			sum(mat[,1] == 0 & mat[,2] %in% val),
			sum(mat[,1] %in% val & mat[,2] %in% val)
		),
		nrow=2
	)
}

# ---

# paired analysis using exact McNemar's test

cts.gain <- apply(bm.m, 3, mut_mat_to_ct, val=1, simplify=FALSE);

hs.paired.gain <- lapply(cts.gain, mcnemar_exact, alternative="greater");
d.paired.gain <- data.frame(
	feature = names(hs.paired.gain),
	b = unlist(lapply(cts.gain, function(ct) ct[1,2])),
	odds_ratio = unname(unlist(lapply(hs.paired.gain, function(h) h$estimate))),
	p = unname(unlist(lapply(hs.paired.gain, function(h) h$p.value)))
);
b.cut <- 4;
idx <- d.paired.gain$b >= b.cut;
d.paired.gain$q <- NA;
d.paired.gain$q[idx] = p.adjust(d.paired.gain$p[idx], method="BH")

d.paired.gain <- d.paired.gain[order(d.paired.gain$p), ];

d.paired.gain[which(d.paired.gain$p < 0.05), ]

features.paired.gain <- d.paired.gain$feature[which(d.paired.gain$q < 0.1)];
cts.gain[features.paired.gain]

qwrite(cts.gain, insert(rds.fn, c("gain", "contingency-tables")))
qwrite(d.paired.gain, insert(tsv.fn, "gain"));

# ---

cts.loss <- apply(bm.m, 3, mut_mat_to_ct, val=-1, simplify=FALSE);

hs.paired.loss <- lapply(cts.loss, mcnemar_exact, alternative="greater");
d.paired.loss <- data.frame(
	feature = names(hs.paired.loss),
	b = unlist(lapply(cts.loss, function(ct) ct[1,2])),
	odds_ratio = unname(unlist(lapply(hs.paired.loss, function(h) h$estimate))),
	p = unname(unlist(lapply(hs.paired.loss, function(h) h$p.value)))
);
idx <- d.paired.loss$b >= b.cut;
d.paired.loss$q <- NA;
d.paired.loss$q[idx] = p.adjust(d.paired.loss$p[idx], method="BH")

d.paired.loss <- d.paired.loss[order(d.paired.loss$p), ];

d.paired.loss[which(d.paired.loss$p < 0.05), ]

features.paired.loss <- d.paired.loss$feature[which(d.paired.loss$q < 0.1)];
cts.loss[features.paired.loss]

qwrite(cts.loss, insert(rds.fn, c("loss", "contingency-tables")))
qwrite(d.paired.loss, insert(tsv.fn, "loss"));

# ---

cts <- apply(bm.m, 3, mut_mat_to_ct, val=c(-1, 1), simplify=FALSE);

n.shared <- sum(unlist(lapply(cts, function(ct) ct[2, 2])));
n.bm.specific <- sum(unlist(lapply(cts, function(ct) ct[1, 2])));
n.specific <- sum(unlist(lapply(cts, function(ct) ct[1, 2] + ct[2, 1])));

n.shared / (n.specific + n.shared)

n.shared.gain <- sum(unlist(lapply(cts.gain, function(ct) ct[2, 2])));
n.bm.specific.gain <- sum(unlist(lapply(cts.gain, function(ct) ct[1, 2])));
n.specific.gain <- sum(unlist(lapply(cts.gain, function(ct) ct[1, 2] + ct[2, 1])));

n.shared.gain / (n.specific.gain + n.shared.gain)

n.shared.loss <- sum(unlist(lapply(cts.loss, function(ct) ct[2, 2])));
n.bm.specific.loss <- sum(unlist(lapply(cts.loss, function(ct) ct[1, 2])));
n.specific.loss <- sum(unlist(lapply(cts.loss, function(ct) ct[1, 2] + ct[2, 1])));

n.shared.loss / (n.specific.loss + n.shared.loss)

# ---

cts.gain[features.paired.gain]

ct_to_vec <- function(ct) {
	c(
		bm = ct[1, 2],
		"non-bm" = ct[2, 1],
		shared = ct[2, 2]
	)
}


plot_comparison <- function(cts, features, exclude) {
	others <- colSums(do.call(rbind,
		lapply(cts[! names(cts) %in% c(features, exclude)], ct_to_vec)
	));
	sig.mat <- do.call(rbind, lapply(cts[features], ct_to_vec));
	sig.mat <- rbind(sig.mat, other=others);
	names(dimnames(sig.mat)) <- c("event", "set");
	total.mat <- matrix(rowSums(sig.mat), nrow=nrow(sig.mat), ncol=ncol(sig.mat),
		dimnames=dimnames(sig.mat));

	sig.df <- left_join(
		melt(sig.mat, value.name = "count"),
		melt(total.mat, value.name = "total"),
		by = names(dimnames(sig.mat))
	);
	sig.df <- cbind(
		sig.df,
		with(sig.df, 
			binom.confint(count, total,
				method = "agresti-coull", conf.level = 0.8
			)[, -(1:3)]
		)
	);
	sig.df$lower <- pmax(sig.df$lower, 0);
	sig.df$upper <- pmin(sig.df$upper, 1);

	ggplot(sig.df, aes(x = event, y = mean, ymin = lower, ymax = upper, fill=set)) +
		theme_bw()	+ scale_fill_manual(values=c("#E18727FF", "#FFDC91FF", "#777777")) +
		#geom_col(position="dodge") + 
		geom_col() + 
		#geom_errorbar(width=0.3, position=position_dodge(width=0.9)) + 
		xlab("") + ylab("proportion") +
		labs(fill=NULL) + 
		theme(legend.position = "bottom")
}

chroms <- as.character(1:22);

# remove 7p and 7q since 7 is already significant
features.paired.gain.sel <- setdiff(features.paired.gain, c("7p", "7q"));

qdraw(
	plot_comparison(cts.gain, features.paired.gain.sel, exclude=chroms) +
		ggtitle("gain")
	,
	width = 3, height = 4,
	file = insert(pdf.fn, tag="gain")
)

# remove 14 since 14q is included; same for 10 and 4
features.paired.loss.sel <- setdiff(features.paired.loss, c("14", "10", "4"));

qdraw(
	plot_comparison(cts.loss, features.paired.loss.sel, exclude=chroms) +
		ggtitle("loss")
	,
	width = 3, height = 4,
	file = insert(pdf.fn, tag="loss")
)

