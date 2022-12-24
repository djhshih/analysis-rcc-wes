library(io)
library(dplyr)
library(exact2x2)  # mcnemar.exact

pheno0 <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");
cna <- qread("rcc-wes_cna.mtx");

features <- rownames(cna);

pheno <- filter(pheno0, cn_qc == "pass", sample_type != "normal");

# paired analysis using exact McNemar's test

bm.d <- group_by(pheno, patient_id) %>%
	summarize(
		bm_matched = "brain met" %in% sample_type & 
		("primary" %in% sample_type | "extracranial met" %in% sample_type)
	);

idx <- match(colnames(cna), pheno$sample_id);
idx <- idx[!is.na(idx)];
patients.bm.matched <- bm.d$patient_id[bm.d$bm_matched];
patients.all <- unique(sort(intersect(pheno$patient_id[idx], patients.bm.matched)));

samples <- intersect(colnames(cna), pheno$sample_id[pheno$patient_id %in% patients.all]);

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
bm.m[patients, stypes, features] <- cna[features, samples];

# construct contingency table from mutation matrix
mut_mat_to_ct <- function(mat) {
	matrix(c(
			sum(mat[,1] == 0 & mat[,2] == 0),
			sum(mat[,1] == 1 & mat[,2] == 0),
			sum(mat[,1] == 0 & mat[,2] == 1),
			sum(mat[,1] == 1 & mat[,2] == 1)
		),
		nrow=2
	)
}

mut_mat_to_ct <- function(mat) {
	matrix(c(
			sum(mat[,1] == 0 & mat[,2] == 0),
			sum(mat[,1] == -1 & mat[,2] == 0),
			sum(mat[,1] == 0 & mat[,2] == -1),
			sum(mat[,1] == -1 & mat[,2] == -1)
		),
		nrow=2
	)
}

cts <- apply(bm.m, 3, mut_mat_to_ct, simplify=FALSE);

hs.paired <- lapply(cts, mcnemar.exact);
d.paired <- data.frame(
	feature = names(hs.paired),
	#n = gene.counts.d$n[match(names(hs.paired), gene.counts.d$Hugo_Symbol)],
	odds_ratio = unname(unlist(lapply(hs.paired, function(h) h$estimate))),
	p = unname(unlist(lapply(hs.paired, function(h) h$p.value)))
);
d.paired$q = p.adjust(d.paired$p, method="BH")

d.paired <- d.paired[order(d.paired$p), ];

d.paired[which(d.paired$p < 0.5), ]

genes.paired <- d.paired$gene[which(d.paired$p < 0.1)];
cts[genes.paired]

n.shared <- sum(unlist(lapply(cts, function(ct) ct[2, 2])));
n.bm.specific <- sum(unlist(lapply(cts, function(ct) ct[1, 2])));
n.specific <- sum(unlist(lapply(cts, function(ct) ct[1, 2] + ct[2, 1])));

n.shared / (n.specific + n.shared)

# ---

