library(io)
library(dplyr)
library(exact2x2)  # mcnemar.exact

pheno0 <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");
cna <- qread("rcc-wes_cna.mtx");

features <- rownames(cna);

with(pheno0, table(cn_qc))

pheno <- filter(pheno0, cn_qc == "pass", sample_type != "normal");

# paired analysis using exact McNemar's test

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


# construct contingency table from mutation matrix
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

cts.gain <- apply(bm.m, 3, mut_mat_to_ct, val=1, simplify=FALSE);

hs.paired.gain <- lapply(cts.gain, mcnemar.exact);
d.paired.gain <- data.frame(
	feature = names(hs.paired.gain),
	odds_ratio = unname(unlist(lapply(hs.paired.gain, function(h) h$estimate))),
	p = unname(unlist(lapply(hs.paired.gain, function(h) h$p.value)))
);
d.paired.gain$q = p.adjust(d.paired.gain$p, method="BH")

d.paired.gain <- d.paired.gain[order(d.paired.gain$p), ];

d.paired.gain[which(d.paired.gain$p < 0.1), ]

features.paired.gain <- d.paired.gain$feature[which(d.paired.gain$p < 0.1)];
cts.gain[features.paired.gain]

# ---

cts.loss <- apply(bm.m, 3, mut_mat_to_ct, val=-1, simplify=FALSE);

hs.paired.loss <- lapply(cts.loss, mcnemar.exact);
d.paired.loss <- data.frame(
	feature = names(hs.paired.loss),
	odds_ratio = unname(unlist(lapply(hs.paired.loss, function(h) h$estimate))),
	p = unname(unlist(lapply(hs.paired.loss, function(h) h$p.value)))
);
d.paired.loss$q = p.adjust(d.paired.loss$p, method="BH")

d.paired.loss <- d.paired.loss[order(d.paired.loss$p), ];

d.paired.loss[which(d.paired.loss$p < 0.1), ]

features.paired.loss <- d.paired.loss$feature[which(d.paired.loss$p < 0.1)];
cts.loss[features.paired.loss]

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

