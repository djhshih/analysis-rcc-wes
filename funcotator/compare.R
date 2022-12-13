library(io)
library(dplyr)
library(exact2x2)  # mcnemar.exact

pheno0 <- qread("../annot/rcc-wes_sample-info_stage2.tsv");
rcc <- qread("rcc-wes_maf_pass.pq");

rcc <- left_join(rcc, select(pheno0, Tumor_Sample_Barcode=sample_id, patient_id, sample_type, matched));

gene.count.cutoff <- 3;

msk.prim <- qread("msk/msk-impact-2017_rcc_prim.maf.pq");
tcga.kirc <- qread("tcga/tcga-kirc-2018.maf.pq");

coding.vclasses <- c(
	"Frame_Shift_Del", "Frame_Shift_Ins", "Nonsense_Mutation", "Splice_Site",
	"In_Frame_De", "In_Frame_Ins", "Missense_Mutation"
);

core_cols <- function(x) {
	select(x,
		Hugo_Symbol, Chromosome, Start_Position, Tumor_Sample_Barcode, 
		patient_id, sample_type, matched,
		Variant_Classification, Protein_Change
	)
}

# compare mutation burden of samples with failed vs. pass QC
tmb.d <- group_by(rcc, Tumor_Sample_Barcode) %>%
	summarize(mut_count = n());

pheno <- left_join(pheno0, tmb.d, by=c("sample_id"="Tumor_Sample_Barcode"));

library(ggplot2)
ggplot(pheno, aes(x=cn_qc, y=mut_count)) +
	theme_classic() +
	geom_jitter(width=0.3) + 
	scale_y_log10()

summary(filter(pheno, cn_qc == "pass")$mut_count)

mut.low <- filter(tmb.d, mut_count < 10)$Tumor_Sample_Barcode;

filter(rcc, Tumor_Sample_Barcode %in% mut.low) %>% core_cols()

pheno$mut_qc <- ifelse(pheno$sample_id %in% mut.low, "fail", "pass");


rcc.f <- filter(rcc, Variant_Classification %in% coding.vclasses);

# add OR combinations of mutations
add_mut_combo <- function(mut, combos) {
	# add the OR-combination of mutations
  # combination is active if any gene in combination is mutated
	muts.add <- do.call(rbind, lapply(combos, function(combo) {
		idx <- mut$Hugo_Symbol %in% combo;
		combo.name <- paste0(combo, collapse="_");
		mut.add <- mut[idx, ];
		mut.add$Hugo_Symbol <- combo.name;
		mut.add
	}));

	rbind(mut, muts.add)
}

combos <- list(c("PIK3CA", "PTEN"));
names(combos) <- unlist(lapply(combos, function(combo) paste0(combo, collapse="_")));

msk.prim.f <- filter(msk.prim, Variant_Classification %in% coding.vclasses);
tcga.kirc.f <- filter(tcga.kirc, Variant_Classification %in% coding.vclasses);

rcc.f <- add_mut_combo(rcc.f, combos);
msk.prim.f <- add_mut_combo(msk.prim.f, combos);
tcga.kirc.f <- add_mut_combo(tcga.kirc.f, combos);

counts.rcc <- group_by(rcc.f, Hugo_Symbol) %>%
	summarize(n = length(unique(patient_id)));

counts.msk.prim <- group_by(msk.prim.f, Hugo_Symbol) %>%
	summarize(n = length(unique(Tumor_Sample_Barcode)));

counts.tcga.kirc <- group_by(tcga.kirc.f, Hugo_Symbol) %>%
	summarize(n = length(unique(Tumor_Sample_Barcode)));

mut.ref <- msk.prim.f;
counts.ref <- counts.msk.prim;

#mut.ref <- tcga.kirc.f;
#counts.ref <- counts.tcga.kirc;

ns <- c(
	length(unique(mut.ref$Tumor_Sample_Barcode)),
	length(unique(rcc$patient_id))
);

counts <- inner_join(counts.ref, counts.rcc, by="Hugo_Symbol");

counts %>% arrange(-n.x)
counts %>% arrange(-n.y)

# competitive test within each cohort
# accounts for cohort-specific mutation rates
comp_test <- function(gene, counts, alternative) {
	idx <- counts$Hugo_Symbol %in% gene;
	counts.sel <- colSums(counts[idx, -1, drop=FALSE]);
	counts.other <- colSums(counts[!idx, -1, drop=FALSE]);
	ct <- matrix(
		c(counts.other, counts.sel),
		nrow=2
	);
	fisher.test(ct, alternative=alternative)
}

# first column of counts: reference
enrich_test <- function(gene, counts, ns, alternative) {
	idx <- counts$Hugo_Symbol %in% gene;
	counts.sel <- colSums(counts[idx, -1, drop=FALSE]);
	ct <- matrix(
		c(
			ns - counts.sel,
			counts.sel
		),
		nrow=2
	);
	fisher.test(ct, alternative=alternative)
}


# ---

genes <- counts$Hugo_Symbol;

# enrichment test, using all samples

hs <- lapply(genes, function(g) enrich_test(g, counts, ns, alternative="two.sided"));
odds.ratios <- unlist(lapply(hs, function(h) h$estimate));
ps <- unlist(lapply(hs, function(h) h$p.value));
qs <- p.adjust(ps, method="BH");

d <- data.frame(
	gene = genes,
	odds_ratio = odds.ratios,
	p = ps,
	q = qs
);

summary(d$odds_ratio)

d <- d[order(d$p), ];
head(d)
d[d$q < 0.1, ]


# ---

# competitive test, using all samples

hs <- lapply(genes, function(g) comp_test(g, counts, alternative="greater"));
odds.ratios <- unlist(lapply(hs, function(h) h$estimate));
ps <- unlist(lapply(hs, function(h) h$p.value));
qs <- p.adjust(ps, method="BH");

d <- data.frame(
	gene = genes,
	odds_ratio = odds.ratios,
	p = ps,
	q = qs
);

d <- d[order(d$p), ];
d[d$q < 0.25, ]

# ---

rcc.f.m <- filter(rcc.f, Variant_Classification %in% coding.vclasses, matched);

filter(rcc.f, Hugo_Symbol %in% combos$PIK3CA_PTEN) %>% select(Hugo_Symbol, patient_id, sample_type, Variant_Classification)
filter(rcc.f.m, Hugo_Symbol %in% combos$PIK3CA_PTEN) %>% select(Hugo_Symbol, patient_id, sample_type, Variant_Classification)

counts.rcc.m <- group_by(rcc.f.m, Hugo_Symbol) %>%
	summarize(n = length(unique(patient_id)));

counts.m <- inner_join(counts.ref, counts.rcc.m, by="Hugo_Symbol");

counts.m %>% arrange(-n.x)
counts.m %>% arrange(-n.y)

# ---

# enrichment test, using only matched samples

counts.m.f <- filter(counts.m, n.y >= gene.count.cutoff);

hs <- lapply(genes,
	function(g) enrich_test(g, counts.m.f, ns, alternative="two.sided")
);
odds.ratios <- unlist(lapply(hs, function(h) h$estimate));
ps <- unlist(lapply(hs, function(h) h$p.value));
qs <- p.adjust(ps, method="BH");

d <- data.frame(
	gene = genes,
	odds_ratio = odds.ratios,
	p = ps,
	q = qs
);

summary(d$odds_ratio)

d <- d[order(d$p), ];
head(d)
d[d$q < 0.1, ]

filter(d, gene %in% names(combos))

filter(counts.m.f, Hugo_Symbol == "SF3B1")

filter(counts.m.f, Hugo_Symbol %in% names(combos))

# ---

# paired analysis using exact McNemar's test

pheno <- filter(pheno, mut_qc == "pass");

bm.d <- group_by(pheno, patient_id) %>%
	summarize(
		bm_matched = "brain met" %in% sample_type & ("primary" %in% sample_type | "extracranial met" %in% sample_type)
	);

bm.matched.patients <- bm.d$patient_id[bm.d$bm_matched];

#rcc.fm <- filter(rcc.f, patient_id %in% bm.matched.patients, matched);
rcc.fm <- filter(rcc.f, patient_id %in% bm.matched.patients);
gene.counts.d <- group_by(rcc.fm, Hugo_Symbol) %>%
	summarize(n = length(unique(patient_id)));

filter(gene.counts.d, Hugo_Symbol %in% unlist(combos))
filter(gene.counts.d, Hugo_Symbol %in% names(combos))

genes <- filter(gene.counts.d, n >= gene.count.cutoff)$Hugo_Symbol;

bm.m <- array(0, dim=c(length(bm.matched.patients), 2, length(genes)));
dimnames(bm.m) <- list(
	patient_id = bm.matched.patients,
	sample_type = c("not_bm", "bm"),
	gene = genes
);

for (gene in genes) {
	d <- filter(rcc.fm, Hugo_Symbol == gene);
	pids <- d$patient_id;
	stypes <- ifelse(d$sample_type == "brain met", 2, 1);
	bm.m[pids, stypes, gene] <- 1;
}

filter(rcc.fm, Hugo_Symbol == "SYNE1") %>% core_cols()
filter(rcc.fm, Hugo_Symbol == "WDFY3") %>% core_cols()
filter(rcc.fm, Hugo_Symbol == "RGPD3") %>% core_cols()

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

cts <- apply(bm.m, 3, mut_mat_to_ct, simplify=FALSE);

hs.paired <- lapply(cts, mcnemar.exact);
d.paired <- data.frame(
	gene = names(hs.paired),
	n = gene.counts.d$n[match(names(hs.paired), gene.counts.d$Hugo_Symbol)],
	odds_ratio = unname(unlist(lapply(hs.paired, function(h) h$estimate))),
	p = unname(unlist(lapply(hs.paired, function(h) h$p.value)))
);
d.paired$q = p.adjust(d.paired$p, method="BH")

d.paired <- d.paired[order(d.paired$p), ];

d.paired[which(d.paired$p < 0.5), ]

genes.paired <- d.paired$gene[which(d.paired$p < 0.1)];
cts[genes.paired]

filter(d.paired, gene %in% names(combos));

cts[unlist(combos)]
cts[names(combos)]

n.shared <- sum(unlist(lapply(cts, function(ct) ct[2, 2])));
n.bm.specific <- sum(unlist(lapply(cts, function(ct) ct[1, 2])));
n.specific <- sum(unlist(lapply(cts, function(ct) ct[1, 2] + ct[2, 1])));

n.shared / (n.specific + n.shared)

# ---

