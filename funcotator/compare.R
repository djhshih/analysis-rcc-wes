library(io)
library(dplyr)

pheno <- qread("../annot/rcc-wes_sample-info_stage1.tsv");
rcc <- qread("rcc-wes_maf_pass.pq");

rcc <- left_join(rcc, select(pheno, Tumor_Sample_Barcode=sample_id, patient_id));

msk.prim <- qread("msk/msk-impact-2017_rcc_prim.maf.pq");

coding.vclasses <- c(
	"Frame_Shift_Del", "Frame_Shift_Ins", "Nonsense_Mutation", "Splice_Site",
	"In_Frame_De", "In_Frame_Ins", "Missense_Mutation"
);

ns <- c(
	length(unique(msk.prim$Tumor_Sample_Barcode)),
	length(unique(rcc$patient_id))
);

counts.rcc <- filter(rcc, Variant_Classification %in% coding.vclasses) %>%
	group_by(Hugo_Symbol) %>%
	summarize(n = length(unique(patient_id)));

counts.msk.prim <- filter(msk.prim, Variant_Classification %in% coding.vclasses) %>%
	group_by(Hugo_Symbol) %>%
	summarize(n = length(unique(Tumor_Sample_Barcode)));

counts <- inner_join(counts.msk.prim, counts.rcc, by="Hugo_Symbol");

counts %>% arrange(-n.x)
counts %>% arrange(-n.y)

# first column of counts: reference
comp_test <- function(gene, counts, ns, alternative) {
	idx <- counts$Hugo_Symbol %in% gene;
	counts.sel <- colSums(counts[idx, -1, drop=FALSE]);
	ct <- matrix(
		c(
			#colSums(counts[!idx, -1, drop=FALSE]),
			ns - counts.sel,
			counts.sel
		),
		nrow=2
	);
	fisher.test(ct, alternative=alternative)
}

genes <- counts$Hugo_Symbol;
hs <- lapply(genes, function(g) comp_test(g, counts, ns, alternative="two.sided"));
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

