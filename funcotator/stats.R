library(io)
library(dplyr)

library(tidyr)
library(ggplot2)

pheno <- qread("../annot/rcc-wes_sample-info_stage1.tsv");

table(pheno$matched)

#mut <- qread("../funcotator/rcc-wes_mut_w-matched-normal.pq");
mut <- qread("../funcotator/rcc-wes_mut.pq");

out.fn <- filename("rcc-wes", tag=c("mut"));

n.samples <- length(unique(mut$Tumor_Sample_Barcode));
print(n.samples)

# Likely passengers: TTN, MUC16, MUC4, PCDHGA2
# Unknown: PCDHGA2, PLEC

# DEAF1 is not detected in TCGA RCC (or MSK-Impact, which is targeted)
# DEAF1 is driven by suspicious indels

mut.f <- filter(mut, ! Variant_Classification %in% c("Silent", "Intron"));

genes.mut.freq <- group_by(mut.f, Hugo_Symbol) %>% 
	summarize(n = length(unique(Tumor_Sample_Barcode))) %>%
	arrange(-n)	

qwrite(genes.mut.freq, insert(out.fn, "gene-mut-freq", ext="tsv"));

target.region.size <- 32971267;


samples.tmb <- group_by(mut.f, Tumor_Sample_Barcode) %>%
	summarize(
		n_snv = sum(Variant_Type == "SNP"),
		n_mnv = sum(Variant_Type %in% c("DNP", "TNP")),
		n_indel = sum(Variant_Type %in% c("INS", "DEL")),
		tmb = n() / target.region.size * 1e6
	) %>% arrange(-tmb) %>%
		left_join(select(pheno, sample_id, matched), by=c("Tumor_Sample_Barcode"="sample_id"));

qwrite(samples.tmb, insert(out.fn, "tmb", ext="tsv"));

qdraw(
	ggplot(samples.tmb, aes(x=matched, y=tmb)) +
		theme_classic() +
		geom_jitter(width=0.3) +
		scale_y_log10()
	,
	width = 3,
	file = insert(out.fn, tag=c("tmb", "matched-vs-unmatched"), ext="pdf")
)

samples.tmb.long <- pivot_longer(samples.tmb, cols=c("n_snv", "n_mnv", "n_indel"));

qdraw(
	ggplot(samples.tmb.long, aes(x=matched, y=value)) +
		theme_classic() +
		facet_wrap(~ name) +
		geom_jitter(width=0.3) +
		scale_y_log10()
	,
	width = 5,
	file = insert(out.fn, tag=c("mut-counts", "matched-vs-unmatched"), ext="pdf")
)


filter(mut.f,
	Tumor_Sample_Barcode == "HCTP_1_BM",
	grepl("^(MSH)|(MLH)|(POL)", Hugo_Symbol)
)

filter(mut.f,
	Tumor_Sample_Barcode == "HCTP_1_KT",
	grepl("^(MSH)|(MLH)|(POL)", Hugo_Symbol)
)

mut.f.outlier <- filter(mut.f,
	Tumor_Sample_Barcode == "HCTP_1_BM",
	Variant_Type %in% c("INS", "DEL")
);

with(mut.f.outlier, hist(t_alt_count / (t_alt_count + t_ref_count), breaks=100));

filter(mut.f, Hugo_Symbol == "DEAF1")


