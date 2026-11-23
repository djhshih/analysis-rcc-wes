library(io)
library(ggplot2)
library(dplyr)
#library(danitizer)

rcc.pheno <- qread("../annot/rcc-wes_sample-info_stage2.tsv");

rcc.cn.stats <- qread("../cnv/ascat-unmatched/rcc-wes_ascat-unmatched_stats.tsv");

rcc.calls <- qread("../cnv/cnvpan/rcc-wes_cna.mtx");

count_arm_cnas <- function(calls) {
	# keep only arm-specific events
	arms <- grepl("p|q", rownames(calls));
	calls <- calls[arms, ];
	data.frame(
		sample_id = colnames(calls),
		broad_cna_counts = colSums(calls > 0),
		row.names = NULL
	);
}

rcc.call.counts <- count_arm_cnas(rcc.calls);

rcc.stats <- left_join(rcc.cn.stats, rcc.call.counts) |>
	left_join(rcc.pheno);

rcc.stats.f <- filter(rcc.stats, cn_qc == "pass");

dim(rcc.stats.f)

ggplot(rcc.stats.f, aes(x=purity, y=broad_cna_counts)) +
	theme_classic() +
	geom_point() +
	geom_smooth(method="lm")

ggplot(rcc.stats.f, aes(x=ploidy, y=broad_cna_counts)) +
	theme_classic() +
	geom_point() +
	geom_smooth(method="lm")

# ---

# MSK impact

msk.pheno <- qread("../cbioportal/msk_all_2021/data_clinical_sample.tsv");

table(msk.pheno$cancer_type)

msk.cn.stats <- data.frame(
	sample_id = msk.pheno$sample_id,
	purity = as.numeric(msk.pheno$tumor_purity) / 100
);

msk.calls <- qread("../cnv/cnvpan/msk-all-2021_cna.mtx");

msk.call.counts <- count_arm_cnas(msk.calls);

msk.stats <- left_join(msk.cn.stats, msk.call.counts) |>
	filter(!is.na(broad_cna_counts));

ggplot(msk.stats, aes(x=purity, y=broad_cna_counts)) +
	theme_classic() +
	geom_point() +
	geom_smooth(method="lm")

# ---

# cBioportal's annotation data does not have purity
tcga.pheno <- qread("../cbioportal/kirc_tcga_pan_can_atlas_2018/data_clinical_sample.txt", type="tsv");
colnames(tcga.pheno) <- tolower(colnames(tcga.pheno));

tcga.purity <- qread("/data/pancan/rds/purity-ploidy_pancan.tsv");
tcga.purity$sample_id <- sub("(TCGA-..-....-..).*", "\\1", tcga.purity$sample);

idx <- match(tcga.pheno$sample_id, tcga.purity$sample_id);

tcga.cn.stats <- data.frame(
	sample_id = tcga.pheno$sample_id,
	purity = tcga.purity$purity[idx]
);

# ---

rcc.stats.f <- left_join(rcc.cn.stats, rcc.call.counts) |>
	left_join(rcc.pheno) |>
	filter(sample_type == "brain met");

msk.pheno.f <- filter(msk.pheno,
	cancer_type == "Renal Cell Carcinoma",
	metastatic_site != "Brain"
);

msk.stats.f <- data.frame(
	sample_id = msk.pheno.f$sample_id,
	purity = as.numeric(msk.pheno.f$tumor_purity) / 100
);

d <- rbind(
	data.frame(
		dataset = "TCGA-KIRC",
		select(tcga.cn.stats, sample_id, purity)
	),
	data.frame(
		dataset = "MSK-RCC-EM",
		select(msk.stats.f, sample_id, purity)
	),
	data.frame(
		dataset = "RCC-BM",
		select(rcc.stats.f, sample_id, purity)
	)
);
d$dataset <- factor(d$dataset, levels=unique(d$dataset));

kruskal.test(purity ~ dataset, data = d)

qdraw(
	ggplot(d, aes(x=dataset, y=purity)) +
		theme_classic() +
		geom_boxplot() +
		xlab("")
	,
	width = 4, height = 4,
	file = "rcc-wes_discovery-cohorts_purity.pdf"
);

