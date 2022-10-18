library(io)
library(dplyr)
library(ggplot2)
library(ggsci)

pheno <- qread("../../annot/rcc-wes_sample-info_stage0.tsv");

fobp.d <- qread("fobp.rds");
fob.fdr.d <- qread("fob_fdr.rds");

options(plot.device = NULL);

d <- left_join(fobp.d, select(pheno, sample_id, center, specimen_material, sample_type), by="sample_id");

fob.fdr.d <- left_join(fob.fdr.d, select(pheno, sample_id, center, specimen_material, sample_type), by="sample_id");

if (FALSE) {

ggplot(d, aes(x=log(fobp), fill=specimen_material)) +
	theme_classic() + scale_fill_npg() +
	facet_wrap(~ center, ncol=1) +
	geom_density(alpha=0.3, bw=0.1)

ggplot(d, aes(x=log(fobq), fill=specimen_material)) +
	theme_classic() + scale_fill_npg() +
	facet_wrap(~ center, ncol=1) +
	geom_density(alpha=0.3, bw=0.1)

ggplot(d, aes(x=log(fobp), y=log(fobq), colour=specimen_material)) +
	theme_classic() + scale_colour_npg() +
	facet_wrap(~ center, ncol=1) +
	geom_point(alpha=0.3, bw=0.1)

ggplot(d, aes(x=sample_id, y=log(fobp), colour=specimen_material)) +
	theme_classic() + scale_colour_npg() +
	geom_jitter(, alpha=0.1) +
	theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))

}

qdraw(
	ggplot(d, aes(x=sample_id)) +
		theme_classic() + scale_colour_npg() +
		geom_jitter(aes(y=log(fobq), colour=specimen_material), alpha=0.05) +
		geom_errorbar(aes(x=sample_id, ymin=log(fdr), ymax=log(fdr)), data=fob.fdr.d) +
		geom_errorbar(aes(x=sample_id, ymin=log(fdr2), ymax=log(fdr2)), colour="blue", data=fob.fdr.d) +
		theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))
	,
	width = 15,
	file = "mobsnvf-q_jitter.pdf"
)

qdraw(
	ggplot(fob.fdr.d, aes(x=specimen_material, y=n_pass, colour=sample_type)) +
		theme_classic() +
		geom_point() + scale_y_log10() 
	,
	file = "n-muts_mobsnvf_fdr.pdf"
);

qdraw(
	ggplot(fob.fdr.d, aes(x=specimen_material, y=n_pass2, colour=sample_type)) +
		theme_classic() +
		geom_point() + scale_y_log10() 
	,
	file = "n-muts_mobsnvf_fdr2.pdf"
);

wilcox.test(n_pass ~ specimen_material, data=fob.fdr.d, paired=FALSE);
wilcox.test(n_pass2 ~ specimen_material, data=fob.fdr.d, paired=FALSE);

