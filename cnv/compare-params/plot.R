library(io)
library(ggplot2)
library(tidyverse)

out.fn <- filename("rcc-wes", tag="cmp-cn-params");
pdf.fn <- insert(out.fn, ext="pdf");

pheno <- qread("../../annot/rcc-wes_sample-info_stage2.tsv");

d <- qread("rcc-wes_cnv-model_params.tsv");
d <- left_join(d, select(pheno, sample_id, patient_id, sample_type), by="sample_id");

ggplot(d, aes(x=purity, y=purity_ascat)) +
	theme_classic() + coord_fixed() +
	geom_abline(slope=1, colour="grey60") +
	geom_point(alpha=0.3)

ggplot(d, aes(x=ploidy, y=ploidy_ascat)) +
	theme_classic() + coord_fixed() +
	geom_abline(slope=1, colour="grey60") +
	geom_point(alpha=0.3)


qdraw(
	ggplot(d, aes(x=purity, y=purity_hatchet)) +
		theme_bw() + coord_fixed() +
		geom_abline(slope=1, colour="grey60") +
		geom_point(alpha=0.3) +
		xlab("purity, ascat") + ylab("purity, hatchet") +
		theme(
			panel.grid.minor = element_blank()
		) +
		xlim(0, 1) + ylim(0, 1)
	,
	width = 2, height = 2,
	file = insert(pdf.fn, c("purity", "ascat-vs-hatchet"))
)

qdraw(
	ggplot(d, aes(x=ploidy, y=ploidy_hatchet)) +
		theme_bw() + coord_fixed() +
		geom_abline(slope=1, colour="grey60") +
		geom_point(alpha=0.3) +
		xlab("ploidy, ascat") + ylab("ploidy, hatchet") +
		theme(
			panel.grid.minor = element_blank()
		)
	,
	width = 2, height = 2,
	file = insert(pdf.fn, c("ploidy", "ascat-vs-hatchet"))
)

# ---

d.ploidy.tall <- select(d, sample_id, ascat=ploidy_ascat, hatchet=ploidy_hatchet) %>%
	pivot_longer(cols=c("ascat", "hatchet"), names_to="model", values_to="ploidy");

ggplot(d.ploidy.tall, aes(x=ploidy)) +
	theme_classic() +
	facet_wrap(~ model, ncol=1) +
	geom_histogram(bins=15)


d.purity.tall <- select(d, sample_id, ascat=purity_ascat, hatchet=purity_hatchet) %>%
	pivot_longer(cols=c("ascat", "hatchet"), names_to="model", values_to="purity");

ggplot(d.purity.tall, aes(x=purity)) +
	theme_classic() +
	facet_wrap(~ model, ncol=1) +
	geom_histogram(bins=15)

# ---

pheno.f <- filter(pheno, sample_type != "normal", cn_qc == "pass");
pheno.p <- split(pheno.f, pheno.f$patient_id);
ns.samples <- unlist(lapply(pheno.p, nrow));
patients <- names(pheno.p)[ns.samples >= 2];

ploidy.d <- filter(d, patient_id %in% patients) %>%
	mutate(sample_type = factor(sample_type,
		levels=unique(sample_type), labels=gsub(" ", "_", unique(sample_type)))) %>%
	select(patient_id, sample_type, ascat=ploidy, hatchet=ploidy_hatchet) %>%
	pivot_longer(cols=c("ascat", "hatchet"), names_to="model", values_to="ploidy") %>%
	pivot_wider(names_from="sample_type", values_from="ploidy") %>%
	pivot_longer(cols=c("brain_met", "extracranial_met"), names_to="met_site", values_to="met");

filter(ploidy.d, model == "ascat", !is.na(primary) & !is.na(met)) %>% as.data.frame()
filter(ploidy.d, model == "hatchet", !is.na(primary) & !is.na(met)) %>% as.data.frame()

qdraw(
	ggplot(ploidy.d, aes(x=primary, y=met)) +
		theme_bw() + coord_fixed() +
		facet_wrap(~ model, ncol=1) +
		geom_abline(slope=1, colour="grey60") +
		geom_point(alpha=0.3) +
		theme(
			strip.background = element_blank(),
			panel.grid.minor = element_blank()
		) +
		xlab("ploidy, primary tumour") + ylab("ploidy, metatasis")
	,
	width = 2, height = 4,
	file = insert(pdf.fn, c("ploidy", "prim-vs-met"))
)

