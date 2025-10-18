library(io)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggsci)

pheno <- qread("../../annot/rcc-wes_sample-info_stage0.tsv");

out.fn <- filename("rcc-cna");
pdf.fn <- insert(out.fn, ext="pdf");

# MACNI summary table
x <- qread("../macni/rcc-cna_macni_params.tsv");

d <- left_join(x, pheno, by="sample_id") |>
	mutate(
		prior = factor(
			ifelse(ediv_wt == 0, "without prior", "with prior"),
			levels = c("without prior", "with prior")
		),
		sample_type = sub(" ", "_", sample_type)
	);

ploidy <- pivot_wider(d,
	id_cols=c("patient_id", "prior"), names_from = "sample_type", values_from="ploidy"
);

cors <-c(
	"without prior" = 
		with(filter(ploidy, prior == "without prior"), cor(primary, brain_met, use="complete.obs")),
	"with prior" =
		with(filter(ploidy, prior == "with prior"), cor(primary, brain_met, use="complete.obs"))
);
cor.labs <- sprintf("r = %s", format(cors, digits=2));
names(cor.labs) <- names(cors);

cors.p <-c(
	"without prior" = 
		with(filter(ploidy, prior == "without prior"), cor.test(primary, brain_met, use="complete.obs")$p.value),
	"with prior" =
		with(filter(ploidy, prior == "with prior"), cor.test(primary, brain_met, use="complete.obs")$p.value)
);



cols <- pal_npg()(2);

ploidy.plot <- mutate(ploidy,
	prior = factor(prior, labels=sprintf("%s (%s)", levels(prior), cor.labs))
);
names(cols) <- rev(levels(ploidy.plot$prior));

qdraw(
	ggplot(ploidy.plot, aes(primary, brain_met, colour=prior)) +
		geom_abline(slope=1, linetype=2, col="grey60") +
		geom_point(alpha=0.6) +
		scale_colour_manual(values=cols) +
		theme_classic() +
		facet_wrap(vars(prior)) +
		coord_fixed() +
		theme(
			strip.background = element_blank(),
			legend.position = "none"
		) +
		scale_x_continuous(breaks=seq(2, 16, 2)) +
		scale_y_continuous(breaks=seq(2, 16, 2)) +
		xlab("estimated ploidy for primary tumour") +
		ylab("estimated ploidy for brain met")
	,	
	width = 4, height = 4,
	file = insert(pdf.fn, c("point", "ploidy", "matched"))
)

d.plot <- filter(d, sample_type %in% c("primary", "brain_met"));

names(cols) <- rev(levels(d$prior));
ggplot(d.plot, aes(x=ploidy, fill=prior)) +
	geom_histogram() +
	facet_grid(sample_type ~ prior) +
	theme_classic() +
	scale_fill_manual(values=cols) +
	theme(
		strip.background = element_blank(),
		legend.position = "none"
	) +
	scale_x_continuous(breaks=seq(2, 16, 2))

