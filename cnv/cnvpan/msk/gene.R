# Analyze the CNA frequency of specific genes

library(io)
library(ggplot2)
library(tidyverse)


pheno.m <- qread("msk-all-2021_cem_weights.tsv");
cna <- qread("../../../cbioportal/msk_all_2021/data_cna_gene.mtx");

out.fn <- filename("cna-freq", tag=c("msk-all"));
pdf.fn <- insert(out.fn, ext="pdf");
tsv.fn <- insert(out.fn, ext="tsv");

cna.m <- cna[, match(pheno.m$sample_id, colnames(cna))];

cna.gene <- cna.m[gene, ];
table(cna.gene, useNA="always")

table(cna["CDKN2A", ], cna["CDKN2B", ], useNA="always")
table(cna["CDKN2A", ], cna["MTAP", ], useNA="always")

d <- data.frame(
	group = factor(pheno.m$group, levels=c("prim", "bmet"), labels=c("primary", "brain met")),
	cancer_type = pheno.m$cancer_type,
	del_cdkn2a = as.integer(cna.m["CDKN2A", ] == -2),
	del_cdkn2b = as.integer(cna.m["CDKN2B", ] == -2),
	amp_mdm2 = as.integer(cna.m["MDM2", ] == 2),
	amp_myc = as.integer(cna.m["MYC", ] == 2),
	weight = pheno.m$weight,
	weight_norm = pheno.m$weight_norm
);
qwrite(d, insert(tsv.fn, "data"));

gene <- "CDKN2A"
d$cna <- d$del_cdkn2a;

#gene <- "CDKN2B"
#d$cna <- d$del_cdkn2b;

#gene <- "MDM2"
#d$cna <- d$amp_mdm2;

#gene <- "MYC"
#d$cna <- d$amp_myc;

table(d$cna)

fit <- glm(cna ~ group, data=d, weights=weight, family="binomial");
summary(fit)
p.value <- summary(fit)$coef[2, 4]; 

fit0 <- glm(cna ~ group - 1, data=d, weights=weight, family="binomial");
summary(fit0)
alpha <- 0.2;
coefs <- summary(fit0)$coef;
estimates <- exp(coefs[, 1]);
z <- qnorm(1 - alpha/2);
estimates.lower <- exp(coefs[, 1] - z * coefs[, 2]);
estimates.upper <- exp(coefs[, 1] + z * coefs[, 2]);

est.d <- data.frame(
	group = factor(levels(d$group), levels=c("primary", "brain met")),
	estimate = estimates,
	lower = estimates.lower,
	upper = estimates.upper,
	row.names = NULL
);
qwrite(est.d, insert(tsv.fn, c(gene, "estimates")));


qdraw(
	ggplot(d, aes(x=cancer_type)) +
		theme_classic() +
		facet_grid(. ~ group, scales="free_x") +
		geom_bar() + coord_flip() +
		ylab("frequency") +
		xlab("") +
		theme(strip.background = element_blank())
	,
	width = 5, height = 3,
	file = insert(pdf.fn, c("cancer-type", "before-matching"))
)

freq.ct <- group_by(d, group, cancer_type) %>%
	summarize(weight = sum(weight_norm));

qdraw(
	ggplot(freq.ct, aes(x=cancer_type, y=weight)) +
		theme_classic() +
		facet_grid(. ~ group, scales="free_x") +
		geom_col() + coord_flip() +
		ylab("weight-adjusted frequency") +
		xlab("") +
		theme(strip.background = element_blank())
	,
	width = 5, height = 3,
	file = insert(pdf.fn, c("cancer-type", "after-matching"))
)

qdraw(
	ggplot(est.d, aes(x=group, y=estimate, ymin=lower, ymax=upper)) +
		theme_classic() +
		geom_col() +
		geom_errorbar(width=0.3) +
		ylab("weight-adjusted proportion") +
		xlab("") +
		labs(title = gene, subtitle = sprintf("p = %s", format(p.value, digits=2)))
	,
	width = 2, height = 4,
	file = insert(pdf.fn, c(gene, "bar"))
)

