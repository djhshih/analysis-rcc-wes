# Analyze the CNA frequency of chromosomes

library(io)
library(ggplot2)
library(tidyverse)

pheno.m <- qread("../msk/msk-all-2021_cem_weights.tsv");
#cna <- qread("../msk-all-2021_cna.mtx");

out.fn <- filename("broad-cna-freq", tag=c("msk-all"));
pdf.fn <- insert(out.fn, ext="pdf");
tsv.fn <- insert(out.fn, ext="tsv");

cna.m <- cna[, match(pheno.m$sample_id, colnames(cna))];

table(cna["8p", ], cna["8q", ], useNA="always")

d <- data.frame(
	group = factor(pheno.m$group, levels=c("prim", "bmet"), labels=c("primary", "brain met")),
	cancer_type = pheno.m$cancer_type,
	loss_8p = as.integer(cna.m["8p", ] == -1),
	gain_8q = as.integer(cna.m["8q", ] == 1),
	loss_14q = as.integer(cna.m["14q", ] == -1),
	loss_9p = as.integer(cna.m["9p", ] == -1),
	loss_9q = as.integer(cna.m["9q", ] == -1),
	loss_3p = as.integer(cna.m["3p", ] == -1),
	loss_1p = as.integer(cna.m["1p", ] == -1),
	gain_1p = as.integer(cna.m["1p", ] == 1),
	gain_5p = as.integer(cna.m["5p", ] == 1),
	gain_7p = as.integer(cna.m["7p", ] == 1),
	gain_7q = as.integer(cna.m["7q", ] == 1),
	gain_20q = as.integer(cna.m["20q", ] == 1),
	weight = pheno.m$weight,
	weight_norm = pheno.m$weight_norm
);
qwrite(d, insert(tsv.fn, "data"));

# gene <- "8q-gain"
# d$cna <- d$gain_8q;

# gene <- "8p-loss"
# d$cna <- d$loss_8p;

# gene <- "14q-loss"
# d$cna <- d$loss_14q;

# gene <- "9q-loss"
# d$cna <- d$loss_9q;

gene <- "9q-loss"
d$cna <- d$loss_9q;

gene <- "3p-loss"
d$cna <- d$loss_3p;

gene <- "1p-loss"
d$cna <- d$loss_1p;

gene <- "1p-gain"
d$cna <- d$gain_1p;

gene <- "5p-gain"
d$cna <- d$gain_5p;

gene <- "7p-gain"
d$cna <- d$gain_7p;

gene <- "7q-gain"
d$cna <- d$gain_7q;

gene <- "20q-gain"
d$cna <- d$gain_20q;

# TODO iterate for all selected alterations

with(d, table(cna, group))

fit <- glm(cna ~ group, data=d, weights=weight, family="binomial");
summary(fit)
p.value <- summary(fit)$coef[2, 4]; 

fit0 <- glm(cna ~ group - 1, data=d, weights=weight, family="binomial");
summary(fit0)
alpha <- 0.2;
coefs <- summary(fit0)$coef;
estimates <- exp(coefs[, 1]);
z <- qnorm(1 - alpha/2);
estimates.lower <- pmax(0, exp(coefs[, 1] - z * coefs[, 2]));
estimates.upper <- pmin(1, exp(coefs[, 1] + z * coefs[, 2]));

est.d <- data.frame(
	group = factor(levels(d$group), levels=c("primary", "brain met")),
	estimate = estimates,
	lower = estimates.lower,
	upper = estimates.upper,
	row.names = NULL
);
qwrite(est.d, insert(tsv.fn, c(gene, "estimates")));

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

