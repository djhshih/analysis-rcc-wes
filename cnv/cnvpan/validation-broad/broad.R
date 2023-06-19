# Analyze the CNA frequency of chromosomes

library(io)
library(ggplot2)
library(tidyverse)

pheno.m <- qread("../msk/msk-all-2021_cem_weights.tsv");
cna <- qread("../msk-all-2021_cna.mtx");

events <- qread("../group/rcc-wes_cna_diff_nc.csv");
events.sig <- events[which(events$q < 0.05), ];

out.fn <- filename("broad-cna-freq", tag=c("msk-all"));
pdf.fn <- insert(out.fn, ext="pdf");
tsv.fn <- insert(out.fn, ext="tsv");

cna.m <- cna[, match(pheno.m$sample_id, colnames(cna))];

table(cna["8p", ], cna["8q", ], useNA="always")

events.mat <- mapply(
	function(region, event) {
		as.integer(cna.m[region, ] == ifelse(event == "loss", -1, 1))
	},
	events.sig$region, events.sig$event
);
event.names <- paste0(events.sig$event, "_", events.sig$region);
names(event.names) <- event.names;
colnames(events.mat) <- event.names;

d <- data.frame(
	group = factor(pheno.m$group, levels=c("prim", "bmet"), labels=c("primary", "brain met")),
	cancer_type = pheno.m$cancer_type,
	weight = pheno.m$weight,
	weight_norm = pheno.m$weight_norm,
	events.mat
);
qwrite(d, insert(tsv.fn, "data"));

# TODO iterate for all selected alterations

prop_test <- function(d, event) {
	d$cna <- d[[event]];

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

	list(
		event = event,
		p.value = p.value,
		estimate = est.d
	)
}

res <- lapply(event.names, function(event) prop_test(d, event));

sig.d <- do.call(rbind, lapply(res, function(r)
	data.frame(event = r$event, p = r$p.value)
));

sig.d$q <- p.adjust(sig.d$p, method="BH");

qwrite(sig.d, insert(tsv.fn, "p-values"));

est.d <- do.call(rbind,
	lapply(res, function(r) data.frame(r$estimate, event = r$event))
);
rownames(est.d) <- NULL;

qwrite(est.d, insert(tsv.fn, "estimates"));

qdraw(
	ggplot(est.d, aes(x=group, y=estimate)) +
		theme_classic() +
		facet_wrap(~ event, nrow=1) +
		geom_col() +
		geom_text(
			aes(
				x = -Inf, y = Inf,
				label = sprintf("q = %s", format(q, digits=2))
			),
			hjust = -0.2,
			vjust = 2,
			data = sig.d
		) +
		geom_errorbar(
			aes(ymin=lower, ymax=upper),
			data = est.d,
			width=0.3
		) +
		ylab("weight-adjusted proportion") +
		xlab("") +
		scale_y_continuous(limits=c(0, 1.2), breaks=seq(0, 1, by=0.2)) +
		theme(
			strip.background = element_blank(),
			axis.text.x = element_text(angle=45, hjust=1)
		)
	,
	width = 8, height = 3,
	file = insert(pdf.fn, "bars"))
)

