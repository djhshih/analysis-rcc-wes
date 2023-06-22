# Analyze the CNA frequency of chromosomes

library(io)
library(ggplot2)
library(tidyverse)
library(ggpubr)

source("../../../R/config.R");

pheno.m <- qread("../msk/msk-all-2021_cem_weights.tsv");
cna <- qread("../msk-all-2021_cna.mtx");

events <- qread("../group/rcc-wes_cna_diff_nc.csv");

event.control <- 6;

events.sig <- events[c(event.control, which(events$q < 0.05)), ];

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
	group = factor(pheno.m$group, levels=c("prim", "emet", "bmet"), labels=c("primary", "extracranial met", "brain met")),
	cancer_type = pheno.m$cancer_type,
	weight = pheno.m$weight,
	weight_norm = pheno.m$weight_norm,
	events.mat
);
qwrite(d, insert(tsv.fn, "data"));


logistic <- function(x) {
	1 / (1 + exp(-x))
}

prop_test <- function(d, event.name, ref=NULL, alpha=0.2) {
	event <- d[[event.name]];

	if (!is.null(ref)) {
		group <- relevel(d$group, ref);
	} else {
		group <- d$group;
	}

	fit <- glm(event ~ group, weights=d$weight, family="binomial");
	summary(fit)
	p.values <- summary(fit)$coef[-1, 4]; 

	fit0 <- glm(event ~ group - 1, weights=d$weight, family="binomial");
	summary(fit0)
	coefs <- summary(fit0)$coef;
	estimates <- logistic(coefs[, 1]);
	z <- qnorm(1 - alpha/2);
	estimates.lower <- pmax(0, logistic(coefs[, 1] - z * coefs[, 2]));
	estimates.upper <- pmin(1, logistic(coefs[, 1] + z * coefs[, 2]));

	est.d <- data.frame(
		group = factor(levels(group), levels=levels(d$group)),
		estimate = estimates,
		lower = estimates.lower,
		upper = estimates.upper,
		row.names = NULL
	);
	est.d <- est.d[order(est.d$group), ];

	list(
		event = event.name,
		p.value = p.values,
		estimate = est.d,
		query = levels(group)[-1],
		ref = ref
	)
}

ref <- "brain met";

res <- lapply(event.names, function(event) prop_test(d, event, ref=ref));

sig.d <- do.call(rbind, lapply(res, function(r)
	data.frame(
		event = r$event,
		query = r$query,
		ref = r$ref,
		p = r$p.value
	)
));
rownames(sig.d) <- NULL;
sig.d$q <- p.adjust(sig.d$p, method="BH");

qwrite(sig.d, insert(tsv.fn, "p-values"));

est.d <- do.call(rbind,
	lapply(res, function(r) data.frame(r$estimate, event = r$event))
);
rownames(est.d) <- NULL;
est.d$event <- factor(est.d$event, event.names);

qwrite(est.d, insert(tsv.fn, "estimates"));

# augment sig.d with position information
sig.d2 <- left_join(sig.d,
		select(est.d, query=group, upper_query=upper, event), by=c("event", "query")
	) %>% left_join(
		select(est.d, ref=group, upper_ref=upper, event), by=c("event", "ref")
	);
sig.d2$query <- factor(sig.d2$query, levels(est.d$group));
sig.d2$ref <- factor(sig.d2$ref, levels(est.d$group));

rename_event <- function(event) {
	new.names <- unlist(lapply(
		strsplit(as.character(unique(event)), "_"),
		function(ss) {
			paste(ss[2], ss[1])
		}
	));
	factor(event, levels=as.character(unique(event)), labels=new.names)
}

qdraw(
	ggplot(est.d, aes(x=group, y=estimate)) +
		theme_classic() +
		facet_wrap(~ rename_event(event), nrow=1) +
		geom_col(aes(fill=group)) +
		geom_bracket(
			aes(
				xmin = query, xmax = ref,
				y.position = pmax(upper_query, upper_ref) + 0.1 * (as.integer(query) - 1),
				label = sprintf("%s", format(q, digits=2)),
			),
			bracket.nudge.y = 0.05,
			label.size = 3,
			data = sig.d2
		) +
		geom_errorbar(
			aes(ymin=lower, ymax=upper),
			data = est.d,
			width = 0.3
		) +
		ylab("weight-adjusted proportion") +
		xlab("") +
		scale_y_continuous(limits=c(0, 0.7), breaks=seq(0, 1, by=0.2)) +
		scale_fill_manual(values=group.cols) +
		theme(
			strip.background = element_blank(),
			axis.text.x = element_blank(), axis.ticks.x = element_blank(),
			#axis.text.x = element_text(angle=45, hjust=1),
			legend.position = "bottom"
		)
	,
	width = 8, height = 3,
	file = insert(pdf.fn, "bars")
)

