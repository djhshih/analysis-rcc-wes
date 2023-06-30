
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

compare_props <- function(d, event.names, ref) {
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

	est.d <- do.call(rbind,
		lapply(res, function(r) data.frame(r$estimate, event = r$event))
	);
	rownames(est.d) <- NULL;
	est.d$event <- factor(est.d$event, event.names);

	# augment sig.d with position information
	sig.d2 <- left_join(sig.d,
			select(est.d, query=group, upper_query=upper, event), by=c("event", "query")
		) %>% left_join(
			select(est.d, ref=group, upper_ref=upper, event), by=c("event", "ref")
		);
	sig.d2$query <- factor(sig.d2$query, levels(est.d$group));
	sig.d2$ref <- factor(sig.d2$ref, levels(est.d$group));

	list(
		sig = sig.d2,
		est = est.d
	)
}

rename_event <- function(event) {
	new.names <- unlist(lapply(
		strsplit(as.character(unique(event)), "_"),
		function(ss) {
			paste(ss[2], ss[1])
		}
	));
	factor(event, levels=as.character(unique(event)), labels=new.names)
}

plot_props <- function(res, ylim=c(0, 1), bracket.y.step=0.1, tick.y.step=0.2) {
	ggplot(res$est, aes(x=group, y=estimate)) +
		theme_classic() +
		facet_wrap(~ rename_event(event), nrow=1) +
		geom_col(aes(fill=group)) +
		ggpubr::geom_bracket(
			aes(
				xmin = query, xmax = ref,
				y.position = pmax(upper_query, upper_ref) + bracket.y.step * (as.integer(query) - 1),
				label = sprintf("%s", format(q, digits=2)),
			),
			bracket.nudge.y = 0.5 * bracket.y.step,
			label.size = 3,
			data = res$sig
		) +
		geom_errorbar(
			aes(ymin=lower, ymax=upper),
			data = res$est,
			width = 0.3
		) +
		ylab("weight-adjusted proportion") +
		xlab("") +
		scale_y_continuous(limits=ylim, breaks=seq(0, 1, by=tick.y.step)) +
		scale_fill_manual(values=group.cols) +
		theme(
			strip.background = element_blank(),
			axis.text.x = element_blank(), axis.ticks.x = element_blank(),
			#axis.text.x = element_text(angle=45, hjust=1),
			legend.position = "bottom"
		)
}
