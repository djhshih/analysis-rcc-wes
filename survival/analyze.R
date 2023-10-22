library(io)
library(dplyr)
library(survival)
library(survminer)
library(ggsci)

out.fn <- filename("msk-all", tag=c("surv", "cna"));
pdf.fn <- insert(out.fn, ext="pdf")

pheno <- qread("../cbioportal/msk_all_2021/data_clinical_patient.tsv");
annot <- qread("../cbioportal/msk_all_2021/data_clinical_sample.tsv");
cna <- qread("../cnv/cnvpan/msk-all-2021_cna.mtx");

# events to test
events.d <- qread("../cnv/cnvpan/group/rcc-wes_cna_diff_nc.csv");
events.d.f <- filter(events.d, events.d$q < 0.05);
regions <- events.d.f$region;
events <- events.d.f$event;

annot.bm <- filter(annot,
	sample_type == "Metastasis", metastatic_site == "CNS",
	sample_id %in% colnames(cna)
);

samples <- annot.bm$sample_id;
patients <- annot.bm$patient_id;

cna.bm <- cna[regions, samples];
pheno.bm <- pheno[match(patients, pheno$patient_id), ];

pheno.bm$status <- ifelse(
	grepl("DECEASED", pheno.bm$os_status), 1,
		ifelse(grepl("LIVING", pheno.bm$os_status), 0, NA)
);

table(pheno.bm$status, pheno.bm$os_status)

stopifnot(colnames(cna.bm) == annot.bm$sample_id)
stopifnot(patients == pheno.bm$patient_id)

cna_survival_test <- function(region, event) {
	cna.f <- cna.bm[region, ];
	if (event == "loss") {
		cna.group <- as.integer(cna.f < 0);
	} else if (event == "gain") {
		cna.group <- as.integer(cna.f < 0);
	}
	
	d <- data.frame(
		time = pheno.bm$os_months,
		status = pheno.bm$status,
		group = cna.group
	);

	fit <- survfit(Surv(time, status) ~ group, data = d);
	surv <- with(d, Surv(time, status) ~ group);
	log.rank.h <- survdiff(surv);
	fit.cox <- coxph(surv);

	list(
		data = d,
		fit = fit,
		p = log.rank.h$pvalue,
		hr = exp(coef(fit.cox))
	)
}

res <- mapply(
	cna_survival_test,	
	events.d.f$region, events.d.f$event,
	SIMPLIFY = FALSE
);

res.d <- data.frame(
	region = events.d.f$region,
	event = events.d.f$event,
	hr = unlist(lapply(res, function(r) r$hr)),
	p = unlist(lapply(res, function(r) r$p))
);
rownames(res.d) <- NULL;
res.d$q <- p.adjust(res.d$p, "BH");

res.d

region <- "4q"
event <- "loss"

g <- ggsurvplot(res[[region]]$fit, data=res[[region]]$data,
	risk.table=TRUE,
	palette = "jco",
	title = "MSK brain met",
	legend.labs = c("balanced", paste(region, event))
);

qdraw({print(g)},
	width = 5, height = 6,
	file = insert(pdf.fn, tag=c(region, event))
);

qwrite(res, insert(out.fn, ext="rds"));
qwrite(res.d, insert(out.fn, ext="tsv"));

