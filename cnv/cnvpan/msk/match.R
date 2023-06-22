library(MatchIt)
library(io)
library(tidyverse)

pt0 <- qread("../../../cbioportal/msk_all_2021/data_clinical_patient.tsv");
pheno0 <- qread("../../../cbioportal/msk_all_2021/data_clinical_sample.tsv");
samples.discovery <- qread("./msk-all-2021_samples_discovery.vtr");

in.fn <- as.filename("msk-all-2021_hg38.seg");
out.fn <- filename(in.fn, date=NA);
out.fn$tag <- NULL;

seg <- qread(in.fn);

# remove discovery samples

pheno <- filter(pheno0, ! sample_id %in% samples.discovery);

# add patient sex
pheno$sex <- factor(pt0$sex[match(pheno$patient_id, pt0$patient_id)]);

# remove rare cancer types
cancer.type.counts <- table(pheno$cancer_type);
rare.cancer.types <- names(cancer.type.counts)[cancer.type.counts < 100];
pheno$cancer_type2 <- as.character(pheno$cancer_type);
pheno$cancer_type2[pheno$cancer_type2 %in% rare.cancer.types] <- "Other";
pheno$cancer_type2[pheno$cancer_type2 == "Cancer of Unknown Primary"] <- "Other";
pheno$cancer_type2 <- factor(pheno$cancer_type2);

# ---

# match case and control using coarsened exact matching

pheno$group <- NA;
idx.case <- pheno$sample_type == "Metastasis" & pheno$metastatic_site == "CNS";
pheno$group[idx.case] <- "bmet";
idx.control <- pheno$sample_type == "Primary";
pheno$group[idx.control] <- "prim";
pheno$group <- factor(pheno$group, levels=c("prim", "bmet"));
table(pheno$group)

pheno$group2 <- NA;
idx.case <- pheno$sample_type == "Metastasis" & pheno$metastatic_site == "CNS";
pheno$group2[idx.case] <- "bmet";
idx.control <- pheno$sample_type == "Metastasis" &
	! pheno$metastatic_site %in% c("CNS", "Not available");
pheno$group2[idx.control] <- "emet";
pheno$group2 <- factor(pheno$group2, levels=c("emet", "bmet"));
table(pheno$group2)

with(pheno, table(group, cancer_type))
with(pheno, table(group, primary_site))

with(pheno, table(group, cancer_type2))

with(pheno, table(group2, cancer_type2))

pheno.f1 <- pheno[!is.na(pheno$group) & !is.na(pheno$cancer_type) & !is.na(pheno$sex), ];

mi1 <- matchit(group ~ cancer_type2 + sex, data=pheno.f1, method="cem");
summary(mi1)
# control (n = 15669)
# case    (n = 477)

summary(mi1$weights)
summary(mi1$weights[which(pheno.f1$group == "bmet")])

pheno.f1[which.max(mi1$weight), ]


pheno.f2 <- pheno[!is.na(pheno$group2) & !is.na(pheno$cancer_type) & !is.na(pheno$sex), ];

mi2 <- matchit(group2 ~ cancer_type2 + sex, data=pheno.f2, method="cem");
summary(mi2)
# control (n = 10189)
# case    (n = 477)

summary(mi2$weights)
summary(mi2$weights[which(pheno.f2$group2 == "bmet")])

weights1.d <- data.frame(
	sample_id = pheno.f1$sample_id,
	cancer_type = pheno.f1$cancer_type2,
	group = pheno.f1$group,
	weight = mi1$weights
) %>% filter(weight > 0);

weights2.d <- data.frame(
	sample_id = pheno.f2$sample_id,
	cancer_type = pheno.f2$cancer_type2,
	group = pheno.f2$group2,
	weight = mi2$weights
) %>% filter(weight > 0);

weights.d <- rbind(weights1.d, filter(weights2.d, ! sample_id %in% weights1.d$sample_id));
sum(duplicated(weights.d$sample_id))
table(weights.d$group)

weights.d$weight_norm <- NA;
for (g in unique(weights.d$group)) {
	idx <- weights.d$group == g;
	weights.d$weight_norm[idx] <- weights.d$weight[idx] / sum(weights.d$weight[idx], na.rm=TRUE);
}

qwrite(weights.d, insert(insert(out.fn, ext="tsv", replace=TRUE), tag=c("cem", "weights")));

# ---

pheno <- left_join(pheno, select(weights.d, sample_id, weight, weight_norm), by="sample_id");

pheno.case <- filter(pheno, group == "bmet", !is.na(pheno$group), !is.na(pheno$weight));
pheno.control <- filter(pheno, group == "prim", !is.na(pheno$group), !is.na(pheno$weight));
pheno.control2 <- filter(pheno, group2 == "emet", !is.na(pheno$group2), !is.na(pheno$weight));

dim(pheno.case)
dim(pheno.control)
dim(pheno.control2)

stopifnot(abs(sum(pheno.case$weight_norm) - 1) < 1e-9)
stopifnot(abs(sum(pheno.control$weight_norm) - 1) < 1e-9)
stopifnot(abs(sum(pheno.control2$weight_norm) - 1) < 1e-9)

# apply matching weights
seg.m <- seg;
seg.m$seg.mean <- seg.m$seg.mean * pheno$weight[match(seg.m$sample, pheno$sample_id)];

seg.case <- seg.m[seg.m$sample %in% pheno.case$sample_id, ];
seg.control <- seg.m[seg.m$sample %in% pheno.control$sample_id, ];
seg.control2 <- seg.m[seg.m$sample %in% pheno.control2$sample_id, ];

qwrite(seg.case, insert(out.fn, c("cem", "bmet")));
qwrite(seg.control, insert(out.fn, c("cem", "prim")));
qwrite(seg.control2, insert(out.fn, c("cem", "emet")));

summary(seg$seg.mean)
summary(seg.case$seg.mean)
summary(seg.control$seg.mean)

