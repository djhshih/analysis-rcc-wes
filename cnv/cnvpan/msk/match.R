library(MatchIt)
library(io)
library(tidyverse)

pt0 <- qread("../../../cbioportal/msk_all_2021/data_clinical_patient.tsv");
pheno0 <- qread("../../../cbioportal/msk_all_2021/data_clinical_sample.tsv");
in.fn <- as.filename("msk-all-2021_hg38.seg");
out.fn <- filename(in.fn, date=NA);
out.fn$tag <- NULL;

seg <- qread(in.fn);

pheno <- pheno0;

pheno$sex <- factor(pt0$sex[match(pheno$patient_id, pt0$patient_id)]);

# ---

# match case and control using coarsened exact matching

pheno$group <- NA;
idx.case <- pheno$sample_type == "Metastasis" & pheno$metastatic_site == "CNS";
pheno$group[idx.case] <- "bmet";
idx.control <- pheno$sample_type == "Primary";
pheno$group[idx.control] <- "prim";

pheno <- pheno[!is.na(pheno$group) & !is.na(pheno$cancer_type) & !is.na(pheno$sex), ];

pheno$group <- factor(pheno$group, levels=c("prim", "bmet"));

cancer.type.counts <- table(pheno$cancer_type);
rare.cancer.types <- names(cancer.type.counts)[cancer.type.counts < 100];
pheno$cancer_type2 <- as.character(pheno$cancer_type);
pheno$cancer_type2[pheno$cancer_type2 %in% rare.cancer.types] <- "Other";

pheno$cancer_type2 <- factor(pheno$cancer_type2);

with(pheno, table(group, cancer_type))
with(pheno, table(group, cancer_type2))
with(pheno, table(group, primary_site))

mi0 <- matchit(group ~ cancer_type2 + sex, data=pheno, method=NULL);
summary(mi0)

mi <- matchit(group ~ cancer_type2, data=pheno, method="cem");
summary(mi)

summary(mi$weights)

pheno[which.max(mi$weight), ]

pheno$weight <- mi$weights;
pheno$weight_norm <- NA;
idx <- pheno$group == "prim";
pheno$weight_norm[idx] <- pheno$weight[idx] / sum(pheno$weight[idx], na.rm=TRUE);
idx <- pheno$group == "bmet";
pheno$weight_norm[idx] <- pheno$weight[idx] / sum(pheno$weight[idx], na.rm=TRUE);

pheno.w <- select(pheno, sample_id, cancer_type = cancer_type2, group, weight, weight_norm) %>%
	filter(weight > 0);

summary(pheno.w$weight)

qwrite(pheno.w, insert(insert(out.fn, ext="tsv", replace=TRUE), tag=c("cem", "weights")));

mean(pheno$weight > 0)

pheno.case <- pheno[pheno$group == "bmet" & pheno$weight > 0, ];
pheno.control <- pheno[pheno$group == "prim" & pheno$weight > 0, ];

stopifnot(abs(sum(pheno.case$weight_norm) - 1) < 1e-9)
stopifnot(abs(sum(pheno.control$weight_norm) - 1) < 1e-9)

# apply matching weights
seg.m <- seg;
seg.m$seg.mean <- seg.m$seg.mean * pheno$weight[match(seg.m$sample, pheno$sample_id)];

seg.case <- seg.m[seg.m$sample %in% pheno.case$sample_id, ];
seg.control <- seg.m[seg.m$sample %in% pheno.control$sample_id, ];

qwrite(seg.case, insert(out.fn, c("cem", "bmet")));
qwrite(seg.control, insert(out.fn, c("cem", "prim")));

summary(seg$seg.mean)
summary(seg.case$seg.mean)
summary(seg.control$seg.mean)

