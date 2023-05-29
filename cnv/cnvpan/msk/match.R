library(MatchIt)
library(io)
library(tidyverse)

pheno0 <- qread("../../../cbioportal/msk_all_2021/data_clinical_sample.tsv")
in.fn <- as.filename("msk-all-2021_hg38.seg");
out.fn <- filename(in.fn, date=NA);
out.fn$tag <- NULL;

seg <- qread(in.fn);

pheno <- pheno0;

# ---

# match case and control using coarsened exact matching

pheno$group <- NA;
idx.case <- with(pheno, SAMPLE_TYPE == "Metastasis" & METASTATIC_SITE == "Brain");
pheno$group[idx.case] <- "bmet";
idx.control <- with(pheno, SAMPLE_TYPE == "Primary");
pheno$group[idx.control] <- "prim";

pheno <- pheno[!is.na(pheno$group) & !is.na(pheno$CANCER_TYPE), ];

pheno$group <- factor(pheno$group, levels=c("prim", "bmet"));

cancer.type.counts <- table(pheno$CANCER_TYPE);
rare.cancer.types <- names(cancer.type.counts)[cancer.type.counts < 100];
pheno$CANCER_TYPE2 <- as.character(pheno$CANCER_TYPE);
pheno$CANCER_TYPE2[pheno$CANCER_TYPE2 %in% rare.cancer.types] <- "Other";

pheno$CANCER_TYPE2 <- factor(pheno$CANCER_TYPE2);

with(pheno, table(group, CANCER_TYPE))
with(pheno, table(group, CANCER_TYPE2))
with(pheno, table(group, PRIMARY_SITE))

mi0 <- matchit(group ~ CANCER_TYPE2, data=pheno, method=NULL);
summary(mi0)

mi <- matchit(group ~ CANCER_TYPE2, data=pheno, method="cem");
summary(mi)

summary(mi$weights)

pheno[which.max(mi$weight), ]

pheno$weight <- mi$weights;
pheno$weight_norm <- NA;
idx <- pheno$group == "prim";
pheno$weight_norm[idx] <- pheno$weight[idx] / sum(pheno$weight[idx], na.rm=TRUE);
idx <- pheno$group == "bmet";
pheno$weight_norm[idx] <- pheno$weight[idx] / sum(pheno$weight[idx], na.rm=TRUE);

pheno.w <- select(pheno, sample_id = SAMPLE_ID, cancer_type = CANCER_TYPE2, group, weight, weight_norm) %>%
	filter(weight > 0);

summary(pheno.w$weight)

qwrite(pheno.w, insert(insert(out.fn, ext="tsv", replace=TRUE), tag=c("cem", "weights")));

mean(pheno$weight > 0)

pheno.case <- pheno[pheno$group == "bmet" & pheno$weight > 0, ];
pheno.control <- pheno[pheno$group == "prim" & pheno$weight > 0, ];

stopifnot(sum(pheno.case$weight_norm) == 1)
stopifnot(sum(pheno.control$weight_norm) == 1)

# apply matching weights
seg.m <- seg;
seg.m$seg.mean <- seg.m$seg.mean * pheno$weight[match(seg.m$sample, pheno$SAMPLE_ID)];

seg.case <- seg.m[seg.m$sample %in% pheno.case$SAMPLE_ID, ];
seg.control <- seg.m[seg.m$sample %in% pheno.control$SAMPLE_ID, ];

qwrite(seg.case, insert(out.fn, c("cem", "bmet")));
qwrite(seg.control, insert(out.fn, c("cem", "prim")));

summary(seg$seg.mean)
summary(seg.case$seg.mean)
summary(seg.control$seg.mean)

