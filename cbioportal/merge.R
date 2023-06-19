library(io)
library(tidyverse)

coalesce_join <- function(
    x, y, by = NULL, suffix = c(".x", ".y"), join = dplyr::full_join, ...
) {
    joined <- join(x, y, by = by, suffix = suffix, ...)
    # names of desired output
    cols <- union(names(x), names(y))
    common_cols <- setdiff(intersect(names(x), names(y)), by)
    if(length(common_cols) > 0) {
      # if there are common columns, we need to coalesce them
      to_coalesce <- names(joined)[!names(joined) %in% cols]
      suffix_used <- suffix[ifelse(endsWith(to_coalesce, suffix[1]), 1, 2)]
      # remove suffixes and deduplicate
      to_coalesce <- unique(substr(
          to_coalesce, 
          1, 
          nchar(to_coalesce) - nchar(suffix_used)
      ))
      
      coalesced <- purrr::map_dfc(to_coalesce, ~dplyr::coalesce(
          joined[[paste0(.x, suffix[1])]], 
          joined[[paste0(.x, suffix[2])]]
      ))
      names(coalesced) <- to_coalesce

      joined <- dplyr::bind_cols(joined, coalesced)[cols]
  }
  return(joined)
}

# ---

out.fn <- filename("data", path="msk_all_2021", date=NA);

pt.access <- qread("msk_access_2021/data_clinical_patient.txt", type="tsv");
colnames(pt.access) <- tolower(colnames(pt.access));
pt.access$study <- "msk_access_2021";

pt.impact <- qread("msk_impact_2017/data_clinical_patient.txt", type="tsv");
colnames(pt.impact) <- tolower(colnames(pt.impact));
pt.impact$study <- "msk_impact_2017";

pt.met <- qread("msk_met_2021/data_clinical_patient.txt", type="tsv");
colnames(pt.met) <- tolower(colnames(pt.met));
pt.met$study <- "msk_met_2021";

pt.msk <- reduce(list(pt.met, pt.access, pt.impact), coalesce_join, by="patient_id");

table(pt.msk$sex, useNA="always")
pt.msk$sex[pt.msk$sex == ""] <- NA;

table(pt.msk$race, useNA="always")
pt.msk$race <- str_to_title(pt.msk$race);
pt.msk$race[pt.msk$race %in% c("", "No Value Entered", "Pt Refused To Answer", "Unknown")] <- NA;
table(pt.msk$race, useNA="always")
prop.table(table(pt.msk$race, useNA="always"))

table(pt.msk$smoking_history, useNA="always")
pt.msk$smoking_history[pt.msk$smoking_history %in% c("", "Unknown")] <- NA;
table(pt.msk$smoking_history, useNA="always")

qwrite(pt.msk, insert(out.fn, c("clinical", "patient"), ext="tsv"));

# ---

access <- qread("msk_access_2021/data_clinical_sample.txt", type="tsv");
access$TUMOR_PURITY[access$TUMOR_PURITY %in% c("", "default")] <- NA;
access$TUMOR_PURITY <- as.numeric(access$TUMOR_PURITY);
access$study <- "msk_access_2021";

impact <- qread("msk_impact_2017/data_clinical_sample.txt", type="tsv",
	comment="", skip=4
);
impact$SPECIMEN_TYPE[impact$SPECIMEN_TYPE == "#N/A"] <- NA;
impact$study <- "msk_impact_2017";

met <- qread("msk_met_2021/data_clinical_sample.txt", type="tsv");
met$study <- "msk_met_2021";

samples.access <- unique(access$SAMPLE_ID);
samples.impact <- unique(impact$SAMPLE_ID);
samples.met <- unique(met$SAMPLE_ID);

table(impact$METASTATIC_SITE)
table(impact$METASTATIC_SITE == "Brain")
table(access$METASTATIC_SITE)
table(access$METASTATIC_SITE %in% c("Brain", "Cerebellum"))
table(met$METASTATIC_SITE)
table(met$METASTATIC_SITE == "CNS/Brain")

standardize_cns_met <- function(x) {
    x[x %in% c("Brain", "Cerebellum", "CNS/Brain")] <- "CNS";
    x
}

# standardize metastatic site names for CNS metastases
impact$METASTATIC_SITE <- standardize_cns_met(impact$METASTATIC_SITE);
access$METASTATIC_SITE <- standardize_cns_met(access$METASTATIC_SITE);
met$METASTATIC_SITE <- standardize_cns_met(met$METASTATIC_SITE);

table(impact$METASTATIC_SITE == "CNS")
table(access$METASTATIC_SITE == "CNS")
table(met$METASTATIC_SITE == "CNS")

length(samples.access)
length(samples.impact)
length(samples.met)


length(setdiff(samples.met, samples.impact))
length(setdiff(samples.access, samples.impact))

samples.common <- intersect(intersect(samples.access, samples.impact), samples.met);
length(samples.common)

fields <- c("SAMPLE_ID", "CANCER_TYPE", "SAMPLE_TYPE");
idx.access <- match(samples.common, access$SAMPLE_ID);
idx.impact <- match(samples.common, impact$SAMPLE_ID);
idx.met <- match(samples.common, met$SAMPLE_ID);

# ensure that the duplicated samples are the same across tudies

access$CANCER_TYPE[idx.access] == impact$CANCER_TYPE[idx.impact]
access$CANCER_TYPE[idx.access] == met$CANCER_TYPE[idx.met]

access$SAMPLE_TYPE[idx.access] == impact$SAMPLE_TYPE[idx.impact]
access$SAMPLE_TYPE[idx.access] == met$SAMPLE_TYPE[idx.met]

# coalescing on tumor purity on the original data failed because
# tumor purity was parsed as a character previously due to the presence of non-numeric values

intersect(colnames(impact), colnames(met))

table(impact$TUMOR_PURITY)
table(met$TUMOR_PURITY)

intersect(colnames(impact), colnames(access))

table(impact$TUMOR_PURITY)
table(access$TUMOR_PURITY)

msk <- reduce(list(met, access, impact), coalesce_join, by="SAMPLE_ID");
# duplicated samples
msk$SAMPLE_ID[which(duplicated(msk$SAMPLE_ID))]

table(msk$METASTATIC_SITE == "CNS", msk$SAMPLE_TYPE == "Metastasis")

table(!msk$METASTATIC_SITE == "CNS", msk$SAMPLE_TYPE == "Primary")

table(msk$METASTATIC_SITE == "CNS", msk$CANCER_TYPE)

colnames(msk) <- tolower(colnames(msk));

qwrite(msk, insert(out.fn, c("clinical", "sample"), ext="tsv"));

# ---

seg.met <- qread("msk_met_2021/data_cna_hg19.seg");
seg.access <- qread("msk_access_2021/data_cna_hg19.seg");
seg.impact <- qread("msk_impact_2017/data_cna_hg19.seg");

samples.met <- unique(seg.met$ID);
samples.access <- unique(seg.access$ID);
samples.impact <- unique(seg.impact$ID);

# in case of duplicates, the order of precedence is:
# met, access, impact

seg <- seg.met;

samples.add <- setdiff(samples.access, unique(seg$ID));
seg <- rbind(seg, seg.access[seg.access$ID %in% samples.add, ]);

samples.add <- setdiff(samples.impact, unique(seg$ID));
seg <- rbind(seg, seg.impact[seg.impact$ID %in% samples.add, ]);

samples <- sort(unique(seg$ID));
samples.union <- sort(reduce(list(samples.met, samples.access, samples.impact), union));
stopifnot(samples == samples.union)

qwrite(seg, insert(out.fn, c("cna", "hg19"), ext="seg"));

# ---

cna.access <- qread("msk_access_2021/data_cna.txt", type="mtx");
cna.met <- qread("msk_met_2021/data_cna.txt", type="mtx");
cna.impact <- qread("msk_impact_2017/data_cna.txt", type="mtx");

# matricies have different genes
# ensure that all matrices have the same genes (inserting NA as necessary)
genes <- sort(reduce(list(rownames(cna.access), rownames(cna.met), rownames(cna.impact)), union));
cna.access <- cna.access[match(genes, rownames(cna.access)), ];
cna.met <- cna.met[match(genes, rownames(cna.met)), ];
cna.impact <- cna.impact[match(genes, rownames(cna.impact)), ];

samples.access <- unique(colnames(cna.access));
samples.met <- unique(colnames(cna.met));
samples.impact <- unique(colnames(cna.impact));

cna <- cna.access;

samples.add <- setdiff(samples.met, colnames(cna));
cna <- cbind(cna, cna.met[, samples.add]);

samples.add <- setdiff(samples.impact, colnames(cna));
cna <- cbind(cna, cna.impact[, samples.add]);

samples <- sort(unique(colnames(cna)));
samples.union <- sort(reduce(list(samples.met, samples.access, samples.impact), union));
stopifnot(samples == samples.union)

rownames(cna) <- genes;

qwrite(cna, insert(out.fn, c("cna", "gene"), ext="mtx"));

