library(io)
library(tidyverse)

out.fn <- filename("data", path="msk_all", date=NA);

access <- qread("msk_access_2021/data_clinical_sample.txt", type="tsv");
access$TUMOR_PURITY[access$TUMOR_PURITY %in% c("", "default")] <- NA;
access$TUMOR_PURITY <- as.numeric(access$TUMOR_PURITY);

impact <- qread("msk_impact_2017/data_clinical_sample.txt", type="tsv",
	comment="", skip=4
);
impact$SPECIMEN_TYPE[impact$SPECIMEN_TYPE == "#N/A"] <- NA;

met <- qread("msk_met_2021/data_clinical_sample.txt", type="tsv");

samples.access <- unique(access$SAMPLE_ID);
samples.impact <- unique(impact$SAMPLE_ID);
samples.met <- unique(met$SAMPLE_ID);

length(samples.access)

length(samples.impact)
length(samples.met)

length(setdiff(samples.met, samples.impact))
length(setdiff(samples.access, samples.impact))

samples.common <- intersect(intersect(samples.access, samples.impact), samples.met);

fields <- c("SAMPLE_ID", "CANCER_TYPE", "SAMPLE_TYPE");
idx.access <- match(samples.common, access$SAMPLE_ID);
idx.impact <- match(samples.common, impact$SAMPLE_ID);
idx.met <- match(samples.common, met$SAMPLE_ID);

access$CANCER_TYPE[idx.access] == impact$CANCER_TYPE[idx.impact]
access$CANCER_TYPE[idx.access] == met$CANCER_TYPE[idx.met]

access$SAMPLE_TYPE[idx.access] == impact$SAMPLE_TYPE[idx.impact]
access$SAMPLE_TYPE[idx.access] == met$SAMPLE_TYPE[idx.met]

coalesce_join <- function(x, y, 
                              by = NULL, suffix = c(".x", ".y"), 
                              join = dplyr::full_join, ...) {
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

# coalescing on tumor purity on the original data failed because
# tumor purity was parsed as a character previously due to the presence of non-numeric values

intersect(colnames(impact), colnames(met))

table(impact$TUMOR_PURITY)
table(met$TUMOR_PURITY)

intersect(colnames(impact), colnames(access))

table(impact$TUMOR_PURITY)
table(access$TUMOR_PURITY)

msk <- reduce(list(impact, met, access), coalesce_join, by="SAMPLE_ID");
# duplicated samples
msk$SAMPLE_ID[which(duplicated(msk$SAMPLE_ID))]

qwrite(msk, insert(out.fn, c("clinical", "sample"), ext="tsv"))

