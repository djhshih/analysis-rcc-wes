library(io)
library(dplyr)
library(tidyr)

pheno0 <- qread("../annot/rcc-wes_sample-info_stage2.tsv");

cna <- qread("../cnv/cnvpan/rcc-wes_cna.mtx");
mut <- qread("../funcotator/rcc-wes_maf.pq");

cna.out.fn <- filename("rcc-wes", tag=c("cna"), ext="tsv");
mut.out.fn <- filename("rcc-wes", tag=c("mut"), ext="tsv");

# add broad CNA events

source("chroms.R");

cna.gain <- cna[features, , drop=FALSE] > 0;
mode(cna.gain) <- "numeric";
rownames(cna.gain) <- paste0("gain_", rownames(cna.gain));

cna.loss <- cna[features, , drop=FALSE] < 0;
mode(cna.loss) <- "numeric";
rownames(cna.loss) <- paste0("loss_", rownames(cna.loss));

cna.d <- data.frame(
	sample_id = colnames(cna),
	t(cna.gain),
	t(cna.loss)
);
rownames(cna.d) <- NULL;


# add focal CNA events

cnas <- qread("../cnv/cngpld/calls");
# remove comments
cnas <- lapply(cnas, function(x) x[!grepl("^#", x)])
names(cnas) <- sub("-", "_", sub(".*_", "", names(cnas)));

# 


qwrite(cna.d, cna.out.fn);

# ---

source("genes.R");

mut.sel <- filter(mut, Hugo_Symbol %in% genes) %>%
	select(
		sample_id = Tumor_Sample_Barcode,
		gene = Hugo_Symbol,
		variant = Variant_Classification
	) %>%
	filter(! variant %in% c("Intron", "Silent"))

mut.d <- pivot_wider(mut.sel,
	id_cols = sample_id, names_from = gene, values_from = variant,
	values_fill = list("None")
) %>% as.data.frame;

for (i in 2:ncol(mut.d)) {
	mut.d[[i]] <- unlist(lapply(mut.d[[i]], function(x) paste(x, collapse=",")));
}

qwrite(mut.d, mut.out.fn);

