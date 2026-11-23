library(io)

# samples were called by IGV inspection, and all instances of
# homozygous deletion of CDKN2A was associated with co-deletion of CDKN2B and MTAP

seg <- qread("../../aggr/rcc-wes_cr_qc_rescaled.filtered.seg");
del.samples <- qread("rcc-wes_cna-calls_hdel-cdkn2a.vtr");

samples <- unique(seg$sample);

idx <- samples %in% del.samples;

calls <- data.frame(
	sample_id = samples,
	MTAP = idx,
	CDKN2A = idx,
	CDKN2B = idx
);

qwrite(calls, "rcc-wes_cna-calls_hel-cdkn2a.tsv");
