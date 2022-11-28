library(io)
library(dplyr)

#out.fn <- filename("rcc-wes", tag=c("mut", "w-matched-normal"));
#out.fn <- filename("rcc-wes", tag=c("mut"));
out.fn <- filename("rcc-wes", tag=c("maf"));

mafs <- qread("out", quote="", verbose=1, comment.char="");

maf_to_mmaf <- function(x) {
	select(x,
		Hugo_Symbol, Tumor_Sample_Barcode, Chromosome, Start_Position, Reference_Allele,
		Tumor_Seq_Allele2, Variant_Classification, Variant_Type, cDNA_Change, Codon_Change,
		Protein_Change, t_alt_count, t_ref_count, n_alt_count, n_ref_count
	)
}

#mmaf <- do.call(rbind, lapply(mafs, maf_to_mmaf));
mmaf <- do.call(rbind, mafs);
rownames(mmaf) <- NULL;

vaf.tumour <- with(mmaf, t_alt_count / (t_alt_count + t_ref_count));
vaf.normal <- with(mmaf, n_alt_count / (n_alt_count + n_ref_count));

qdraw(
	smoothScatter(vaf.normal, vaf.tumour),
	file = insert(out.fn, tag="tumour-normal-vaf", ext="pdf")
);

qdraw(
	hist(vaf.tumour, breaks=1000),
	file = insert(out.fn, tag="tumour-vaf", ext="pdf")
);

qwrite(mmaf, insert(out.fn, ext="pq"));

