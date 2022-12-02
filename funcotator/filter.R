library(io)
library(dplyr)

library(tidyr)
library(ggplot2)
library(parallel)

options(mc.cores=10)

pheno <- qread("../annot/rcc-wes_sample-info_stage1.tsv");

table(pheno$matched)

#mut <- qread("../funcotator/rcc-wes_mut_w-matched-normal.pq");
#mut <- qread("../funcotator/rcc-wes_mut.pq");
mut <- qread("../funcotator/rcc-wes_maf.pq");

#out.fn <- filename("rcc-wes", tag=c("mut"));
out.fn <- filename("rcc-wes", tag=c("maf"));

n.samples <- length(unique(mut$Tumor_Sample_Barcode));
print(n.samples)

binom_tests <- function(xs, ns, p, alternative) {
	unlist(mcmapply(
		function(x, n, p, alternative) {
			binom.test(x, n, p, alternative)$p.value
		},
		xs, ns, p, alternative,
		SIMPLIFY=FALSE
	))
}

# NB  In calculating binom_p, it would be more accurate to consider
#     copy-number states; e.g. in regions with CN of 3, the minor
#     allele would only be 33% instead of 50%.
mut <- mutate(mut,
	t_vaf = t_alt_count / (t_alt_count + t_ref_count),
	n_vaf = n_alt_count / (n_alt_count + n_ref_count),
	matched = Tumor_Sample_Barcode %in% pheno$sample_id[pheno$matched],
	binom_p = binom_tests(t_alt_count, t_alt_count + t_ref_count, 0.5, alternative="less")
);

mut <- mutate(mut,
	binom_q = unlist(tapply(binom_p, Tumor_Sample_Barcode, p.adjust, method="BH"))
);

with(mut, cor(binom_p, binom_q))
with(mut, plot(binom_p, binom_q))

# MuTect2 filtered out SNVs with high n_alt_count and n_vaf

with(mut, plot(log(n_alt_count + 1), log(t_alt_count + 1)))
with(mut, plot(n_vaf, t_vaf))

with(mut, hist(t_vaf, breaks=100))

with(mut[mut$matched, ], hist(t_vaf, breaks=100))
with(mut[!mut$matched, ], hist(t_vaf, breaks=100))

g <- ggplot(mut, aes(x=t_alt_count, y=t_vaf, colour=-log(binom_p))) +
	theme_classic() +
	facet_wrap(~ matched) +
	geom_point(alpha=0.1);
g
g + xlim(0, 30)

g <- ggplot(mut, aes(x=t_alt_count, y=t_vaf, colour=binom_p < 1e-6)) +
	theme_classic() +
	facet_wrap(~ matched) +
	geom_point(alpha=0.1);
g
g + xlim(0, 30)

g <- ggplot(mut, aes(x=t_alt_count, y=t_vaf, colour=binom_q < 1e-3)) +
	theme_classic() +
	facet_wrap(~ matched) +
	geom_point(alpha=0.1);
g
g + xlim(0, 30)

g <- ggplot(mut, aes(x=t_alt_count, fill=matched)) +
	theme_classic() +
	facet_wrap(~ binom_q < 0.01) +
	geom_bar(position="fill");
g
g + xlim(0, 30)


# filter likely germline mutations from unmatched samples

mut <- mutate(mut,
	pass = matched | (binom_q < 1e-3 & t_alt_count >= 5)
);

# assess quality of filter

g <- ggplot(mut, aes(x=t_alt_count, y=t_vaf, colour=pass)) +
	theme_classic() +
	facet_wrap(~ matched) +
	geom_point(alpha=0.1);
g
g + xlim(0, 30)

g <- ggplot(mut, aes(x=t_vaf, fill=pass)) +
	theme_classic() +
	facet_grid(matched ~ pass) +
	geom_histogram(bins=100);
g

g <- ggplot(mut[mut$pass, ], aes(x=t_vaf, fill=matched)) +
	theme_classic() +
	geom_histogram(position="fill")
g

g <- ggplot(mut[mut$pass, ], aes(x=t_vaf, fill=matched)) +
	theme_classic() +
	geom_histogram()
g

ggplot(mut, aes(x=ClinVar_VCF_AF_EXAC)) +
	theme_classic() +
	facet_grid(matched ~ .) +
	geom_histogram(bins=100)

sort(mut$ClinVar_VCF_AF_EXAC[mut$matched])
sort(mut$ClinVar_VCF_AF_EXAC[!mut$matched])

g <- ggplot(mut[mut$pass, ], aes(x=ClinVar_VCF_AF_EXAC, fill=matched)) + 
	theme_classic() + 
	geom_histogram(position="fill")
g

g <- ggplot(mut[mut$pass, ], aes(x=t_vaf, y=ClinVar_VCF_AF_EXAC, colour=matched)) + 
	theme_classic() + 
	geom_point()
g

with(mut, prop.table(table(pass, ClinVar_VCF_AF_EXAC < 0.01), margin=1))

# samples with matched germline have much lower frequency of common SNVs
with(mut, prop.table(table(matched, ClinVar_VCF_AF_EXAC < 0.01), margin=1))

# remove common SNVs

mut <- mutate(mut,
	common =
		(!is.na(ClinVar_VCF_AF_EXAC) & ClinVar_VCF_AF_EXAC >= 0.01) |
		(!is.na(ClinVar_VCF_AF_TGP) & ClinVar_VCF_AF_TGP >= 0.01) |
		(!is.na(ClinVar_VCF_AF_ESP) & ClinVar_VCF_AF_ESP >= 0.01) |
		grepl("true", dbSNP_G5) |
		grepl("true", dbSNP_COMMON)
);

print(with(mut, table(common)))
print(with(mut, table(pass, common)))
print(with(mut, prop.table(table(pass, common), 1)))

g <- ggplot(mut[mut$pass & !mut$common, ], aes(x=t_vaf, y=ClinVar_VCF_AF_EXAC, colour=matched)) + 
	theme_classic() + 
	geom_point()
g

g <- ggplot(mut, aes(x=t_vaf, fill=matched)) + 
	theme_classic() + 
	facet_grid(matched ~ .) +
	geom_histogram(bins=100)
qdraw(g, insert(out.fn, tag=c("hist", "before"), ext="pdf"));

g <- ggplot(mut[mut$pass & !mut$common, ], aes(x=t_vaf, fill=matched)) + 
	theme_classic() + 
	facet_grid(matched ~ .) +
	geom_histogram(bins=100)
qdraw(g, insert(out.fn, tag=c("hist", "filterd"), ext="pdf"));
g + xlim(0, 0.1)


qwrite(mut, insert(out.fn, tag="filter-annot", ext="pq"));
qwrite(mut[mut$pass & !mut$common, ], insert(out.fn, tag="pass", ext="pq"));

