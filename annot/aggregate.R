library(io)
library(dplyr)

in.fn <- as.filename("./rcc-wes_sample-info_stage2.tsv");
out.fn <- insert(in.fn, tag=c("mut"), replace=TRUE);

pheno0 <- qread(in.fn);
pheno0 <- filter(pheno0, sample_type != "normal");
cna <- qread("../cnv/cnvpan/rcc-wes_cna.mtx");
mut <- qread("../funcotator/rcc-wes_mut.pq");

features.gain <- c("8q", "1q");
features.loss <- c("4q", "7q", "8p", "9p", "10q", "14q");

cna.gain <- cna[features.gain, , drop=FALSE] > 0;
rownames(cna.gain) <- paste0("gain_", rownames(cna.gain));
mode(cna.gain) <- "integer";
cna.loss <- cna[features.loss, , drop=FALSE] < 0;
rownames(cna.loss) <- paste0("loss_", rownames(cna.loss));
mode(cna.loss) <- "integer";

cna.d <- data.frame(
	sample_id = colnames(cna), t(cna.gain), t(cna.loss)
);
rownames(cna.d) <- NULL;

pheno <- left_join(pheno0, cna.d, by="sample_id");

# ---

genes <- c("VHL", "PBRM1", "SETD2", "KDM5C", "BAP1", "PTEN", "MTOR", "TP53", "PIK3CA");

get_mutations <- function(mut, gene) {
	idx <- mut$Hugo_Symbol == gene;
	d <- mut[idx, c("Tumor_Sample_Barcode", "Protein_Change")];
	colnames(d) <- c("sample_id", paste0("mut_", gene));
	d[d[,2] != "", ]
}

mut.ds <- lapply(genes, function(gene) get_mutations(mut, gene));

mut.d <- Reduce(
	function(x, y) left_join(x, y, by="sample_id"),
	mut.ds
);

pheno <- left_join(pheno, mut.d, by="sample_id");

qwrite(pheno, out.fn);


