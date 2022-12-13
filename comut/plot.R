library(io)
library(dplyr)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)

pheno0 <- qread("../annot/rcc-wes_sample-info_stage2.tsv");

#mut <- qread("../funcotator/rcc-wes_mut_w-matched-normal.pq");
mut <- qread("../funcotator/rcc-wes_maf.pq");

#out.fn <- filename("rcc-wes", tag=c("mut", "wmn"), date=NA);
out.fn <- filename("rcc-wes", tag=c("maf"), date=NA);

genes.tcga <- c("VHL", "PBRM1", "SETD2", "KDM5C", "BAP1", "PTEN", "MTOR", "TP53", "PIK3CA");
genes.add <- NULL;
#genes.add <- c("PLEC", "CSMD3", "CHD7", "ITPR2", "RYR1", "SF3B1");

genes <- c(genes.tcga, genes.add);

ith <- function(xs, i) {
	unlist(lapply(xs, function(x) x[i]))
}

mut.sel <- filter(mut, Hugo_Symbol %in% genes);
mut.sel$gene <- factor(mut.sel$Hugo_Symbol, genes);

mut.sel <- left_join(mut.sel, 
	select(pheno0, Tumor_Sample_Barcode=sample_id, patient_id, sample_type), 
	by="Tumor_Sample_Barcode"
);

patients <- unique(mut.sel$patient_id);

G <- length(genes);
N <- length(patients);

get_mutations <- function(x, gene, mutation_type, sample_type) {
	as.integer(patients %in% as.character(
		x$patient_id[x$Hugo_Symbol == gene &
			x$Variant_Classification %in% mutation_type &
			x$sample_type %in% sample_type]
	))
}

get_mutations(mut.sel, "VHL", "Missense_Mutation", "primary")
get_mutations(mut.sel, "VHL", "Missense_Mutation", "brain met")

get_mutation_matrix <- function(mut.sel, mutation_type, sample_type) {
	t(matrix(
		unlist(lapply(genes,
			function(gene) {
				get_mutations(mut.sel, gene, mutation_type, sample_type)
			}
		)),
		nrow=N, ncol=G, dimnames=list(patient=patients, gene=genes)));
}


table(mut.sel$Variant_Classification)
table(mut.sel$sample_type)
table(mut.sel$gene, mut.sel$sample_type)

missense_prim <- get_mutation_matrix(mut.sel, "Missense_Mutation", "primary");
missense_bmet <- get_mutation_matrix(mut.sel, "Missense_Mutation", "brain met");
nfsindel_prim <- get_mutation_matrix(mut.sel, c("In_Frame_Del", "In_Frame_Ins"), "primary");
nfsindel_bmet <- get_mutation_matrix(mut.sel, c("In_Frame_Del", "In_Frame_Ins"), "brain met");
disrupt_prim <- get_mutation_matrix(mut.sel, c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site"), "primary");
disrupt_bmet <- get_mutation_matrix(mut.sel, c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site"), "brain met");

rowSums(missense_bmet)
rowSums(nfsindel_bmet)
rowSums(disrupt_bmet)


mats <- list(
	missense = missense_bmet,
	nfsindel = nfsindel_bmet,
	disrupt = disrupt_bmet
	#amp = amp_bmet,
	#del = del_bmet
);

col <- c(
	background = "#CCCCCC",
	missense = "#009000",
	nfsindel = "orange3",
	disrupt = "purple",
	amp = "red2",
	del = "royalblue2"
);

#exac.pop.cols <- brewer.pal(7, "Set1");
#names(exac.pop.cols) <- c("FIN", "EAS", "AFR", "AMR", "NFE", "SAS", "OTH");

pheno <- pheno0[match(patients, pheno0$patient_id), ];

ha <- HeatmapAnnotation(
	df = as.data.frame(select(pheno, center, specimen_material)),
	col = list(
		center = c(EMR="plum", HCTP="plum2", MDA="plum4"),
		specimen_material = c(FFPE="goldenrod", frozen="goldenrod4")
	),
	gap = unit(0.5, "mm"),
	show_annotation_name = TRUE
);

ht <- oncoPrint(mats,
	alter_fun = list(
			background = function(x, y, w, h) grid.rect(x, y, w*0.8, h*0.8, gp = gpar(fill = col["background"], col=NA)),
			amp = function(x, y, w, h) grid.rect(x, y, w*0.8, h*0.8, gp = gpar(fill = col["amp"], col = NA)),
			del = function(x, y, w, h) grid.rect(x, y, w*0.8, h*0.8, gp = gpar(fill = col["del"], col = NA)),
			missense = function(x, y, w, h) grid.rect(x, y, w*0.8, h*0.4, gp = gpar(fill = col["missense"], col = NA)),
			nfsindel = function(x, y, w, h) grid.rect(x, y, w*0.8, h*0.4, gp = gpar(fill = col["nfsindel"], col = NA)),
			disrupt = function(x, y, w, h) grid.rect(x, y, w*0.8, h*0.4, gp = gpar(fill = col["disrupt"], col = NA))
	),
	row_order = NULL,
	heatmap_legend_param = list(
		title = "Alterations",
		at = c("missense", "nfsindel", "disrupt", "amp", "del"),
		labels = c("Missense mutation", "In-frame indel", "Nonsense/frameshift/splice", "High amplification", "Homozygous deletion"),
		nrow = 2
	),
	top_annotation = ha,
	#show_row_barplot = FALSE,
	split = gene.types,
	col = col
);

#pdf(file = tag(out.fn, c("comut", "bm"), ext="pdf"), width=4, height=5);
pdf(file = tag(out.fn, c("comut", "bm"), ext="pdf"), width=7, height=5);
draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom");
dev.off();

