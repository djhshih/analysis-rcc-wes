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

#patients <- unique(mut.sel$patient_id);
patients <- unique(pheno0$patient_id);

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

get_missingness <- function(sample_type) {
	as.integer(! patients %in% as.character(
		pheno0$patient_id[pheno0$sample_type %in% sample_type]
	))
}

get_missingness("brain met")
get_missingness("primary")

get_missingness_matrix <- function(sample_type) {
	matrix(
		rep(get_missingness(sample_type), each=G),
		nrow=G, ncol=N,
		dimnames=list(genes=genes, patients=patients)
	)
}

missing_prim <- get_missingness_matrix("primary");
missing_bmet <- get_missingness_matrix("brain met");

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

# ---

mats <- list(
	missing_prim = missing_prim,
	#missing_bmet = missing_bmet,
	missense_prim = missense_prim,
	nfsindel_prim = nfsindel_prim,
	disrupt_prim = disrupt_prim,
	missense_bmet = missense_bmet,
	nfsindel_bmet = nfsindel_bmet,
	disrupt_bmet = disrupt_bmet
);

col <- c(
	background = "#EEEEEE",
	missing = "#AAAAAA",
	missense = "#11C9A7",
	nfsindel = "#D156AC",
	disrupt = "#FF9772",
	amp = "#2D73D3",
	del = "#C34A37"
);

# we can only select one sample here...
pheno0.bm <- filter(pheno0, sample_type == "brain met");
pheno <- pheno0.bm[match(patients, pheno0.bm$patient_id), ];

# purple #835FC3
# violet #D75DB2
# pink #FF6F92
# orange #FF9772
# yellow-orange #FFC760
# pale yellow #FAF870

ha <- HeatmapAnnotation(
	df = as.data.frame(select(pheno, center, specimen_material)),
	col = list(
		center = c(EMR="#A689CC", HCTP="#E37b94", MDA="#FCEAFF"),
		specimen_material = c(FFPE="#FFC760", frozen="#FAF870")
	),
	gap = unit(0.5, "mm"),
	show_annotation_name = TRUE
);

h.s <- 0.15;
h.f <- 0.25;

ht <- oncoPrint(mats,
	alter_fun = list(
			background = function(x, y, w, h) grid.rect(x, y, w*0.8, h*0.8, gp = gpar(fill = col["background"], col=NA)),
			missing_prim = function(x, y, w, h) grid.rect(x, y+h*h.s, w*0.8, h*h.f, gp = gpar(fill = col["missing"], col = NA)),
			#missing_bmet = function(x, y, w, h) grid.rect(x, y-h*h.s, w*0.8, h*h.f, gp = gpar(fill = col["missing"], col = NA)),
			amp_prim = function(x, y, w, h) grid.rect(x, y+h*h.s, w*0.8, h*h.f, gp = gpar(fill = col["amp"], col = NA)),
			del_prim = function(x, y, w, h) grid.rect(x, y+h*h.s, w*0.8, h*h.f, gp = gpar(fill = col["del"], col = NA)),
			missense_prim = function(x, y, w, h) grid.rect(x, y+h*h.s, w*0.8, h*h.f, gp = gpar(fill = col["missense"], col = NA)),
			nfsindel_prim = function(x, y, w, h) grid.rect(x, y+h*h.s, w*0.8, h*h.f, gp = gpar(fill = col["nfsindel"], col = NA)),
			disrupt_prim = function(x, y, w, h) grid.rect(x, y+h*h.s, w*0.8, h*h.f, gp = gpar(fill = col["disrupt"], col = NA)),
			amp_bmet = function(x, y, w, h) grid.rect(x, y-h*h.s, w*0.8, h*h.f, gp = gpar(fill = col["amp"], col = NA)),
			del_bmet = function(x, y, w, h) grid.rect(x, y-h*h.s, w*0.8, h*h.f, gp = gpar(fill = col["del"], col = NA)),
			missense_bmet = function(x, y, w, h) grid.rect(x, y-h*h.s, w*0.8, h*h.f, gp = gpar(fill = col["missense"], col = NA)),
			nfsindel_bmet = function(x, y, w, h) grid.rect(x, y-h*h.s, w*0.8, h*h.f, gp = gpar(fill = col["nfsindel"], col = NA)),
			disrupt_bmet = function(x, y, w, h) grid.rect(x, y-h*h.s, w*0.8, h*h.f, gp = gpar(fill = col["disrupt"], col = NA))
	),
	row_order = NULL,
	heatmap_legend_param = list(
		title = "Alterations",
		at = c("missing_prim", "missense_prim", "nfsindel_prim", "disrupt_prim", "amp_prim", "del_prim",
					                 "missense_bmet", "nfsindel_bmet", "disrupt_bmet", "amp_bmet", "del_bmet"),
		labels = c("No sample", rep(
			c("Missense mutation", "In-frame indel", "Nonsense/frameshift/splice", "High amplification", "Homozygous deletion"),
		times=2)),
		nrow = 2
	),
	top_annotation = ha,
	#show_row_barplot = FALSE,
	show_pct = FALSE,   # missingness is counted as an event as well!
	col = col
);

pdf(file = tag(out.fn, c("comut", "prim-bm"), ext="pdf"), width=7, height=5);
draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom");
dev.off();

# EMR_9:
# prim has TP53 missense
# bmet has TP53 missense (different location) AND frame-shift-del

# TODO show missingness
#      currently, we cannot distinguish between missingness and no mutation

