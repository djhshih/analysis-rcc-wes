library(io)
library(dplyr)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)

pheno0 <- qread("../annot/rcc-wes_sample-info_stage2.tsv");

cna <- qread("../cnv/cnvpan/rcc-wes_cna.mtx");

out.fn <- filename("rcc-wes", tag=c("cna"), date=NA);

# gain
# pair-matched analysis: 1q, 7p, 7q, 8q
# case-control analysis: 5p, 5q, 7q, 8q, 20q
features.gain <- c("1q", "5p", "5q", "7p", "7q", "8q", "12q", "20q");

# loss
# pair-matched analysis: 14q, 4q, 10q
# case-control analysis: 3p, 4q, 8p, 9p, 9q, 14q, 18q
features.loss <- c("3p", "4q", "8p", "9p", "9q", "10q", "14q", "18q");
features <- c(features.gain, features.loss);

sort_chrom <- function(x) {
	x[order(as.integer(sub("p|q", "", x)))]
}

features <- sort_chrom(features);


patients <- unique(pheno0$patient_id);

G <- length(features);
N <- length(patients);

cna.gain <- cna[features, , drop=FALSE] > 0;
mode(cna.gain) <- "numeric";

cna.loss <- cna[features, , drop=FALSE] < 0;
mode(cna.loss) <- "numeric";

.get_cna <- function(cna, feature, direction, stype) {
	if(direction > 0) {
		idx <- cna[feature, ] > 0;
	} else {
		idx <- cna[feature, ] < 0;
	}
	samples <- names(which(idx));
	as.integer(
		patients %in% 
			with(pheno0, pheno0$patient_id[
				sample_type %in% stype &
				sample_id %in% samples
			])
	)
}

group0 <- c("primary", "extracranial met");
group1 <- c("brain met");

.get_cna(cna, "8q", 1, group0)
.get_cna(cna, "8q", 1, group1)

.get_cna_events <- function(cna, features, direction, sample_type) {
	t(matrix(
		unlist(lapply(features,
			function(feature) {
				.get_cna(cna, feature, direction, sample_type)
			}
		)),
		nrow=N, ncol=G, dimnames=list(patient=patients, feature=features)));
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
		dimnames=list(features=features, patients=patients)
	)
}

missing_prim <- get_missingness_matrix(group0);
missing_bmet <- get_missingness_matrix(group1);

amp_prim <- .get_cna_events(cna, features, 1, group0);
amp_bmet <- .get_cna_events(cna, features, 1, group1);
del_prim <- .get_cna_events(cna, features, -1, group0);
del_bmet <- .get_cna_events(cna, features, -1, group1);

colSums(missing_bmet)
colSums(missing_prim)
rowSums(amp_prim)
rowSums(del_prim)
rowSums(amp_bmet)
rowSums(del_bmet)

# ---

mats <- list(
	missing_prim = missing_prim,
	amp_prim = amp_prim,
	del_prim = del_prim,
	amp_bmet = amp_bmet,
	del_bmet = del_bmet
);

col <- c(
	background = "#EEEEEE",
	missing = "#AAAAAA",
	missense = "#11C9A7",
	nfsindel = "#D156AC",
	disrupt = "#FF9772",
	amp = "#C34A37",
	del = "#2D73D3"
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
	row_order = features,
	heatmap_legend_param = list(
		title = "Alterations",
		at = c("missing_prim", "missense_prim", "nfsindel_prim", "disrupt_prim", "amp_prim", "del_prim",
					                 "missense_bmet", "nfsindel_bmet", "disrupt_bmet", "amp_bmet", "del_bmet"),
		labels = c("No sample", rep(
			c("Missense mutation", "In-frame indel", "Nonsense/frameshift/splice", "Gain", "Loss"),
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

