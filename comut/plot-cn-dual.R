library(io)
library(dplyr)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(seriation)

# order columns to show mutual exclusitivity
column_order <- function(counts) {
	score_col <- function(x) {
		score <- 0;
		for (i in 1:length(x)) {
			if (x[i]) {
				score <- score + 2^(length(x) - i * 1/x[i]);
			}
		}
		score
	}

	scores <- apply(counts, 2, score_col);
	order(scores, decreasing=TRUE)
}

# most: count only most frequent event type
make_counts <- function(mats, most=FALSE) {
	all_type <- names(mats);
	arr <- array(FALSE, dim = c(dim(mats[[1]]), length(all_type)),
		dimnames = c(dimnames(mats[[1]]), list(all_type))
	);
	for (i in seq_along(all_type)) {
		arr[, , i] <- mats[[i]];
	}
	if (most) {
		event.counts <- apply(arr, c(1, 3), sum);
		# select only most common event
		sel.idx <- apply(event.counts, 1, which.max);
		counts <- matrix(0, nrow=nrow(arr), ncol=ncol(arr), dimnames=dimnames(arr)[1:2]);
		for (i in seq_along(sel.idx)) {
			counts[i, ] <- arr[i, , sel.idx[i]];
		}
	} else {
		counts <- apply(arr, c(1, 2), sum);
	}
	counts
}



pheno0 <- qread("../annot/rcc-wes_sample-info_stage2.tsv");

cna <- qread("../cnv/cnvpan/rcc-wes_cna.mtx");

fcna.d <- qread("rcc-wes_fcna.tsv");
fcna <- t(fcna.d[match(colnames(cna), fcna.d$sample_id), -1]);
fcna[is.na(fcna)] <- 0;
colnames(fcna) <- colnames(cna);

colnames(cna)[! colnames(cna) %in% fcna.d$sample_id]

cna <- rbind(cna, fcna);


out.fn <- filename("rcc-wes", tag=c("cna"), date=NA);

# load `features`, `features.gain` and `features.loss` vectors
source("chroms.R")

features.fcna <- rownames(fcna);

features <- c(features, features.fcna);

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
	#missing_bmet = missing_bmet,
	amp_prim = amp_prim,
	del_prim = del_prim,
	amp_bmet = amp_bmet,
	del_bmet = del_bmet
);

miss.idx <- grepl("missing_", names(mats));
mats.no.miss <- mats[!miss.idx];

# omit even types of missingness
counts <- make_counts(mats.no.miss);
# order patients based to show mutual exclusitivity
patients.ordered <-  colnames(mats[[1]])[column_order(counts)];

qwrite(patients.ordered, insert(out.fn, c("patient-order"), ext="vtr"));

# tabulate percentages
counts.prim <- make_counts(mats.no.miss[grepl("_prim", names(mats.no.miss))], most=TRUE);
counts.bmet <- make_counts(mats.no.miss[grepl("_bmet", names(mats.no.miss))], most=TRUE);
counts.prim.miss <- rowSums(missing_prim);
counts.bmet.miss <- rowSums(missing_bmet);

N <- ncol(mats[[1]]);
props.prim <- rowSums(counts.prim) / (N - counts.prim.miss);
props.bmet <- rowSums(counts.bmet) / (N - counts.bmet.miss);

props.d <- data.frame(
	feature = features,
	prop_prim = props.prim,
	prop_bmet = props.bmet
);

qwrite(props.d, insert(out.fn, c("event-freq"), ext="tsv"));


mats.agg <- mats$amp_prim + mats$amp_bmet - mats$del_prim - mats$del_bmet;

dist.mat <- dist(t(mats.agg), "euclidean");
hc <- hclust(dist.mat, method="average");
hc <- reorder(hc, dist.mat);

qwrite(hc, insert(out.fn, c("hclust"), ext="rds"));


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
	column_order = patients.ordered,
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

pdf(file = tag(out.fn, c("comut", "prim-bm"), ext="pdf"), width=7, height=7);
draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom");
dev.off();

