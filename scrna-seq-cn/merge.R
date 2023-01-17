library(io)
library(cnvpan)
library(ggplot2)
library(reshape2)
library(scales)  # muted

remove.chrx <- TRUE;
remove.chry <- TRUE;
remove.chrm <- TRUE;
arms.only <- TRUE;

out.fn <- filename("rcc-sc");
rds.fn <- filename("rcc-sc", ext="rds");
pdf.fn <- filename("rcc-sc", ext="pdf");


# scRNA-seq copy-ratios from copykat
sc <- qread("rcc-sc.rds");
ex <- qread("../cnv/cnvpan/rcc-wes_state.rds");
cytoband <- qread("../cnv/cnvpan/data/ucsc/hg38/cytoBand.rds");

if (arms.only) {
	ex <- ex[grep("p|q", rownames(ex)), ];
}

# scRNA-seq calls are all loss across all clones
features.blacklist <- c("13p", "14p", "15p", "21p", "22p");

intersect_regions <- function(region, bound) {
	if (region$chromosome != bound$chromosome) return (NULL);
	s <- max(region$start, bound$start);
	e <- min(region$end, bound$end);
	if (e < s) return (NULL);
	region$start <- s;
	region$end <- e;
	region
}

get_frequency <- function(x, state) apply(x == state, 1, sum) / ncol(x);


# --- Prepare chromosome arms

chromosomes.levels <- unique(cytoband$cytobands$chromosome);
arms.levels <- unique(cytoband$chrom.arms$arm);

chromosomes <- rep(chromosomes.levels, each=length(arms.levels));
arms <- rep(arms.levels, times=length(chromosomes.levels));

x <- cytoband$chrom.arms;
x$chromosome <- as.character(x$chromosome);

chrom.arms <- as.list( as.data.frame( mapply( function(chrom, arm) {
	return ( x[x$chromosome == chrom & x$arm == arm, c("chromosome", "start", "end")] );
}, chromosomes, arms) ) );

names(chrom.arms) <- paste(chromosomes, arms, sep="");

if (remove.chrx) {
	# remove X chromosome and arms
	chrom.arms <- chrom.arms[ !( names(chrom.arms) %in% c("X", "Xp", "Xq") ) ];
}

if (remove.chry) {
	# remove Y chromosome and arms
	chrom.arms <- chrom.arms[ !( names(chrom.arms) %in% c("Y", "Yp", "Yq") ) ];
}

if (remove.chrm) {
	# remove mitochrondria chromosomes and arms
	chrom.arms <- chrom.arms[ !( names(chrom.arms) %in% c("M", "Mp", "Mq") ) ];
}

if (arms.only) {
	chrom.arms <- chrom.arms[grep("p|q", names(chrom.arms))];
}

chrom.arms <- chrom.arms[! names(chrom.arms) %in% features.blacklist];

# --- Prepare segments

# @param coord  a list with `chromosome` and `position`
cn_to_seg <- function(x, coord) {
	xs <- split(x, coord$chromosome);
	coords <- split(coord, coord$chromosome);

	do.call(rbind, mapply(
		function(x, coord, chrom) {
			# boundaries of each equal-value segment
			idx.end <- which(diff(x) != 0);
			if (length(idx.end) == 0) {
				# all of x is the same value
				data.frame(
					chromosome = chrom,
					start = coord$position[1],
					end = coord$position[length(x)],
					state = x[1]
				)
			} else {
				idx.start <- c(1, idx.end[-length(idx.end)]+1);
				data.frame(
					chromosome = chrom,
					start = coord$position[idx.start],
					end = coord$position[idx.end],
					state = x[idx.start]
				)
			}
		},
		xs, coords, names(xs),
		SIMPLIFY = FALSE
	))
}

#cn_to_seg(sc$assay[,1], sc$feature)
#cn_to_seg(sc$assay[,2], sc$feature)

segs <- apply(sc$assay, 2, cn_to_seg, coord=sc$feature, simplify=FALSE);

mat <- matrix(nrow=length(chrom.arms), ncol=length(segs));
rownames(mat) <- names(chrom.arms);
colnames(mat) <- names(segs);

for (chrom in rownames(mat)) {
	message("Processing ", chrom);
	for (samp in colnames(mat)) {
		x <- segs[[samp]][ segs[[samp]]$chromosome == chrom.arms[[chrom]]$chromosome, ];
		if (nrow(x) > 0) {
			regions <- lapply(cnvpan:::df.to.row.list(x), function(r) {
					intersect_regions(r, chrom.arms[[chrom]])
			});
			regions.df <- cnvpan:::row.list.to.df(regions);
			total.length <- sum(regions.df$end - regions.df$start + 1);
			# sum copy number state from segments, weighted by size of segment
			state <- sum( unlist( lapply(regions, function(r) {
					(r$end - r$start + 1)/total.length * r$state
			}) ) );

			mat[chrom, samp] <- state;
		}
	}
}

mat <- log2(mat);

idx <- match(sc$pheno$sample_id, colnames(ex));

valid <- !is.na(idx);

pheno.m <- sc$pheno[valid, ];
sc.m <- mat[, valid];
ex.m <- ex[match(rownames(sc.m), rownames(ex)), idx[valid]];



dim(sc.m)
dim(ex.m)

quantile(c(ex.m), c(0.05, 0.10, 0.25, 0.5, 0.75, 0.90, 0.95))
quantile(c(sc.m), c(0.05, 0.10, 0.25, 0.5, 0.75, 0.90, 0.95))

hist(sc.m, breaks=100)
hist(ex.m, breaks=100)

call_cna <- function(mat, cut) {
	mat.cna <- matrix(0,
		nrow=nrow(mat), ncol=ncol(mat),
		dimnames=dimnames(mat)
	);
	mat.cna[mat > cut] <- 1;
	mat.cna[mat < -cut] <- -1;
	mat.cna
}

sc.state.cut <- 0.4;
ex.state.cut <- 0.2;

ex.m.cna <- call_cna(ex.m, ex.state.cut);
sc.m.cna <- call_cna(sc.m, sc.state.cut);

mask_cna <- function(mat, mask) {
	y <- matrix(0, nrow=nrow(mat), ncol=ncol(mat));
	rownames(y) <- rownames(mat);
	colnames(y) <- colnames(mat);
	y[mat > 0 & mask > 0] <- 1;
	y[mat < 0 & mask < 0] <- -1;
	y
}

sc.m.cna.masked <- mask_cna(sc.m.cna, ex.m.cna);

agreement_score <- function(sc.m.cna, ex.m.cna) {
	agreems <- unlist(lapply(1:ncol(sc.m.cna),
		function(j) {
			mean(sc.m.cna[, j] == ex.m.cna[, j])
		}
	));
	names(agreems) <- colnames(sc.m.cna);
	agreems
}

agreems <- agreement_score(sc.m.cna, ex.m.cna);

hist(agreems, breaks=20)

# --- Find threshold that maximizes mean agreement score

agreement_score <- function(sc.m.cna, ex.m.cna) {
	agreems <- unlist(lapply(1:ncol(sc.m.cna),
		function(j) {
			sum(sc.m.cna[, j] == ex.m.cna[, j])
		}
	));
	names(agreems) <- colnames(sc.m.cna);
	agreems
}

summary(as.numeric(sc.m))
bins <- hist(as.numeric(sc.m), breaks=100);
sc.state.cuts <- bins$breaks[bins$breaks > 0];
mean.agreem.scores <- unlist(lapply(sc.state.cuts,
	function(sc.state.cut) {
		sc.m.cna <- call_cna(sc.m, sc.state.cut);
		mean(agreement_score(sc.m.cna, ex.m.cna));
	}
));

agreem.d <- data.frame(sc_cn_threshold = sc.state.cuts, agreement = mean.agreem.scores);
ggplot(agreem.d, aes(x = sc_cn_threshold, y = agreement)) +
	theme_classic() +
	geom_line()

# --- Evaluate ROC of scRNA-seq CN estimates

library(precrec)

gains.eval <- evalmod(scores=as.numeric(sc.m), labels=c(ex.m.cna > 0));
losses.eval <- evalmod(scores=-as.numeric(sc.m), labels=c(ex.m.cna < 0));

plot(gains.eval)
plot(losses.eval)


# --- Plot copy-number profiles before and after masking

d.sc <- melt(sc.m.cna, varnames=c("arm", "clone"));
d.sc.masked <- melt(sc.m.cna.masked, varnames=c("arm", "clone"));

qdraw(
	ggplot(d.sc, aes(x=arm, y=clone, fill=value)) +
		theme_classic() +
		geom_raster() +
		scale_fill_gradient2(low=muted("blue"), high=muted("red"))
	,
	width = 12,
	height = 18,
	file = insert(pdf.fn, tag="cn-events")
)

qdraw(
	ggplot(d.sc.masked, aes(x=arm, y=clone, fill=value)) +
		theme_classic() +
		geom_raster() +
		scale_fill_gradient2(low=muted("blue"), high=muted("red"))
	,
	width = 12,
	height = 18,
	file = insert(pdf.fn, tag=c("cn-events", "masked"))
)

# ==============================================================================
# OUTPUT
# 

qwrite(mat, insert(rds.fn, tag=c("cn", "state")));

qwrite(sc.m.cna.masked, insert(rds.fn, tag="cna"));

