# ==============================================================================
# PURPOSE
# To determine broad events from segmentation profiles
#
# @Author:   David JH Shih  (djh.shih@gmail.com)
# @License:  GNU General Public License v3 
# @Created:  2011-11-30
# @Input:    segmentation file
# @Output:   matrix of broad events

# ==============================================================================
# HISTORY
#
# Version:   0.1
# Date:      2011-11-30
# Comment:   Initial write

# ==============================================================================
# PREAMBLE
#
library(io)
library(filenamer)
library(dplyr)
library(cnvpan)

# cytoband <- qread("../../res/ucsc/hg38/cytoBand.rds");
# input.fname <- "../aggr/rcc-wes_cr_qc.seg";
# output.fstem <- "rcc-wes";

# cytoband <- qread("../../res/ucsc/hg38/cytoBand.rds");
# input.fname <- "~/projects/r/cngpld/demo/tcga-kirc.seg";
# output.fstem <- "tcga-kirc";

# cytoband <- qread("../../res/ucsc/hg38/cytoBand.rds");
# input.fname <- "msk/msk-all-2021_rcc_prim.seg";
# output.fstem <- "msk-all-2021-rcc-prim";

# cytoband <- qread("../../res/ucsc/hg38/cytoBand.rds");
# input.fname <- "msk/msk-all-2021_hg38.seg";
# output.fstem <- "msk-all-2021";

cytoband <- qread("../../res/ucsc/hg38/cytoBand.rds");
input.fname <- "msk/msk-all-2021_rcc_ecmet_msk-met-2021.seg";
output.fstem <- "msk-all-2021-rcc-ecmet";

state.cut <- 0.2;
#state.cut <- 0.15;
#state.cut <- 0.1;

remove.chry <- TRUE;
remove.chrx <- TRUE;
remove.chrm <- TRUE;

# ==============================================================================
# FUNCTIONS
# 

get.bounded.region <- function(region, bound) {
	if (region$chromosome != bound$chromosome) return (NULL);
	s <- max(region$start, bound$start);
	e <- min(region$end, bound$end);
	if (e < s) return (NULL);
	region$start <- s;
	region$end <- e;
	return ( region );
}

get.frequency <- function(x, state) apply(x == state, 1, sum) / ncol(x);

# ==============================================================================
# INPUT
# 

chromosomes.levels <- unique(cytoband$cytobands$chromosome);
arms.levels <- unique(cytoband$chrom.arms$arm);

chromosomes <- rep(chromosomes.levels, each=length(arms.levels));
arms <- rep(arms.levels, times=length(chromosomes.levels));

seg <- qread(input.fname);

# make seg play nice
colnames(seg) <- c("sample", "chromosome", "start", "end", "count", "state");
seg$chromosome <- sub("chr", "", seg$chromosome);


# ==============================================================================
# PROCESS
# 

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


seg.samp <- split(seg, list(seg$sample));

mat <- matrix(nrow=length(chrom.arms), ncol=length(seg.samp));
rownames(mat) <- names(chrom.arms);
colnames(mat) <- names(seg.samp);


for (chrom in rownames(mat)) {
	message("Processing ", chrom);
	for (samp in colnames(mat)) {
		x <- seg.samp[[samp]][ seg.samp[[samp]]$chromosome == chrom.arms[[chrom]]$chromosome, ];
		if (nrow(x) > 0) {
			regions <- lapply(cnvpan:::df.to.row.list(x), function(r) {
					return (get.bounded.region(r, chrom.arms[[chrom]]));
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

mat.cna <- matrix(0, nrow=nrow(mat), ncol=ncol(mat));
rownames(mat.cna) <- rownames(mat);
colnames(mat.cna) <- colnames(mat);
mat.cna[mat > state.cut] <- 1;
mat.cna[mat < -state.cut] <- -1;

freq.gains <- get.frequency(mat.cna, 1);
freq.losses <- get.frequency(mat.cna, -1);


# ==============================================================================
# OUTPUT
# 

qwrite(mat, filename(output.fstem, tag="state", ext="rds"));
qwrite(mat.cna, filename(output.fstem, tag="cna", ext="mtx"));

