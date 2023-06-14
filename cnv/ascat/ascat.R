#' @params d distance matrix
ascat.optParams <- function(d, min_psi=1.5, max_psi=5.3, min_rho=0.1, max_rho=1.05) {
	nropt = 0
	optima = list()
  
	for (i in 4:(dim(d)[1]-3)) {
		for (j in 4:(dim(d)[2]-3)) {
			m = d[i,j]
			seld = d[(i-3):(i+3),(j-3):(j+3)]
			seld[4,4] = max(seld)
			if(min(seld) > m) {
				psi = as.numeric(rownames(d)[i])
				rho = as.numeric(colnames(d)[j])

				if (psi >= min_psi && psi <= max_psi && rho >= min_rho && rho <= max_rho) {
					nropt = nropt + 1
					optima[[nropt]] = list(psi = psi, rho = rho, distance = m);
				}
			}
		}
	}
	optima
}

#' @params out  object from ascat.runAscat
#' @returns ascat.runAscat result with min evolutionary divergence
ascat.minEv <- function(bc, out, img.dir=".", gof.tol=1, ...) {
	params <- ascat.optParams(out$distance_matrix[[1]], ...);

	outs <- mapply(
		function(param, i) {
			out.dir <- file.path(img.dir, sprintf("param%d/", i));
			message(out.dir);
			make_path(out.dir);
			ascat.runAscat(bc, img.dir=out.dir,
				rho_manual = param$rho, psi_manual = param$psi
			)
		},
		params, 1:length(params),
		SIMPLIFY = FALSE
	);

	# only consider solutions with a goodness of fit that is close to the best
	gofs <- unlist(lapply(outs, function(out) out$goodnessOfFit));
	gof.best <- max(gofs);
	idx <- gofs >= gof.best - gof.tol;

	eds <- unlist(lapply(outs, function(out) {
		edivergence(with(filter_seg(out$segments), c(nMajor, nMinor)))
	}));
	eds[!idx] <- NA;

	minev.idx <- which.min(eds);

	d <- data.frame(do.call(rbind, lapply(params, unlist)), ediv = eds);
	d$gfit <- unlist(lapply(outs, function(out) out$goodnessOfFit));
	d$ascat <- 0;
	d$ascat[which.min(abs(out$goodnessOfFit - d$gfit))] <- 1;
	d$minev <- 0;
	d$minev[minev.idx] <- 1;
	write.table(d, file.path(img.dir, paste0(bc$samples, ".ediv.tsv")),
		row.names=FALSE, quote=FALSE, sep="\t");

	dest <- file.path(img.dir, "best");
	file.remove(dest);
	file.symlink(sprintf("param%d", minev.idx), dest);

	outs[[minev.idx]]
}

# round x to the nearest even number
even <- function(x) {
	fl <- floor(x);
	ifelse(fl %% 2 == 0, fl, ceiling(x))
}

b1 <- function(x) {
	ifelse(x == 1, 1, floor(x / 2))
}

b2 <- function(x) {
	ifelse(x == 1, 1, even(x / 2))
}

# columns  1: sample, 2: chromosome, 3: start, 4: end
filter_seg <- function(seg, len.cut = 5e6) {
	lens <- seg[,4] - seg[,3] + 1;
	seg[lens > len.cut, ]
}

# @param s       starting state
# @param cost.d  cost of whole genome duplication
edivergence <- function(x, s = NULL, cost.d = 5) {
	if (is.null(s)) {
		s <- rep(1, length(x));
	}

	# calculate divergences based on different assumptions
	# assuming 0 genome doubling
	d0 <- sum(abs(x - s));
	# assuming 1 genome doubling
	d1 <- sum(abs(b1(x) - s)) + sum(abs(x - 2*b1(x))) + cost.d;
	# assuming 2 genome doubling
	v <- b2(x);  u <- b1(v);
	d2 <- sum(abs(u - s)) + sum(abs(2*u - v)) + sum(abs(x - 2*v)) + 2*cost.d;

	min(d0, d1, d2)
}

