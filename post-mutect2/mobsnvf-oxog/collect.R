library(io)

# find q value cutpoint to ensure expected FP < `fp.cut`
adaptive_fdr <- function(q, fp.cut=0.5) {
	n <- length(q);
	# adaptive threshold chosen to expect less than one false positive
	idx <- order(q);
	under <- which((1:n) * q[idx] < fp.cut);
	if (length(under) > 0) {
		# find index of last element that passed, then plus one
		top <- under[length(under)] + 1;
		if (top > n) {
			q[idx][n] + .Machine$double.eps;
		} else {
			q[idx][top]
		}
	} else {
		min(q)
	}
}

dirs <- list.dirs();
names(dirs) <- list.dirs(full.names=FALSE);
snv.fns <- unlist(lapply(dirs, function(d) list_files(d, pattern=".+\\.snv", full.names=TRUE)));

snvs <- lapply(snv.fns, qread, type="tsv", fill=TRUE);

fobps <- lapply(snvs,
	function(d) {
		f <- d$FOBP[!is.na(d$FOBP)];
		f[f == 0] <- .Machine$double.eps;
		f
	}
);
fobqs <- lapply(fobps, p.adjust, method="BH");
fobq.fdrs <- lapply(fobqs, adaptive_fdr);
#fobq.fdrs2 <- lapply(fobqs, adaptive_fdr, fp.cut=5e-12);
fobq.fdrs2 <- lapply(fobqs, adaptive_fdr, fp.cut=1e-8);

ns.pass <- mapply(function(q, fdr) sum(q < fdr), fobqs, fobq.fdrs);
ns.pass2 <- mapply(function(q, fdr) sum(q < fdr), fobqs, fobq.fdrs2);

ns.rm <- mapply(function(q, fdr) sum(q >= fdr), fobqs, fobq.fdrs);
props.rm <- mapply(function(q, fdr) mean(q >= fdr), fobqs, fobq.fdrs);

d.fob.fdr <- data.frame(
	sample_id = names(fobq.fdrs),
	fdr = unlist(fobq.fdrs),
	fdr2 = unlist(fobq.fdrs2),
	n_pass = ns.pass,
	n_pass2 = ns.pass2,
	row.names = NULL
);

qwrite(d.fob.fdr, "fob_fdr.rds");

fobp.d <- data.frame(
	sample_id = unlist(mapply(rep, names(fobps), lapply(fobps, length))),
	fobp = unlist(fobps),
	fobq = unlist(fobqs),
	row.names = NULL
);

qwrite(fobp.d, "fobp.rds")


# ---

library(dplyr)
filter(snvs$MDA_7_KTF, FOBP > 0.5)
filter(snvs$MDA_65_BMF, FOBP > 0.5)
filter(snvs$MDA_65_KTF, FOBP > 0.5)

