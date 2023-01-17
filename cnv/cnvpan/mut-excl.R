
# convert from CN matrix to events matrix
cna_to_events <- function(cna, features.gain, features.loss) {

	# assume that the same feature is not both gained and lost
	stopifnot(length(intersect(features.gain, features.loss)) == 0)

	features <- c(
		features.gain, features.loss
	);

	directions <- c(rep(1, length(features.gain)), rep(-1, length(features.loss)));
	names(directions) <- features;

	# convert from integer CNA to binary gain/loss-specific CNA
	# apply operation per column (NB matrix is in column-major order)
	has.cna <- cna[features, ] == directions;

	# check has.cna is correct for the first event
	stopifnot(has.cna[features[1], ] == (cna[features[1], ] == directions[1]))
	stopifnot(
		has.cna[features[length(features)], ] == 
			(cna[features[length(features)], ] == directions[length(directions)])
	)

	attr(has.cna, "directions") <- directions;

	has.cna
}

# Get a list of all possible pairs of elements in xs
all_pairs <- function(xs) {
	pairs <- list();
	for (i in 1:(length(xs)-1)) {
		for (j in (i+1):length(xs)) {
			f1 <- xs[i];
			f2 <- xs[j];
			pairs[[length(pairs)+1]] <- c(f1, f2);
		}
	}
	pairs
}

# Test whether two events are mutually exclusive
# @params e1  a binary vector indicating whether event 1 occured
# @params e2  a binary vector indicating whether event 2 occured
mut_excl_test <- function(e1, e2) {
	ct <- matrix(
		c(
			sum(!e1 & !e2),
			sum(e1 & !e2),
			sum(!e1 & e2),
			sum(e1 & e2)
		),
		nrow=2,
	);
	h <- fisher.test(ct);
	h$ct <- ct;
	h
}

# Find mutually exclusive pairs of events
# @param events  binary event matrix J x N
#                J events and N samples
find_mut_excl_pairs <- function(events) {
	directions <- attr(events, "directions");
	features <- rownames(events)
	pairs <- all_pairs(features);

	me.res <- lapply(pairs,
		function(pair) {	
			e1 <- events[pair[1], ];
			e2 <- events[pair[2], ];
			mut_excl_test(e1, e2)
		}
	);

	me.ps <- vapply(me.res, function(h) h$p.value, 0);
	me.ors <- vapply(me.res, function(h) h$estimate, 0);

	me.cts <- lapply(me.res, function(h) h$ct);
	ct.d <- data.frame(
		e00 = vapply(me.cts, function(x) x[1, 1], 0),
		e10 = vapply(me.cts, function(x) x[2, 1], 0),
		e01 = vapply(me.cts, function(x) x[1, 2], 0),
		e11 = vapply(me.cts, function(x) x[2, 2], 0)
	);

	# construct results table
	res.d <- data.frame(
		feature1 = vapply(feature.pairs, function(x) x[1], ""),
		feature2 = vapply(feature.pairs, function(x) x[2], "")
	);
	res.d$dir1 <- directions[res.d$feature1];
	res.d$dir2 <- directions[res.d$feature2];
	res.d <- cbind(res.d, ct.d);
	res.d$odds_ratio <- me.ors;
	res.d$p <- me.ps;
	res.d$q <- p.adjust(res.d$p, "BH");

	res.d[order(res.d$p), ]
}

