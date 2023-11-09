
# gain
# pair-matched analysis: 1q,         7p, 7q, 8q
# case-control analysis:     5p, 5q,     7q, 8q, 20q
features.gain <- c("1q", "5p", "5q", "7p", "7q", "8q", "12q", "20q");

# loss
# pair-matched analysis:     4q              10q, 14q
# case-control analysis: 3p, 4q, 8p, 9p, 9q,      14q, 18q
features.loss <- c("3p", "4q", "8p", "9p", "9q", "10q", "14q", "18q");
features <- c(features.gain, features.loss);

sort_chrom <- function(x) {
	x[order(as.integer(sub("p|q", "", x)))]
}

features <- sort_chrom(features);

