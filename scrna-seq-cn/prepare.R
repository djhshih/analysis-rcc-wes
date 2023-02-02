library(io)

load("copykat/data/sysdata.rda")

out.fn <- filename("rcc-sc");
rds.fn <- insert(out.fn, ext="rds");

# by "hg20", copykat means "hg38"
coord0 <- DNA.hg20

x0 <- read.table("sam_loc_clone.tsv", row.names=1, sep="\t", header=TRUE);

dim(x0)
dim(coord0)

# get genomic coordinates from the coord0 data.frame
idx <- match(x0$absloc, coord0$abspos);
x <- x0[!is.na(idx), ];
idx <- idx[!is.na(idx) ];
coord <- coord0[idx, ];
colnames(coord) <- c("chromosome", "position", "abspos");

dim(x)
dim(coord)

stopifnot(nrow(x) == nrow(coord))
stopifnot(x$absloc == coord$abspos)

x$absloc <- NULL;
x <- as.matrix(x);
rownames(x) <- NULL;

pheno <- data.frame(
	id = colnames(x)
);
ss <- strsplit(pheno$id, "_");
pheno$sample_type <- unlist(lapply(ss, function(s) s[1]));
pheno$patient_id <- unlist(lapply(ss, function(s) s[2]));
pheno$sample_id <- paste0("MDA_", pheno$patient_id, "_", pheno$sample_type);
pheno$superclone_id <- unlist(lapply(ss, function(s) s[3]));
pheno$clone_id <- unlist(lapply(ss, function(s) s[4]));

with(pheno, table(sample_id, superclone_id))
with(pheno, table(sample_id, clone_id))

# prepare output data
cn <- list(
	feature = coord,
	pheno = pheno,
	assay = x
);

# sanity check
stopifnot(nrow(cn$feature) == nrow(cn$x));
stopifnot(nrow(cn$pheno) == ncol(cn$x));

qwrite(pheno, insert(rds.fn, "sample-info"));
qwrite(cn, rds.fn);

