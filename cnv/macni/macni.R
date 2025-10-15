library(io)
library(ggplot2)
library(viridis)
library(dplyr)
library(tidyr)
library(matrixStats)
library(devtools)
load_all("~/local/opt/macni")

library("optparse")

option_list = list(make_option(c("-s", "--sample"), type="character", default=NULL,
                        help="sample name", metavar="character"),
		   make_option(c("--ediv_weight"), type="numeric", default=NULL,
			                               help="edivergence weight", metavar="numeric")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

samp <- opt$sample;
ediv_weight <- opt$ediv_weight

in.path <- paste0("../data/ascat-unmatched/", samp)
in.fname <- filename(path=in.path, samp, date=NA);
out.fname <- filename(path="out", samp, date=NA);

lgr <- qread(insert(in.fname, ext=c("tumor-logr", "tsv")));
baf <- qread(insert(in.fname, ext=c("tumour-baf", "tsv")));

cnp <- CNProfile(
	chrom = lgr$contig, pos = lgr$position,
	lcr = lgr$log2_copy_ratio,
	baf = baf$baf
);

cnp <- findSegments(cnp);
cnp <- summarizeSegments(cnp);

qwrite(cnp, insert(out.fname, tag = paste0("ediv", ediv_weight), ext="rds"));



hparams <- default_hparams();
hparams$n_rep <- 100;
hparams$ediv_weight <- ediv_weight
hparams$r_precision_scale <- 1;

in.fname <- as.filename(paste0("out/", samp, ".rds"));   
out.fname <- insert(in.fname, tag=c("macni", paste0("ediv", ediv_weight)));
pdf.fname <- out.fname;
pdf.fname$ext <- "pdf";

# ---

x <- cnp
#x <- qread(in.fname);


fit <- macni(x, hparams=hparams);
qwrite(fit, insert(out.fname));


seg <- as.data.frame(fit$segments);

with(seg, cbind(na + nb, m_norm, (na + nb) * m_norm ))

# assess model fit

qdraw(
      {ggplot(seg, aes(r, rho, alpha=r_precision, size=r_n)) + theme_classic() +
	geom_point() +
	geom_abline(slope=1)
      },
      width = 4,
      file = insert(pdf.fname, tag=c("rho"))
)


rho.fit <- lm(r ~ 1, offset = rho, data = seg, weights = fit$r_precision);
summary(rho.fit)

qdraw(
      {ggplot(seg, aes(f, phi, alpha=f_precision, size=f_n)) + theme_classic() +
	geom_point() +
	geom_abline(slope=1)
      },
      width = 4,
      file = insert(pdf.fname, tag=c("phi"))
)


phi.fit <- lm(f ~ 1, offset = phi, data = seg, weights = fit$f_precision);
summary(phi.fit)

d <- transmute(seg, x = 1:nrow(seg), r_error, f_error, m);
d <- pivot_longer(d, cols = c("r_error", "f_error"), names_to="group")

# ---

purity.post <- posterior_purity(fit);
purity.hparams <- beta_params(purity.post$mean, purity.post$var);

xs <- seq(0, 1, by=fit$hparams$omega_step);
d <- with(purity.hparams, dbeta(xs, alpha, beta));
d <- d / sum(d);


# ---

qdraw(
	ggplot(fit$values, aes(x=omega, y=psi, fill=threshold(lp, 0.5))) +
		theme_classic() +
		geom_tile() +
		scale_fill_viridis() +
		labs(y = "Ploidy", x = "Purity", fill = "Log likelihood") +
		annotate("point", x = fit$omega, y = fit$psi, colour="red")
	,
	width = 4,
	file = insert(pdf.fname, tag=c("params"))
)


